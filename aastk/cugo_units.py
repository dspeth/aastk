#!/usr/bin/env python3
"""From annotation network modules to genomic units (top-down CUGO).

Step 1 - merge modules: modules from COG, KEGG and Pfam networks (`aastk network --partition`)
are merged when they label the same proteins. Two source modules are linked when the proteins
they share make up at least --merge_min_overlap of the smaller module; merged modules are the
connected components of these links. A protein whose labels fall in different merged modules
is a member of each of them. A protein with several COGs ('A!!!B') has the label of each.

Step 2 - module instances: every contig is walked in gene order (gene_callers_id) and the
proteins of each merged module are grouped into instances: runs of members separated by at
most --max_gap other genes. A module can have any number of instances per genome (separate
loci, or copies); each is reported separately. An instance spans its first to last member,
including the non-member genes between them (inserts, annotated or not), plus up to --max_flank
flanking genes on each side (default: --max_gap), so unannotated genes at the edges of a unit are kept as well.
Instances are oriented on the majority strand of their members, so gene order and length
profiles read in the same direction in every genome. nearest_instance gives the number of genes
to the closest other instance of the same module on the same contig: small values point to one
locus split by an insertion longer than --max_gap, large values to separate loci. With
--cugo_border, instances and their flanking genes end where the CUGO unit ends, so genes of
neighbouring CUGO units are never part of one instance, or of one unit.

Step 3 - units: each merged module is partitioned into units, using gene order and length.
Member annotations are split into length classes where their length distribution has more than
one peak (tokens). Tokens that occur in the same instances in a consistent order and relative
orientation (fraction of the more frequent token's instances >= --unit_min_weight) are grouped. With
--partition_min_weight_high, the fraction of the less frequent token's instances is used for this instead,
which also groups genes that are only present in some of the instances.
For each group, every instance window (the group's genes plus up to --max_flank flanking genes) is
aligned to a reference window - the most common arrangement - scoring shared annotation, length
similarity and relative strand, with a penalty per inserted gene, so the length profile must be
conserved but genes may be inserted. Unannotated genes take part, matched on length and strand.
Windows are aligned in both directions. Genes left over on either side of the best alignment are
aligned again, so further copies of the unit in the same window are found too.
Reference positions present in at least --min_occupancy of the windows that do not reach a contig
end form the unit; the unit is cut where neighbouring positions are rarely found together.

Unit instances are the alignments that match at least two unit positions. Within a genome they are
grouped into loci: pieces that share no positions and are split by the assembly (both at contig
ends) or by an insertion of at most LOCUS_MAX_SPLIT genes form one locus; other instances are
separate loci (copies).

Units include neighbouring genes, so two units can cover the same genes, also when they come from
different modules: modules are merged on shared proteins, not on lying next to each other. The
genes shared by every pair of merged modules and every pair of units are written as tables, and
pairs that share at least LARGE_OVERLAP of the genes of the smaller one are flagged. No instance is
removed; the primary column of the unit instance table marks the best unit instance at each locus,
so counting only primary instances does not count overlapping instances twice (see _secondary_instances).

With --export (or cugo_units_export on existing tables) the protein sequences of the units are written
as FASTA files, one directory per unit with one file per unit position.
"""
import logging
import multiprocessing
import tempfile
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from tqdm import tqdm

from aastk.network import (ANNOTATION_SEPARATOR, _connect_readonly, _ordered_results, select_genomes,
                           split_annotation)
from aastk.util import decompress_sequence, ensure_path

logger = logging.getLogger(__name__)

# ======================================
# Settings and table columns
# ======================================
SOURCES = ['COG', 'KEGG', 'Pfam']
GENOMES_PER_TASK = 25

MERGED_MODULE_COLUMNS = ['module', 'source_modules', 'n_source_modules', 'n_annotations', 'member_proteins',
                         'instance_members', 'instances', 'genomes', 'multi_instance_genomes', 'max_instances',
                         'median_genes', 'single_cugo_fraction', 'annotations']
INSTANCE_COLUMNS = ['instance', 'module', 'genome', 'contig', 'copy', 'genome_copies', 'orientation',
                    'start_gene', 'end_gene', 'n_genes', 'n_members', 'n_distinct_members', 'n_inserts',
                    'n_unannotated_inserts', 'repeated_members', 'n_cugo_units', 'contig_edge', 'genes_before',
                    'genes_after', 'nearest_instance',
                    'strand_pattern', 'length_profile', 'member_profile']
GENE_COLUMNS = ['instance', 'module', 'position', 'role', 'seqID', 'gene', 'relative_strand', 'aa_length',
                'cugo_number', 'COG_ID', 'KEGG_ID', 'Pfam_ID', 'member_key', 'other_modules']


# ======================================
# Input: node tables with modules
# ======================================
def load_source_modules(nodes_paths: dict) -> dict:
    """Read the modules of each annotation source from the node tables of `aastk network --partition`.

    Reads {source: nodes TSV}, skips annotations without a module and labels every other annotation with
    its source and module number, so modules of different sources cannot be confused.

    Returns {source: {annotation: 'source:module'}}.
    """
    if not nodes_paths:
        raise ValueError('Give at least one node table (--cog_nodes, --kegg_nodes, --pfam_nodes)')
    labels = {}
    for source, path in nodes_paths.items():
        if not Path(path).is_file():
            raise FileNotFoundError(f"Node table not found: {path}")
        nodes = pd.read_csv(path, sep='\t', dtype={'annotation': str})
        if 'module' not in nodes.columns:
            raise ValueError(f"{path} has no module column; run aastk network with --partition")
        nodes = nodes.dropna(subset=['module'])
        labels[source] = {a: f'{source}:{int(m)}' for a, m in zip(nodes['annotation'], nodes['module'])}
        logger.info(f"{source}: {len(labels[source])} annotations in "
                    f"{len(set(labels[source].values()))} modules from {path}")
    return labels


def _check_sources(labels: dict, triples: Counter):
    """Warn when a node table seems to belong to another annotation source (swapped inputs).

    Collects the annotations that occur in the database column of each source, and warns when fewer than
    half of the annotations in the node table of that source are among them.
    """
    for source, mapping in labels.items():
        column = SOURCES.index(source)
        seen = {annotation for triple in triples for annotation in split_annotation(triple[column])}
        found = sum(1 for annotation in mapping if annotation in seen)
        if found < 0.5 * len(mapping):
            logger.warning(f"Only {found} of {len(mapping)} {source} module annotations occur in the "
                           f"{source}_ID column; is the node table for the right source?")


# ======================================
# Step 1: merge modules across sources
# ======================================
# annotation columns of protein_data in the order of SOURCES; a missing annotation (NULL) is read as 'NA'
ANNOTATION_SELECT = ', '.join(f"COALESCE({source}_ID, 'NA')" for source in SOURCES)


def _count_triples(db_path: str, genome_ids: list) -> Counter:
    """Count the (COG_ID, KEGG_ID, Pfam_ID) combinations of the proteins in a batch of genomes (worker).

    Reads each genome with a range scan on the primary key. Merging modules only needs to know how many
    proteins have each combination, and there are far fewer combinations than proteins.
    """
    triples = Counter()
    conn = _connect_readonly(db_path)
    try:
        for genome_id in genome_ids:
            triples.update(conn.execute(
                f"SELECT {ANNOTATION_SELECT} FROM protein_data WHERE seqID >= ? AND seqID < ?",
                (f'{genome_id}___', f'{genome_id}__`')))
    finally:
        conn.close()
    return triples


def _protein_labels(labels: dict, triple: tuple) -> list:
    """Return the distinct source modules of a protein, given its (COG_ID, KEGG_ID, Pfam_ID).

    Splits each value into its annotations and looks up the module of each; annotations without a module
    are left out.
    """
    return list(dict.fromkeys(labels[source][annotation] for source, value in zip(SOURCES, triple) if source in labels
                              for annotation in split_annotation(value) if annotation in labels[source]))


def merge_modules(labels: dict, triples: Counter, min_overlap: float) -> tuple:
    """Merge the modules of different annotation sources that label the same proteins.

    Counts the proteins of every source module and of every pair of source modules from different sources.
    Two modules are linked when the proteins they share make up at least min_overlap of the smaller one;
    the merged modules are the connected components of these links. They are numbered 1, 2, ... by
    decreasing number of member proteins.

    Returns ({source module: merged module}, merged module table without instance statistics).
    """
    # ===============================
    # Count proteins per module and pair of modules
    # ===============================
    size = Counter()      # proteins per source module
    shared = Counter()    # proteins per pair of source modules
    for triple, count in triples.items():
        found = _protein_labels(labels, triple)
        size.update({label: count for label in found})
        for i in range(len(found)):
            for j in range(i + 1, len(found)):
                # modules of one source share proteins only through multi-COG proteins; these do not merge them
                if found[i].split(':')[0] != found[j].split(':')[0]:
                    shared[tuple(sorted((found[i], found[j])))] += count

    # ===============================
    # Link modules that share proteins
    # ===============================
    # source modules whose annotations never occur in the selected genomes are left out
    names = sorted(size)
    index = {name: i for i, name in enumerate(names)}
    links = [(a, b) for (a, b), n in shared.items() if n / min(size[a], size[b]) >= min_overlap]
    adjacency = coo_matrix((np.ones(len(links)), ([index[a] for a, _ in links], [index[b] for _, b in links])),
                           shape=(len(names), len(names)))
    _, component = connected_components(adjacency, directed=False)

    # ===============================
    # Number the merged modules by size
    # ===============================
    # member proteins per component (a protein counts once per merged module it belongs to)
    component_of = dict(zip(names, component))
    proteins = Counter()
    for triple, count in triples.items():
        for c in {component_of[label] for label in _protein_labels(labels, triple)}:
            proteins[c] += count

    sources_of = defaultdict(list)
    for name in names:
        sources_of[component_of[name]].append(name)
    order = sorted(sources_of, key=lambda c: (-proteins[c], sources_of[c][0]))
    merged_of_component = {c: rank for rank, c in enumerate(order, start=1)}
    merged = {name: merged_of_component[component_of[name]] for name in names}

    # ===============================
    # Build the merged module table
    # ===============================
    annotations = defaultdict(list)
    for source, mapping in labels.items():
        for annotation, label in sorted(mapping.items()):
            if label in merged:
                annotations[merged[label]].append(annotation)
    table = pd.DataFrame({
        'module': [merged_of_component[c] for c in order],
        'source_modules': [','.join(sorted(sources_of[c], key=lambda s: (SOURCES.index(s.split(':')[0]),
                                                                         int(s.split(':')[1]))))
                           for c in order],
        'n_source_modules': [len(sources_of[c]) for c in order],
        'member_proteins': [proteins[c] for c in order],
    })
    table['annotations'] = table['module'].map(lambda m: ','.join(annotations[m]))
    table['n_annotations'] = table['module'].map(lambda m: len(annotations[m]))
    return merged, table


# ======================================
# Step 2: find module instances on a contig
# ======================================
_WORKER = {}


def _init_worker(labels: dict, merged: dict, max_gap: int, max_flank: int, cugo_border: bool, min_members: int):
    """Give a worker process the module memberships and settings it needs for step 2.

    Runs once when the process starts and stores everything in _WORKER, so it is not sent again with every
    batch of genomes. Annotations are linked directly to their merged module here.
    """
    # annotation -> merged modules, per source
    _WORKER['modules'] = {source: {a: merged[label] for a, label in mapping.items() if label in merged}
                          for source, mapping in labels.items()}
    _WORKER['max_gap'] = max_gap
    _WORKER['max_flank'] = max_flank
    _WORKER['cugo_border'] = cugo_border
    _WORKER['min_members'] = min_members


def _gene_modules(cog: str, kegg: str, pfam: str) -> tuple:
    """Return the merged modules a gene belongs to, as a sorted tuple.

    Looks up each of the gene's COG, KEGG and Pfam annotations in the memberships set by _init_worker. A
    gene is in several modules when its annotations point to different ones.
    """
    found = set()
    for source, value in zip(SOURCES, (cog, kegg, pfam)):
        modules = _WORKER['modules'].get(source, {})
        found.update(modules[annotation] for annotation in split_annotation(value) if annotation in modules)
    return tuple(sorted(found))


def _member_key(gene: tuple, module: int) -> str:
    """Return the identity of a member gene within its module, used to tell different members apart.

    Joins the gene's annotations that belong to the module, e.g. 'COG0024/K01265', and leaves out those of
    other modules.
    """
    parts = []
    for source, value in zip(SOURCES, gene[5:8]):
        modules = _WORKER['modules'].get(source, {})
        parts.append(ANNOTATION_SEPARATOR.join(a for a in split_annotation(value) if modules.get(a) == module))
    return '/'.join(part for part in parts if part)


def _contig_instances(genome_id: str, contig: str, genes: list) -> list:
    """Find the module instances on one contig.

    Lists the positions of the member genes of each module and walks along them, starting a new instance
    where more than max_gap other genes lie in between or, with cugo_border, where the CUGO unit changes.
    Instances with fewer than min_members different members are dropped.

    genes: (gene, seqID, aa_length, strand, cugo, COG, KEGG, Pfam, modules) in gene order.
    Returns (module, positions of its member genes in genes) per instance.
    """
    max_gap, cugo_border, min_members = _WORKER['max_gap'], _WORKER['cugo_border'], _WORKER['min_members']
    positions = defaultdict(list)
    for i, gene in enumerate(genes):
        for module in gene[8]:
            positions[module].append(i)
    found = []
    for module, pos in positions.items():
        run = [pos[0]]
        for p in pos[1:] + [None]:
            if (p is not None and p - run[-1] - 1 <= max_gap
                    and not (cugo_border and genes[p][4] != genes[run[-1]][4])):
                run.append(p)
                continue
            if len({_member_key(genes[i], module) for i in run}) >= min_members:
                found.append((module, run))
            if p is not None:
                run = [p]
    return found


def _edge_reach(max_gap: int, max_flank: int) -> int:
    """Return how close to a contig end an instance must be to count as cut off by it.

    An instance is at a contig end if fewer than this many genes separate them: more of it, or of its
    flanking genes, could lie beyond that end. That is the larger of max_gap and max_flank, and at least 1.
    """
    return max(1, max_gap, max_flank)


def _instance_rows(genome_id: str, contig: str, genes: list, module: int, run: list) -> tuple:
    """Describe one module instance and its genes, for the instance and instance gene tables.

    Adds up to max_flank flanking genes on each side (with cugo_border only from the same CUGO unit),
    orients the instance on the majority strand of its members, and marks each gene as member, insert or
    flank. The instance is summarised by its gene counts, strand pattern, length profile and the number of
    genes between it and the contig ends.

    run: positions in genes of the member genes. Returns (instance as dict, list of gene rows).
    """
    # ===============================
    # Flanking genes and distance to the contig ends
    # ===============================
    max_gap, max_flank, cugo_border = _WORKER['max_gap'], _WORKER['max_flank'], _WORKER['cugo_border']
    first, last = run[0], run[-1]
    lo, hi = max(0, first - max_flank), min(len(genes) - 1, last + max_flank)
    # genes up to the contig end on either side; None if the CUGO unit, and so the instance, ends before it
    before, after = first, len(genes) - 1 - last
    if cugo_border:
        while genes[lo][4] != genes[first][4]:
            lo += 1
        while genes[hi][4] != genes[last][4]:
            hi -= 1
        before = before if genes[0][4] == genes[first][4] else None
        after = after if genes[-1][4] == genes[last][4] else None
    reach = _edge_reach(max_gap, max_flank)

    # ===============================
    # Orient the instance
    # ===============================
    member_set = set(run)
    plus = sum(1 for i in run if genes[i][3] == '+')
    orientation = '+' if plus >= len(run) - plus else '-'
    indices = list(range(lo, hi + 1))
    if orientation == '-':
        indices.reverse()
        before, after = after, before

    span = [i for i in indices if first <= i <= last]
    keys = [_member_key(genes[i], module) for i in span if i in member_set]
    inserts = [i for i in span if i not in member_set]

    def relative(strand):
        """Return the strand of a gene relative to the instance: '>' if they are the same, '<' if not."""
        return '>' if strand == orientation else '<'

    # ===============================
    # Describe the instance and its genes
    # ===============================
    instance = {
        'module': module, 'genome': genome_id, 'contig': contig, 'orientation': orientation,
        'start_gene': genes[first][0], 'end_gene': genes[last][0],
        'n_genes': len(span), 'n_members': len(run), 'n_distinct_members': len(set(keys)),
        'n_inserts': len(inserts),
        'n_unannotated_inserts': sum(1 for i in inserts if all(a == 'NA' for a in genes[i][5:8])),
        'repeated_members': len(keys) - len(set(keys)),
        'n_cugo_units': len({genes[i][4] for i in span}),
        'contig_edge': any(n is not None and n < reach for n in (before, after)),
        'genes_before': before, 'genes_after': after,
        'strand_pattern': ''.join(relative(genes[i][3]) for i in span),
        'length_profile': ','.join(str(genes[i][2]) for i in span),
        'member_profile': ','.join(_member_key(genes[i], module) if i in member_set else '-' for i in span),
    }
    gene_rows = []
    for position, i in enumerate(indices, start=1):
        gene = genes[i]
        role = 'member' if i in member_set else ('insert' if first <= i <= last else 'flank')
        gene_rows.append([module, position, role, gene[1], gene[0], relative(gene[3]), gene[2], gene[4],
                          gene[5], gene[6], gene[7], _member_key(gene, module) if i in member_set else '',
                          ','.join(str(m) for m in gene[8] if m != module)])
    return instance, gene_rows


# ======================================
# Step 2: process batches of genomes
# ======================================
def _tsv_lines(rows: list) -> str:
    """Turn table rows into TSV text, with an empty field for None.

    Workers return text rather than lists of objects, which is several times smaller to hold and to send
    back to the main process.
    """
    return ''.join('\t'.join('' if v is None else str(v) for v in row) + '\n' for row in rows)


def _find_batch_instances(db_path: str, genome_ids: list) -> tuple:
    """Find the module instances in a batch of genomes (worker).

    For each genome, reads the genes, sorts them by contig and gene number, finds the instances on every
    contig (_contig_instances) and describes them (_instance_rows). The instances of each module are then
    numbered within the genome, and the distance to the closest other instance on the same contig is added.
    Proteins without a contig, length or strand (e.g. only known from TMHMM results) are left out.

    Returns (instances, instance gene rows as TSV text, number of gene rows).
    """
    query = f"""
        SELECT seqID, parent_ID, aa_length, strand, cugo_number, {ANNOTATION_SELECT}
        FROM protein_data WHERE seqID >= ? AND seqID < ?
        AND parent_ID IS NOT NULL AND aa_length IS NOT NULL AND strand IS NOT NULL
    """
    instances, gene_rows = [], []
    conn = _connect_readonly(db_path)
    try:
        for genome_id in genome_ids:
            # ===============================
            # Read the genes per contig
            # ===============================
            contigs = defaultdict(list)
            for seq_id, contig, aa_length, strand, cugo, cog, kegg, pfam in conn.execute(
                    query, (f'{genome_id}___', f'{genome_id}__`')):
                gene = int(seq_id.rsplit('___', 1)[1])
                contigs[contig].append((gene, seq_id, aa_length, strand, cugo, cog, kegg, pfam,
                                        _gene_modules(cog, kegg, pfam)))

            # ===============================
            # Find the instances on each contig
            # ===============================
            genome_instances = []
            for contig in sorted(contigs):
                genes = sorted(contigs[contig])
                for module, run in _contig_instances(genome_id, contig, genes):
                    genome_instances.append((module, contig, run[0], run[-1],
                                             _instance_rows(genome_id, contig, genes, module, run)))

            # ===============================
            # Number instances and find the nearest one
            # ===============================
            # number the instances of each module within the genome
            genome_instances.sort(key=lambda x: (x[0], x[1], x[2]))
            copies = Counter(x[0] for x in genome_instances)
            seen = Counter()
            for k, (module, contig, first, last, (instance, rows)) in enumerate(genome_instances):
                # genes between this instance and the closest instance of the same module on the contig
                distances = [other[2] - last - 1 if other[2] > last else first - other[3] - 1
                             for other in genome_instances[max(0, k - 1):k + 2]
                             if other is not genome_instances[k] and other[0] == module and other[1] == contig]
                instance['nearest_instance'] = min(distances) if distances else None
                seen[module] += 1
                instance_id = f'{genome_id}_M{module}_{seen[module]}'
                instance.update({'instance': instance_id, 'copy': seen[module], 'genome_copies': copies[module]})
                instances.append(instance)
                gene_rows.extend([instance_id] + row for row in rows)
    finally:
        conn.close()
    return instances, _tsv_lines(gene_rows), len(gene_rows)


def _batches(genome_ids: list) -> list:
    """Split the genomes into batches of GENOMES_PER_TASK, each of which is one task for a worker."""
    return [genome_ids[i:i + GENOMES_PER_TASK] for i in range(0, len(genome_ids), GENOMES_PER_TASK)]


# ======================================
# Step 2: instance statistics per module
# ======================================
class _InstanceStatistics:
    """Collects statistics on the instances of each module for the merged module table.

    Adds up counts batch by batch, so the instance table is never held in memory. Every genome is in
    exactly one batch, so per-genome counts are complete per batch.
    """

    def __init__(self):
        """Start with empty counts; n_genes counts per module how often each instance size occurs."""
        self.instance_members = Counter()
        self.instances = Counter()
        self.genomes = Counter()
        self.multi_instance_genomes = Counter()
        self.max_instances = Counter()
        self.single_cugo = Counter()
        self.n_genes = defaultdict(Counter)
        self.all_genomes = set()

    def update(self, batch: pd.DataFrame):
        """Add the instances of one batch of genomes.

        Groups the instances by module, and by module and genome, and adds the resulting counts to the totals.
        """
        if batch.empty:
            return
        grouped = batch.groupby('module')
        self.instance_members.update(grouped['n_members'].sum().to_dict())
        self.instances.update(grouped.size().to_dict())
        self.single_cugo.update(grouped['n_cugo_units'].apply(lambda s: int((s == 1).sum())).to_dict())
        per_genome = batch.groupby(['module', 'genome']).size()
        self.genomes.update(per_genome.groupby(level='module').size().to_dict())
        self.multi_instance_genomes.update((per_genome > 1).groupby(level='module').sum().to_dict())
        for module, value in per_genome.groupby(level='module').max().items():
            self.max_instances[module] = max(self.max_instances[module], int(value))
        for (module, n_genes), count in batch.groupby(['module', 'n_genes']).size().items():
            self.n_genes[module][n_genes] += count
        self.all_genomes.update(batch['genome'].unique())

    @staticmethod
    def _median(counts: Counter) -> float:
        """Return the median of values that are stored as {value: number of times it occurs}."""
        values = sorted(counts)
        return float(np.median(np.repeat(values, [counts[v] for v in values])))

    def table(self, table: pd.DataFrame) -> pd.DataFrame:
        """Return the merged module table with the instance statistics added as columns.

        Joins the statistics to the table on module number; modules without instances get counts of 0.
        """
        modules = sorted(self.instances)
        stats = pd.DataFrame({
            'instance_members': [self.instance_members[m] for m in modules],
            'instances': [self.instances[m] for m in modules],
            'genomes': [self.genomes[m] for m in modules],
            'multi_instance_genomes': [self.multi_instance_genomes[m] for m in modules],
            'max_instances': [self.max_instances[m] for m in modules],
            'median_genes': [self._median(self.n_genes[m]) for m in modules],
            'single_cugo_fraction': [self.single_cugo[m] / self.instances[m] for m in modules],
        }, index=pd.Index(modules, name='module'), dtype=float)
        table = table.join(stats, on='module')
        for col in ('instance_members', 'instances', 'genomes', 'multi_instance_genomes', 'max_instances'):
            table[col] = table[col].fillna(0).astype(int)
        return table[MERGED_MODULE_COLUMNS]


# ======================================
# Steps 1-2: options and workflow
# ======================================
def _dataset_name(db_path: str, genome_id_list: str = None, taxonomy_list: str = None) -> str:
    """Return the name with which all output files of a run start.

    Combines the names of the database and of the genome and taxonomy lists, if used, with 'cugo_units'.
    """
    name_parts = [Path(db_path).name.split('.')[0]]
    for filter_path in (genome_id_list, taxonomy_list):
        if filter_path:
            name_parts.append(Path(filter_path).stem)
    name_parts.append('cugo_units')
    return '_'.join(name_parts)


def _flank_size(max_gap: int, max_flank: int) -> int:
    """Check --max_gap and --max_flank and return the number of flanking genes to use.

    Both must be 0 or larger; if --max_flank is not given it is equal to --max_gap.
    """
    if max_gap < 0:
        raise ValueError('--max_gap must be 0 or larger')
    if max_flank is None:
        return max_gap
    if max_flank < 0:
        raise ValueError('--max_flank must be 0 or larger')
    return max_flank


def module_instances(db_path: str,
                     cog_nodes: str = None,
                     kegg_nodes: str = None,
                     pfam_nodes: str = None,
                     output_dir: str = None,
                     genome_id_list: str = None,
                     taxonomy_list: str = None,
                     taxonomy_column: str = None,
                     merge_min_overlap: float = 0.3,
                     max_gap: int = 5,
                     max_flank: int = None,
                     cugo_border: bool = False,
                     min_instance_members: int = 2,
                     threads: int = 1,
                     force: bool = False) -> tuple:
    """Steps 1-2: merge network modules across annotation sources and locate their instances.

    Step 1 counts the annotation combinations of all proteins in parallel and merges the source modules
    that label the same proteins (merge_modules). Step 2 goes through the genomes in parallel batches to
    find the instances of the merged modules (_find_batch_instances) and writes them batch by batch, so
    memory does not grow with the number of genomes.

    Writes <dataset>_merged_modules.tsv (one row per merged module), <dataset>_module_instances.tsv
    (one row per instance) and <dataset>_instance_genes.tsv (one row per gene of each instance,
    with role member / insert / flank), and returns the paths of these tables.
    """
    # ===============================
    # Check options and read modules
    # ===============================
    if not Path(db_path).is_file():
        raise FileNotFoundError(f"Database not found: {db_path}")
    if not 0.0 < merge_min_overlap <= 1.0:
        raise ValueError('--merge_min_overlap must be larger than 0 and at most 1')
    max_flank = _flank_size(max_gap, max_flank)
    if min_instance_members < 1:
        raise ValueError('--min_instance_members must be at least 1')
    nodes_paths = {source: path for source, path in zip(SOURCES, (cog_nodes, kegg_nodes, pfam_nodes)) if path}
    labels = load_source_modules(nodes_paths)

    # ===============================
    # Output file paths and genome selection
    # ===============================
    dataset = _dataset_name(db_path, genome_id_list, taxonomy_list)
    modules_path = ensure_path(output_dir, f'{dataset}_merged_modules.tsv', force=force)
    instances_path = ensure_path(output_dir, f'{dataset}_module_instances.tsv', force=force)
    genes_path = ensure_path(output_dir, f'{dataset}_instance_genes.tsv', force=force)

    genome_ids = select_genomes(db_path=db_path, genome_id_list=genome_id_list,
                                taxonomy_list=taxonomy_list, taxonomy_column=taxonomy_column)
    batches = _batches(genome_ids)
    context = multiprocessing.get_context('spawn')

    # ===============================
    # Step 1: merge modules
    # ===============================
    logger.info(f"Step 1: merging modules from {', '.join(labels)} over {len(genome_ids)} genomes")
    triples = Counter()
    with ProcessPoolExecutor(max_workers=threads, mp_context=context) as executor:
        with tqdm(total=len(genome_ids), desc='Counting module labels', unit='genome') as bar:
            for batch, counts in zip(batches, executor.map(_count_triples, [db_path] * len(batches), batches)):
                triples.update(counts)
                bar.update(len(batch))
    _check_sources(labels, triples)
    merged, table = merge_modules(labels, triples, merge_min_overlap)
    n_conflict = sum(count for triple, count in triples.items()
                     if len({merged[label] for label in _protein_labels(labels, triple)}) > 1)
    logger.info(f"Merged {len(merged)} source modules into {len(table)} modules "
                f"(largest combines {table['n_source_modules'].max()}); "
                f"{n_conflict} proteins belong to more than one merged module")
    del triples

    # ===============================
    # Step 2: find module instances
    # ===============================
    logger.info(f"Step 2: finding module instances (max_gap {max_gap}, max_flank {max_flank}, "
                f"{'ending at CUGO unit borders, ' if cugo_border else ''}"
                f"at least {min_instance_members} distinct members)")
    statistics = _InstanceStatistics()
    n_instances = 0
    n_genes = 0
    with ProcessPoolExecutor(max_workers=threads, mp_context=context,
                             initializer=_init_worker,
                             initargs=(labels, merged, max_gap, max_flank, cugo_border,
                                       min_instance_members)) as executor, \
            open(instances_path, 'w') as instances_file, open(genes_path, 'w') as genes_file:
        instances_file.write('\t'.join(INSTANCE_COLUMNS) + '\n')
        genes_file.write('\t'.join(GENE_COLUMNS) + '\n')
        with tqdm(total=len(genome_ids), desc='Finding module instances', unit='genome') as bar:
            # results come in batch order, so output order follows the genome order; both tables are
            # written batch by batch and never held in memory as a whole
            for batch, (instances, gene_text, n_rows) in zip(batches, _ordered_results(
                    executor, _find_batch_instances, ((db_path, batch) for batch in batches), threads)):
                frame = pd.DataFrame(instances, columns=INSTANCE_COLUMNS)
                for column in ('nearest_instance', 'genes_before', 'genes_after'):
                    frame[column] = frame[column].astype('Int64')
                frame.to_csv(instances_file, sep='\t', index=False, header=False)
                statistics.update(frame)
                n_instances += len(frame)
                genes_file.write(gene_text)
                n_genes += n_rows
                bar.update(len(batch))

    # ===============================
    # Write the merged module table
    # ===============================
    table = statistics.table(table)
    table.to_csv(modules_path, sep='\t', index=False, float_format='%.4f')

    logger.info(f"Found {n_instances} instances of {len(statistics.instances)} modules in "
                f"{len(statistics.all_genomes)} genomes; {sum(statistics.multi_instance_genomes.values())} "
                f"module/genome combinations have more than one instance")
    logger.info(f"Wrote {modules_path}")
    logger.info(f"Wrote {instances_path}")
    logger.info(f"Wrote {n_genes} instance genes to {genes_path}")
    return modules_path, instances_path, genes_path


# ======================================
# Step 3: settings and table columns
# ======================================
LENGTH_BANDWIDTH = 0.04        # log10 units (~10% length difference)
LENGTH_VALLEY_RATIO = 0.5      # split where density < this fraction of the smaller neighbouring peak
LENGTH_MIN_CLASS = 0.05        # a length class holds at least this fraction of a member's proteins ...
LENGTH_MIN_CLASS_COUNT = 5     # ... and at least this many proteins
MIN_TOKEN_INSTANCES = 5        # tokens in fewer module instances do not define units
MIN_UNIT_MEMBERS = 2           # unit tokens needed in a module instance to place a unit instance
SCORE_SHARED_ANNOTATION = 3.0
SCORE_CONFLICTING_ANNOTATION = -2.0
SCORE_LENGTH_MAX = 1.5         # identical length
SCORE_LENGTH_SLOPE = 6.0       # per unit |log2 length ratio|
SCORE_LENGTH_MIN = -3.0
SCORE_STRAND_MISMATCH = -2.0
GAP_PENALTY = 1.0              # per inserted / missing gene
LOCUS_MAX_SPLIT = 20           # genes between two pieces of one locus on the same contig
LARGE_OVERLAP = 0.5            # flag pairs sharing at least this fraction of the genes of the smaller one; a unit
                               # instance sharing this fraction of its genes with better ones is not primary
OVERLAP_BUCKET_ROWS = 1_000_000   # approximate number of unit genes compared at a time

UNIT_COLUMNS = ['unit', 'module', 'n_positions', 'consensus', 'length_profile', 'strand_pattern', 'cugo_segments',
                'unannotated_positions', 'instances', 'loci', 'genomes', 'multi_locus_genomes', 'max_loci',
                'complete_fraction', 'median_completeness', 'median_inserts', 'median_length_deviation',
                'single_cugo_fraction', 'overlapping_units', 'tokens']
POSITION_COLUMNS = ['unit', 'position', 'label', 'occupancy', 'strand', 'median_length', 'length_q1',
                    'length_q3', 'unannotated_fraction', 'COG_ID', 'COG_fraction', 'KEGG_ID', 'KEGG_fraction',
                    'Pfam_ID', 'Pfam_fraction']
UNIT_INSTANCE_COLUMNS = ['unit_instance', 'unit', 'module_instance', 'genome', 'contig', 'locus', 'genome_loci',
                         'orientation', 'start_gene', 'end_gene', 'n_genes', 'matched_positions', 'completeness',
                         'n_inserts', 'length_deviation', 'score', 'contig_edge', 'n_cugo_units', 'strand_pattern',
                         'length_profile', 'primary']
UNIT_GENE_COLUMNS = ['unit_instance', 'unit', 'seqID', 'gene', 'unit_position', 'relative_strand', 'aa_length',
                     'cugo_number', 'COG_ID', 'KEGG_ID', 'Pfam_ID']
UNIT_TABLES = ['units', 'unit_positions', 'unit_instances', 'unit_genes', 'unit_overlaps', 'module_overlaps']


# ======================================
# Step 3: tokens and token groups
# ======================================
def length_classes(lengths: np.ndarray) -> np.ndarray:
    """Find the lengths at which a protein length distribution should be split into classes.

    Proteins with the same annotation can be different genes when their lengths form separate groups. The
    density of the log lengths is estimated with a Gaussian kernel, and a cut is placed in the valley
    between two neighbouring peaks if the density there drops below LENGTH_VALLEY_RATIO of the lower peak
    and enough proteins lie on both sides (LENGTH_MIN_CLASS, LENGTH_MIN_CLASS_COUNT).

    Returns the cut points in aa; empty if there is a single length class.
    """
    lengths = np.asarray(lengths, dtype=float)
    if len(lengths) < 2 * LENGTH_MIN_CLASS_COUNT:
        return np.array([])
    values = np.log10(lengths)
    grid = np.arange(values.min() - 3 * LENGTH_BANDWIDTH, values.max() + 3 * LENGTH_BANDWIDTH, LENGTH_BANDWIDTH / 4)
    # Gaussian kernel density on a grid, binned for speed
    counts, edges = np.histogram(values, bins=np.append(grid, grid[-1] + LENGTH_BANDWIDTH / 4))
    offsets = np.arange(-12, 13) * (LENGTH_BANDWIDTH / 4)
    kernel = np.exp(-0.5 * (offsets / LENGTH_BANDWIDTH) ** 2)
    density = np.convolve(counts, kernel, mode='same')

    peaks = [i for i in range(1, len(density) - 1) if density[i] >= density[i - 1] and density[i] > density[i + 1]]
    cuts = []
    minimum = max(LENGTH_MIN_CLASS_COUNT, LENGTH_MIN_CLASS * len(values))
    previous_cut = -np.inf
    for left, right in zip(peaks, peaks[1:]):
        valley = left + int(np.argmin(density[left:right + 1]))
        if density[valley] >= LENGTH_VALLEY_RATIO * min(density[left], density[right]):
            continue
        cut = grid[valley]
        below = np.sum((values > previous_cut) & (values <= cut))
        above = np.sum(values > cut)
        if below >= minimum and above >= minimum:
            cuts.append(cut)
            previous_cut = cut
    return 10 ** np.array(cuts)


def _tokens(members: pd.DataFrame) -> pd.Series:
    """Give every member gene a token: the name under which it is compared between instances.

    The token is the member key of the gene. Where the lengths of a member key fall into several classes
    (length_classes), the median length of the class is added, e.g. 'K00330[127aa]'.
    """
    tokens = members['member_key'].copy()
    for key, group in members.groupby('member_key'):
        cuts = length_classes(group['aa_length'].to_numpy())
        if len(cuts):
            classes = np.searchsorted(cuts, group['aa_length'].to_numpy())
            medians = group.groupby(classes)['aa_length'].median()
            tokens[group.index] = [f'{key}[{int(medians[c])}aa]' for c in classes]
    return tokens


def _unit_partition(members: pd.DataFrame, unit_min_weight: float, min_weight_high: float = None) -> dict:
    """Group the tokens of a module that belong to the same unit.

    For every pair of tokens, counts the module instances that contain both, separately for each relative
    order and orientation. Two tokens are linked when their most common arrangement occurs in at least
    unit_min_weight of the instances of the more frequent token (as weight_low in the network) or, if
    min_weight_high is given, in at least min_weight_high of the instances of the less frequent token. The
    groups are the connected components of these links; tokens in fewer than MIN_TOKEN_INSTANCES instances
    and tokens without a link are left out.

    Returns {token: group number}.
    """
    first = members.sort_values('position').drop_duplicates(['instance', 'token'])
    n_instances = first['token'].value_counts()
    frequent = set(n_instances[n_instances >= MIN_TOKEN_INSTANCES].index)
    first = first[first['token'].isin(frequent)]

    arrangements = defaultdict(Counter)
    for _, group in first.groupby('instance', sort=False):
        tokens = group['token'].tolist()
        positions = group['position'].tolist()
        strands = group['relative_strand'].tolist()
        for i in range(len(tokens)):
            for j in range(i + 1, len(tokens)):
                a, b = (i, j) if tokens[i] < tokens[j] else (j, i)
                # order as read along a's strand, so an arrangement and its reverse complement are the same
                arrangement = ((positions[a] < positions[b]) == (strands[a] == '>'), strands[a] == strands[b])
                arrangements[(tokens[a], tokens[b])][arrangement] += 1

    names = sorted(frequent)
    index = {name: k for k, name in enumerate(names)}
    total, threshold = (max, unit_min_weight) if min_weight_high is None else (min, min_weight_high)
    links = [(a, b) for (a, b), counter in arrangements.items()
             if max(counter.values()) / total(n_instances[a], n_instances[b]) >= threshold]
    if not names:
        return {}
    adjacency = coo_matrix((np.ones(len(links)), ([index[a] for a, _ in links], [index[b] for _, b in links])),
                           shape=(len(names), len(names)))
    _, component = connected_components(adjacency, directed=False)
    sizes = Counter(component)
    return {name: c for name, c in zip(names, component) if sizes[c] >= 2}


# ======================================
# Step 3: align windows of genes
# ======================================
def _match_scores(a: dict, b: dict) -> np.ndarray:
    """Score how well each gene of window a matches each gene of window b.

    The score is the sum of an annotation part (a bonus if any source has a shared annotation, a penalty if
    annotations only conflict, 0 if they cannot be compared) and a length part, which decreases with the
    log2 length ratio. Unannotated genes can therefore match on length. The strand is scored separately by
    _strand_scores.

    a, b: windows as returned by _window_arrays. Returns a genes in a x genes in b matrix.
    """
    shared = np.zeros((len(a['length']), len(b['length'])), dtype=bool)
    conflict = np.zeros_like(shared)
    for source in SOURCES:
        x = a[source][:, None]
        y = b[source][None, :]
        both = (x != NO_ANNOTATION) & (y != NO_ANNOTATION)
        same = both & (x == y)
        several = a[f'{source}_several'][:, None] | b[f'{source}_several'][None, :]
        if several.any():
            # genes with several annotations ('A!!!B') match on any of them
            for i, j in np.argwhere(both & ~same & several):
                same[i, j] = not set(split_annotation(a[f'{source}_ID'][i])).isdisjoint(
                    split_annotation(b[f'{source}_ID'][j]))
        shared |= same
        conflict |= both & ~same
    score = np.where(shared, SCORE_SHARED_ANNOTATION, np.where(conflict, SCORE_CONFLICTING_ANNOTATION, 0.0))
    ratio = np.abs(a['log_length'][:, None] - b['log_length'][None, :])
    score += np.clip(SCORE_LENGTH_MAX - SCORE_LENGTH_SLOPE * ratio, SCORE_LENGTH_MIN, SCORE_LENGTH_MAX)
    return score


def _strand_scores(a_strand: np.ndarray, b_strand: np.ndarray) -> np.ndarray:
    """Score the strands of each gene pair of two windows: 0 if equal, SCORE_STRAND_MISMATCH if not.

    This is kept apart from _match_scores because only the strands change when a window is reversed.
    """
    return np.where(a_strand[:, None] == b_strand[None, :], 0.0, SCORE_STRAND_MISMATCH)


def _local_alignment(score: np.ndarray) -> tuple:
    """Find the best local alignment of two gene windows (Smith-Waterman, linear gap penalty).

    Fills a table with the best score of an alignment ending at each gene pair, where skipping a gene costs
    GAP_PENALTY and a score never drops below 0, and then traces back from the highest score.

    Returns (score, [(i, j), ...]) with the matched genes in order.
    """
    n, m = score.shape
    rows = score.tolist()
    H = [[0.0] * (m + 1) for _ in range(n + 1)]
    pointer = [[0] * (m + 1) for _ in range(n + 1)]   # 0 stop, 1 diagonal, 2 up, 3 left
    best, best_cell = 0.0, (0, 0)
    for i in range(1, n + 1):
        Hi, Hp, Pi, Si = H[i], H[i - 1], pointer[i], rows[i - 1]
        for j in range(1, m + 1):
            diagonal = Hp[j - 1] + Si[j - 1]
            up = Hp[j] - GAP_PENALTY
            left = Hi[j - 1] - GAP_PENALTY
            value, move = 0.0, 0
            if diagonal > value:
                value, move = diagonal, 1
            if up > value:
                value, move = up, 2
            if left > value:
                value, move = left, 3
            Hi[j], Pi[j] = value, move
            if value > best:
                best, best_cell = value, (i, j)
    pairs = []
    i, j = best_cell
    while i > 0 and j > 0 and pointer[i][j]:
        move = pointer[i][j]
        if move == 1:
            pairs.append((i - 1, j - 1))
            i, j = i - 1, j - 1
        elif move == 2:
            i -= 1
        else:
            j -= 1
    return best, pairs[::-1]


# integer code per annotation, as comparing numbers is much faster than comparing text; filled as needed
NO_ANNOTATION = 0
_ANNOTATION_CODES = {'NA': NO_ANNOTATION}


def _window_arrays(window: pd.DataFrame) -> dict:
    """Convert a window of genes into the arrays that the alignment works on.

    Annotations are replaced by integer codes (_ANNOTATION_CODES), which are much faster to compare than
    text; genes with several annotations of one source are marked, as these need a comparison by text.
    """
    arrays = {}
    for source in SOURCES:
        ids = window[f'{source}_ID'].to_numpy(dtype=object)
        arrays[f'{source}_ID'] = ids
        arrays[source] = np.array([_ANNOTATION_CODES.setdefault(i, len(_ANNOTATION_CODES)) for i in ids], dtype=np.int64)
        arrays[f'{source}_several'] = np.array([ANNOTATION_SEPARATOR in i for i in ids], dtype=bool)
    arrays['length'] = window['aa_length'].to_numpy(dtype=float)
    arrays['log_length'] = np.log2(arrays['length'])
    arrays['strand'] = window['relative_strand'].to_numpy(dtype=object)
    return arrays


def _reverse(window: pd.DataFrame) -> pd.DataFrame:
    """Return a window as read from the other strand: genes in reverse order, strands swapped."""
    window = window.iloc[::-1].copy()
    window['relative_strand'] = window['relative_strand'].map({'>': '<', '<': '>'})
    return window


def _align_window(window: pd.DataFrame, ref_arrays: dict) -> tuple:
    """Align a window to the reference in the direction that scores best (the given one if equal).

    Aligns the window as it is and reversed. The annotation and length scores are the same in both
    directions, so they are calculated once and only read in reverse order.

    Returns (window as aligned, reversed, {window row: reference position}, {window row: score}).
    """
    arrays = _window_arrays(window)
    match = _match_scores(arrays, ref_arrays)
    score = match + _strand_scores(arrays['strand'], ref_arrays['strand'])
    best, pairs = _local_alignment(score)
    reverse_strand = np.where(arrays['strand'][::-1] == '>', '<', '>')
    reverse_score = match[::-1] + _strand_scores(reverse_strand, ref_arrays['strand'])
    reverse_best, reverse_pairs = _local_alignment(reverse_score)
    is_reversed = reverse_best > best
    if is_reversed:
        window, score, pairs = _reverse(window), reverse_score, reverse_pairs
    return window, is_reversed, dict(pairs), {i: score[i, j] for i, j in pairs}


# ======================================
# Step 3: find the positions of a unit
# ======================================
def _further_copies(window: pd.DataFrame, flipped: bool, pairs: dict, ref_arrays: dict, tokens: set) -> list:
    """Find further copies of a unit in a window, on either side of an alignment.

    A local alignment finds one copy only. The genes before and after it are therefore aligned to the
    reference again, and so are the genes left over by those alignments, until fewer than MIN_UNIT_MEMBERS
    distinct unit tokens are left or matched.

    Returns [(window, flipped, pairs, pair scores)].
    """
    if not pairs:
        return []
    copies = []
    for rest in (window.iloc[:min(pairs)], window.iloc[max(pairs) + 1:]):
        if len(set(rest['token']) & tokens) < MIN_UNIT_MEMBERS:
            continue
        copy, is_reversed, copy_pairs, pair_scores = _align_window(rest, ref_arrays)
        if len({copy['token'].iloc[i] for i in copy_pairs} & tokens) < MIN_UNIT_MEMBERS:
            continue
        copy_flipped = flipped != is_reversed
        copies.append((copy, copy_flipped, copy_pairs, pair_scores))
        copies += _further_copies(copy, copy_flipped, copy_pairs, ref_arrays, tokens)
    return copies


def _unit_windows(genes: pd.DataFrame, unit_tokens: set, max_gap: int, max_flank: int, contig_ends: dict) -> list:
    """Cut out the part of each module instance that is aligned to find a unit.

    Takes the module instances with at least MIN_UNIT_MEMBERS distinct tokens of the unit, cuts them down
    to the unit's genes plus up to max_flank flanking genes, and orients them on the majority strand of the
    unit's genes.

    contig_ends: module instance -> genes between it and the contig end on either side (NaN: the
    instance ends at the border of its CUGO unit instead).
    Returns [(module instance, window DataFrame, truncated, flipped)]: truncated when a contig end is so
    close that the unit could continue beyond it (see _edge_reach), flipped when the window is reversed
    relative to the module instance.
    """
    reach = _edge_reach(max_gap, max_flank)
    windows = []
    for instance, group in genes.groupby('instance', sort=False):
        is_unit = group['token'].isin(unit_tokens).to_numpy()
        if len(set(group['token'][is_unit])) < MIN_UNIT_MEMBERS:
            continue
        hits = np.flatnonzero(is_unit)
        lo, hi = hits[0] - max_flank, hits[-1] + max_flank
        # genes from the unit's outer genes to the contig ends; comparisons with NaN are False
        core = np.flatnonzero(group['role'].to_numpy() != 'flank')
        before, after = contig_ends[instance]
        truncated_start = before + hits[0] - core[0] < reach
        truncated_end = after + core[-1] - hits[-1] < reach
        window = group.iloc[max(0, lo):hi + 1].copy()
        unit_strands = window['relative_strand'][window['token'].isin(unit_tokens)]
        flipped = bool((unit_strands == '<').sum() > (unit_strands == '>').sum())
        if flipped:
            window = _reverse(window)
        windows.append((instance, window, truncated_start or truncated_end, flipped))
    return windows


def _dominant(values: pd.Series) -> tuple:
    """Return the most common annotation and the fraction of all genes that have it.

    Missing annotations ('NA') are not counted as an annotation but do count as genes.
    """
    annotated = values[values != 'NA']
    if annotated.empty:
        return 'NA', 0.0
    counts = annotated.value_counts()
    return counts.index[0], counts.iloc[0] / len(values)


def _align_unit(genes: pd.DataFrame, tokens: set, max_gap: int, max_flank: int, min_occupancy: float,
                contig_ends: dict):
    """Align all windows of a token group to a reference window, to find the positions of the unit.

    The reference is a window with the most common order of the unit's tokens and, among those, the median
    number of genes; windows cut off by a contig end are only used if there are no others. All windows are
    aligned to it, and the occupancy of a reference position is the fraction of complete windows with a gene
    there. Positions with an occupancy of at least min_occupancy form the core.

    Returns (reference, reference self scores, core positions, occupancy, aligned windows, further
    copies, whether all windows are truncated), or None if there are no windows.
    aligned: [(module instance, window, contig_edge, flipped, {window row: reference position}, pair scores)];
    further copies have the same form and hold additional matches in the same windows. They do not
    count for the occupancy: every window has one vote on which positions belong to the unit.
    """
    # ===============================
    # Cut out the windows and choose the reference
    # ===============================
    windows = _unit_windows(genes, tokens, max_gap, max_flank, contig_ends)
    if not windows:
        return None
    complete = [w for w in windows if not w[2]] or windows

    # reference: the most common order of the unit's tokens among complete windows, median window length
    def signature(window):
        """Return the order of the unit's tokens in a window, to compare the arrangement of windows."""
        return tuple(t for t in window['token'] if t in tokens)
    common = Counter(signature(w[1]) for w in complete).most_common(1)[0][0]
    candidates = sorted((w for w in complete if signature(w[1]) == common), key=lambda w: (len(w[1]), w[0]))
    reference = candidates[len(candidates) // 2][1]
    ref_arrays = _window_arrays(reference)
    self_scores = np.diag(_match_scores(ref_arrays, ref_arrays))

    # ===============================
    # Align all windows to the reference
    # ===============================
    aligned, copies = [], []
    occupancy = np.zeros(len(reference))
    for instance, window, edge, flipped in windows:
        window, is_reversed, pairs, pair_scores = _align_window(window, ref_arrays)
        flipped = flipped != is_reversed
        aligned.append((instance, window, edge, flipped, pairs, pair_scores))
        copies += [(instance, copy, edge, copy_flipped, copy_pairs, copy_scores) for
                   copy, copy_flipped, copy_pairs, copy_scores in
                   _further_copies(window, flipped, pairs, ref_arrays, tokens)]
        if not edge or complete is windows:
            for j in pairs.values():
                occupancy[j] += 1

    # ===============================
    # Core positions
    # ===============================
    occupancy /= len(complete)
    core = np.flatnonzero(occupancy >= min_occupancy)
    return reference, self_scores, core, occupancy, aligned, copies, complete is windows


def _segments(core: np.ndarray, aligned: list, all_edge: bool, unit_min_weight: float) -> list:
    """Split the core positions where neighbouring positions are rarely found together.

    The link between consecutive core positions is the number of complete windows holding both,
    divided by the number holding the more frequent one (as weight_low in the network). The core is cut
    where this is below unit_min_weight; segments of a single position are dropped.

    Returns a list with the reference positions of each segment.
    """
    present = np.array([[j in set(pairs.values()) for j in core]
                        for _, _, edge, _, pairs, _ in aligned if all_edge or not edge], dtype=bool)
    if present.size == 0:
        return []
    segments, current = [], [core[0]]
    for k in range(1, len(core)):
        a, b = present[:, k - 1], present[:, k]
        link = (a & b).sum() / max(a.sum(), b.sum(), 1)
        if link >= unit_min_weight:
            current.append(core[k])
        else:
            segments.append(current)
            current = [core[k]]
    segments.append(current)
    return [np.array(s) for s in segments if len(s) >= 2]


# ======================================
# Step 3: loci and description of positions
# ======================================
def _assign_loci(frame: pd.DataFrame) -> list:
    """Number the loci of a unit within each genome, so that split units are not counted as copies.

    Goes through the instances of a genome from most to least complete and adds each to the first locus it
    can be a piece of. Instances are pieces of one locus when they share no unit positions and either lie on
    the same contig at most LOCUS_MAX_SPLIT genes apart (split by an insertion) or both end at a contig end
    on different contigs (split by the assembly). Otherwise they are separate loci (copies).

    frame: unit instances sorted by genome, contig, start_gene. Returns the locus number of each row.
    """
    loci = [0] * len(frame)
    for _, group in frame.groupby('genome', sort=False):
        # most complete instances first, so fragments join the best locus
        order = sorted(group.index, key=lambda i: -len(frame.at[i, '_positions']))
        pieces = []   # per locus: list of instance indices
        for i in order:
            for locus in pieces:
                if any(frame.at[i, '_positions'] & frame.at[j, '_positions'] for j in locus):
                    continue
                if all((frame.at[i, 'contig'] == frame.at[j, 'contig']
                        and min(abs(frame.at[i, 'start_gene'] - frame.at[j, 'end_gene']),
                                abs(frame.at[j, 'start_gene'] - frame.at[i, 'end_gene'])) <= LOCUS_MAX_SPLIT + 1)
                       or (frame.at[i, 'contig'] != frame.at[j, 'contig']
                           and frame.at[i, 'contig_edge'] and frame.at[j, 'contig_edge'])
                       for j in locus):
                    locus.append(i)
                    break
            else:
                pieces.append([i])
        # number loci in genome order
        pieces.sort(key=lambda locus: min(locus))
        for number, locus in enumerate(pieces, start=1):
            for i in locus:
                loci[i] = number
    return loci


def _cugo_segments(strands: list) -> str:
    """Describe how the positions of a unit are divided over CUGO units, e.g. '1-12,13,14-22'.

    A CUGO unit is a run of genes on one strand, so a new one starts wherever the strand changes.
    """
    runs, start = [], 1
    for k in range(2, len(strands) + 2):
        if k > len(strands) or strands[k - 1] != strands[k - 2]:
            runs.append(f'{start}-{k - 1}' if k - 1 > start else str(start))
            start = k
    return ','.join(runs)


def _describe_positions(unit_id: str, segment: np.ndarray, occupancy: np.ndarray, matched: dict) -> list:
    """Describe each position of a unit from the genes matched to it, for the unit position table.

    Takes the most common annotation per source, the most common strand and the quartiles of the length.
    The label is the first of the KEGG, COG and Pfam annotations that at least half of the genes have;
    without one, the position is called 'unannotated' if at least half of its genes have no annotation and
    'variable' otherwise.

    matched: position -> matched genes. Returns one dict per position.
    """
    records = []
    for k, j in enumerate(segment, start=1):
        rows = pd.DataFrame(matched[k])
        record = {'unit': unit_id, 'position': k, 'occupancy': occupancy[j]}
        for source in SOURCES:
            record[f'{source}_ID'], record[f'{source}_fraction'] = _dominant(rows[f'{source}_ID'])
        unannotated = (rows[[f'{s}_ID' for s in SOURCES]] == 'NA').all(axis=1).mean()
        record['unannotated_fraction'] = unannotated
        record['strand'] = rows['relative_strand'].mode().iloc[0]
        q1, median, q3 = np.percentile(rows['aa_length'], [25, 50, 75])
        record.update({'median_length': median, 'length_q1': q1, 'length_q3': q3})
        label = next((record[f'{s}_ID'] for s in ('KEGG', 'COG', 'Pfam') if record[f'{s}_fraction'] >= 0.5), None)
        if label is None:
            label = 'unannotated' if unannotated >= 0.5 else 'variable'
        record['label'] = label
        records.append(record)
    return records


# ======================================
# Step 3: partition one module into units
# ======================================
def _partition_module(module: int, genes: pd.DataFrame, instances: pd.DataFrame, max_gap: int,
                      max_flank: int, unit_min_weight: float, min_occupancy: float,
                      min_weight_high: float = None) -> tuple:
    """Partition one merged module into units and place their instances (worker).

    1. tokens: member annotations, split into length classes;
    2. token groups: connected components of tokens co-occurring in a consistent order and orientation
       (_unit_partition, with unit_min_weight or min_weight_high);
    3. per group, windows (group genes + flanks) are aligned to a reference window on annotation,
       length and strand, with a penalty per inserted gene; reference positions present in at least
       min_occupancy of the complete windows form the core, unannotated positions included;
    4. the core is cut where neighbouring positions are rarely found together; each segment of
       two or more positions is a unit, and each window matching two or more of its positions a
       unit instance; further copies in a window must match two or more of its member annotations.

    Units are numbered by decreasing number of instances.

    Returns (unit rows, position rows, unit instance rows, unit gene rows).
    """
    # ===============================
    # Tokens and token groups
    # ===============================
    genes = genes.sort_values(['instance', 'position']).reset_index(drop=True)
    members = genes[genes['role'] == 'member']
    genes['token'] = ''
    genes.loc[members.index, 'token'] = _tokens(members)
    group_of = _unit_partition(genes.loc[members.index], unit_min_weight, min_weight_high)
    groups = defaultdict(set)
    for token, group in group_of.items():
        groups[group].add(token)
    instance_info = instances.set_index('instance')
    contig_ends = dict(zip(instances['instance'], zip(pd.to_numeric(instances['genes_before'], errors='coerce'),
                                                      pd.to_numeric(instances['genes_after'], errors='coerce'))))

    # ===============================
    # Align windows and define units
    # ===============================
    candidates = []
    for tokens in groups.values():
        result = _align_unit(genes, tokens, max_gap, max_flank, min_occupancy, contig_ends)
        if result is None:
            continue
        reference, self_scores, core, occupancy, aligned, copies, all_edge = result
        if len(core) < 2:
            continue
        for segment in _segments(core, aligned, all_edge, unit_min_weight):
            placed = []
            segment_index = {j: k for k, j in enumerate(segment, start=1)}
            for instance, window, edge, flipped, pairs, pair_scores in aligned:
                hits = [(i, segment_index[j]) for i, j in sorted(pairs.items()) if j in segment_index]
                if len(hits) >= 2:
                    placed.append((instance, window, edge, flipped, hits, pair_scores))
            for instance, window, edge, flipped, pairs, pair_scores in copies:
                hits = [(i, segment_index[j]) for i, j in sorted(pairs.items()) if j in segment_index]
                if len({window['token'].iloc[i] for i, _ in hits} & tokens) >= MIN_UNIT_MEMBERS:
                    placed.append((instance, window, edge, flipped, hits, pair_scores))
            if placed:
                candidates.append((reference, self_scores, segment, occupancy, placed))

    # ===============================
    # Describe units, instances and genes
    # ===============================
    # number units by decreasing number of instances
    candidates.sort(key=lambda c: (-len(c[4]), str(c[0]['gene'].iloc[c[2][0]])))
    unit_rows, position_rows, instance_rows, gene_rows = [], [], [], []
    for rank, (reference, self_scores, segment, occupancy, placed) in enumerate(candidates, start=1):
        unit_id = f'M{module}_U{rank}'
        reference_lengths = reference['aa_length'].to_numpy()[segment]
        reference_score = self_scores[segment].sum()
        matched = defaultdict(list)
        records = []
        for instance, window, edge, flipped, hits, pair_scores in placed:
            first, last = hits[0][0], hits[-1][0]
            span = window.iloc[first:last + 1]
            position_of = dict(hits)
            for i, k in hits:
                matched[k].append(window.iloc[i])
            info = instance_info.loc[instance]
            records.append({
                'unit': unit_id, 'module_instance': instance, 'genome': info['genome'], 'contig': info['contig'],
                'orientation': {'+': '-', '-': '+'}[info['orientation']] if flipped else info['orientation'],
                'start_gene': int(span['gene'].min()), 'end_gene': int(span['gene'].max()),
                'n_genes': len(span), 'matched_positions': len(hits), 'completeness': len(hits) / len(segment),
                'n_inserts': len(span) - len(hits),
                'length_deviation': float(np.median([abs(np.log2(window['aa_length'].iloc[i]
                                                                 / reference_lengths[k - 1])) for i, k in hits])),
                'score': sum(pair_scores[i] for i, _ in hits) / reference_score if reference_score > 0 else 0.0,
                'contig_edge': bool(edge),
                '_positions': frozenset(k for _, k in hits),
                'n_cugo_units': span['cugo_number'].nunique(),
                'strand_pattern': ''.join(span['relative_strand']),
                'length_profile': ','.join(str(x) for x in span['aa_length']),
                '_genes': [(row.seqID, int(row.gene), position_of.get(i, 'insert'), row.relative_strand,
                            int(row.aa_length), row.cugo_number, row.COG_ID, row.KEGG_ID, row.Pfam_ID)
                           for i, row in zip(range(first, last + 1), span.itertuples())],
            })

        positions = _describe_positions(unit_id, segment, occupancy, matched)
        position_rows.extend(positions)
        frame = pd.DataFrame(records).sort_values(['genome', 'contig', 'start_gene']).reset_index(drop=True)
        frame['locus'] = _assign_loci(frame)
        frame['genome_loci'] = frame.groupby('genome')['locus'].transform('max')
        frame['unit_instance'] = (frame['genome'] + '_' + unit_id + '_'
                                  + (frame.groupby('genome').cumcount() + 1).astype(str))
        per_genome = frame.groupby('genome')['genome_loci'].first()
        unit_rows.append({
            'unit': unit_id, 'module': module, 'n_positions': len(segment),
            'consensus': ' '.join(p['label'] for p in positions),
            'length_profile': ','.join(str(int(round(p['median_length']))) for p in positions),
            'strand_pattern': ''.join(p['strand'] for p in positions),
            'cugo_segments': _cugo_segments([p['strand'] for p in positions]),
            'unannotated_positions': sum(p['label'] == 'unannotated' for p in positions),
            'instances': len(frame), 'loci': int(per_genome.sum()), 'genomes': len(per_genome),
            'multi_locus_genomes': int((per_genome > 1).sum()), 'max_loci': int(per_genome.max()),
            'complete_fraction': (frame['completeness'] == 1).mean(),
            'median_completeness': frame['completeness'].median(),
            'median_inserts': frame['n_inserts'].median(),
            'median_length_deviation': frame['length_deviation'].median(),
            'single_cugo_fraction': (frame['n_cugo_units'] == 1).mean(),
            'tokens': ','.join(sorted({t for t in reference['token'].iloc[segment] if t})),
        })
        for record in frame.drop(columns='_positions').to_dict('records'):
            for gene in record.pop('_genes'):
                gene_rows.append((record['unit_instance'], unit_id) + gene)
            instance_rows.append(record)
    return unit_rows, position_rows, instance_rows, gene_rows


# ======================================
# Step 3: read the input per module
# ======================================
GENE_DTYPES = {'instance': str, 'seqID': str, 'COG_ID': str, 'KEGG_ID': str, 'Pfam_ID': str,
               'member_key': str, 'other_modules': str, 'role': str, 'relative_strand': str}
UNIT_INSTANCE_INPUT_COLUMNS = ['instance', 'module', 'genome', 'contig', 'orientation', 'genes_before',
                               'genes_after']
INSTANCE_DTYPES = {'instance': str, 'genome': str, 'contig': str, 'orientation': str}
SPLIT_CHUNK_ROWS = 100_000     # rows read at a time when splitting the input tables by module


def _split_by_module(path: str, columns: list, dtype: dict, directory: Path, prefix: str) -> Counter:
    """Split a table into one file per module, so that a worker can read the module it needs.

    Reads SPLIT_CHUNK_ROWS rows at a time and appends them to the files of their modules, so the
    table is never held in memory as a whole. Returns the number of rows per module.
    """
    rows = Counter()
    for chunk in pd.read_csv(path, sep='\t', usecols=columns, dtype=dtype, keep_default_na=False,
                             chunksize=SPLIT_CHUNK_ROWS):
        for module, group in chunk.groupby('module', sort=False):
            group.to_csv(directory / f'{prefix}_{module}.tsv', sep='\t', index=False,
                         header=module not in rows, mode='a')
            rows[module] += len(group)
    return rows


def _partition_module_files(module: int, genes_path: Path, instances_path: Path, max_gap: int,
                            max_flank: int, unit_min_weight: float, min_occupancy: float,
                            min_weight_high: float = None) -> tuple:
    """Read one module's genes and instances and partition it into units (worker).

    Reading the files here keeps the data of all modules out of the main process. Returns the tables of
    _partition_module(), with the unit gene rows as TSV text plus their number.
    """
    genes = pd.read_csv(genes_path, sep='\t', keep_default_na=False, dtype=GENE_DTYPES)
    instances = pd.read_csv(instances_path, sep='\t', keep_default_na=False, dtype=INSTANCE_DTYPES)
    unit_rows, position_rows, instance_rows, gene_rows = _partition_module(
        module, genes, instances, max_gap, max_flank, unit_min_weight, min_occupancy, min_weight_high)
    return unit_rows, position_rows, instance_rows, _tsv_lines(gene_rows), len(gene_rows)


# ======================================
# Step 3: overlaps and primary instances
# ======================================
def _unit_key(unit: str) -> tuple:
    """Return the module and unit number of a unit name: 'M12_U3' -> (12, 3).

    Used to sort units by number, as sorting the names as text would put M10 before M2.
    """
    module, rank = unit.split('_')
    return int(module[1:]), int(rank[1:])


def _unit_module(unit: str) -> int:
    """Return the module number of a unit name: 'M12_U3' -> 12."""
    return _unit_key(unit)[0]


class _Overlaps:
    """Counts the genes of each group (unit or merged module) and the genes each pair of groups shares.

    Genes can be added in parts, so the overlaps of a table that is too large for memory can be counted.
    """

    def __init__(self, name: str, sort_key):
        """Start with empty counts.

        name: 'unit' or 'module', used for the column names; sort_key: function that puts groups in order.
        """
        self.name = name
        self.sort_key = sort_key
        self.size = Counter()
        self.shared = Counter()

    def update(self, groups: pd.Series, genes: pd.Series):
        """Add group/gene combinations; all rows of a gene must be in the same call.

        Counts each gene once per group. For the genes that are in more than one group, it counts how many have
        the same set of groups and adds that number to every pair in the set.
        """
        frame = pd.DataFrame({'group': groups, 'gene': genes}).drop_duplicates()
        self.size.update(frame['group'].value_counts().to_dict())
        for groups_of_gene, n in frame[frame.duplicated('gene', keep=False)].groupby('gene')['group'].agg(
                lambda g: tuple(sorted(g, key=self.sort_key))).value_counts().items():
            for pair in combinations(groups_of_gene, 2):
                self.shared[pair] += n

    def table(self) -> pd.DataFrame:
        """Return a table with one row per pair of groups that share genes.

        Expresses the shared genes as a fraction of each group and flags pairs that share at least LARGE_OVERLAP
        of the smaller one. The largest overlap (relative to the smaller group) comes first.
        """
        name = self.name
        rows = [(a, b, self.size[a], self.size[b], n, n / self.size[a], n / self.size[b])
                for (a, b), n in self.shared.items()]
        rows.sort(key=lambda r: (-max(r[5], r[6]), -r[4], self.sort_key(r[0]), self.sort_key(r[1])))
        table = pd.DataFrame(rows, columns=[f'{name}_1', f'{name}_2', 'genes_1', 'genes_2', 'shared_genes',
                                            'fraction_1', 'fraction_2'])
        table['large_overlap'] = table[['fraction_1', 'fraction_2']].max(axis=1) >= LARGE_OVERLAP
        return table


def _secondary_instances(genes: pd.DataFrame, n_positions: dict) -> set:
    """Find the unit instances that are not primary: a better instance covers the same locus.

    Instances are ranked by matched positions x completeness, so neither a long unit that is mostly
    missing nor a short complete one wins by default. Going from best to worst, an instance is
    secondary when at least LARGE_OVERLAP of its genes are in primary instances ranked above it.

    genes: unit_instance, unit and seqID of the genes at unit positions, all rows of a genome;
    n_positions: unit -> number of positions. Returns the names of the secondary instances.
    """
    matched = genes['unit_instance'].value_counts()
    # only genes in several instances matter
    shared = genes[genes.duplicated('seqID', keep=False)]
    unit_of = dict(zip(shared['unit_instance'], shared['unit']))
    genes_of = shared.groupby('unit_instance')['seqID'].agg(list).to_dict()

    def rank(instance):
        """Return the sort key of an instance: best first, ties broken by matched positions, then name."""
        n, unit = int(matched[instance]), unit_of[instance]
        return -n * n / n_positions[unit], -n, _unit_key(unit), instance

    covered, secondary = set(), set()
    for instance in sorted(genes_of, key=rank):
        if sum(gene in covered for gene in genes_of[instance]) >= LARGE_OVERLAP * matched[instance]:
            secondary.add(instance)
        else:
            covered.update(genes_of[instance])
    return secondary


def _find_overlaps(unit_genes_path: str, n_genes: int, n_positions: dict, directory: Path) -> tuple:
    """Compare the genes at unit positions (not inserts) between units, merged modules and unit instances.

    The unit genes are first split into temporary files by genome, so that all rows of a gene are
    compared together without holding the table in memory. The files are then read one by one to count
    shared genes (_Overlaps) and to find instances that are not primary (_secondary_instances).

    n_positions: unit -> number of positions.
    Returns (unit overlaps, module overlaps, unit instances that are not primary).
    """
    n_buckets = 1 + n_genes // OVERLAP_BUCKET_ROWS
    for chunk in pd.read_csv(unit_genes_path, sep='\t', usecols=['unit_instance', 'unit', 'seqID', 'unit_position'],
                             dtype=str, chunksize=SPLIT_CHUNK_ROWS):
        chunk = chunk.loc[chunk['unit_position'] != 'insert', ['unit_instance', 'unit', 'seqID']]
        genome = chunk['seqID'].str.rsplit('___', n=1).str[0]
        bucket = pd.util.hash_array(genome.to_numpy(dtype=object)) % n_buckets
        for b, group in chunk.groupby(bucket):
            group.to_csv(directory / f'overlap_{b}.tsv', sep='\t', index=False, header=False, mode='a')

    units, modules = _Overlaps('unit', _unit_key), _Overlaps('module', int)
    secondary = set()
    for path in sorted(directory.glob('overlap_*.tsv')):
        genes = pd.read_csv(path, sep='\t', names=['unit_instance', 'unit', 'seqID'], dtype=str)
        units.update(genes['unit'], genes['seqID'])
        modules.update(genes['unit'].map({u: _unit_module(u) for u in genes['unit'].unique()}), genes['seqID'])
        secondary |= _secondary_instances(genes, n_positions)
    return units.table(), modules.table(), secondary


def _write_primary(source: Path, path: str, secondary: set):
    """Write the final unit instance table, with a header and the primary column.

    Which instances are primary is only known once all units are finished. The rows are therefore first
    written to a temporary file (source), and copied from there to path line by line.
    """
    with open(source) as rows, open(path, 'w') as out:
        out.write('\t'.join(UNIT_INSTANCE_COLUMNS) + '\n')
        for row in rows:
            instance = row.split('\t', 1)[0]
            out.write(row.rstrip('\n') + f'\t{instance not in secondary}\n')


def _overlapping_units(unit_overlaps: pd.DataFrame) -> dict:
    """Return {unit: comma-separated units with which it has a large overlap}, for the units table.

    Goes through the flagged pairs of the unit overlap table and lists each unit with its partners.
    """
    partners = defaultdict(list)
    for pair in unit_overlaps[unit_overlaps['large_overlap']].itertuples():
        partners[pair.unit_1].append(pair.unit_2)
        partners[pair.unit_2].append(pair.unit_1)
    return {unit: ','.join(sorted(others, key=_unit_key)) for unit, others in partners.items()}


# ======================================
# aastk cugo_units_partition CLI FUNCTION
# ======================================
def _check_max_flank(genes_path: str, max_flank: int):
    """Warn when --max_flank differs from the value used to write the instance gene table.

    The number of flanking genes before the first member of an instance shows which value was used; the
    largest one in the first SPLIT_CHUNK_ROWS rows is compared with max_flank.
    """
    head = pd.read_csv(genes_path, sep='\t', usecols=['instance', 'position', 'role'], nrows=SPLIT_CHUNK_ROWS)
    flanks = head[head['role'] == 'member'].groupby('instance', sort=False)['position'].min() - 1
    # the last instance may be cut off by nrows, but its first member is still its lowest position read
    if len(flanks) and flanks.max() != max_flank:
        logger.warning(f"{genes_path} has up to {flanks.max()} flanking genes per side, but --max_flank (default: "
                       f"--max_gap) is {max_flank}; use the --max_gap and --max_flank of the cugo_units run that wrote it")


def partition_units(instances_path: str,
                    genes_path: str,
                    output_dir: str = None,
                    dataset: str = None,
                    max_gap: int = 5,
                    max_flank: int = None,
                    unit_min_weight: float = 0.5,
                    partition_min_weight_high: float = None,
                    min_occupancy: float = 0.5,
                    threads: int = 1,
                    force: bool = False) -> tuple:
    """Step 3: partition every merged module into units and place the unit instances.

    Splits the module instance and instance gene tables of module_instances() by module, partitions the
    modules in parallel (_partition_module), and then compares the units to find overlaps and the primary
    instance at each locus (_find_overlaps). max_gap and max_flank must be the values used in
    module_instances() (--cugo_border is read from the tables). The genes of a module are grouped on
    unit_min_weight, or on partition_min_weight_high if that is given (_unit_partition); unit_min_weight
    is always used to cut the units (_segments).

    Writes <dataset>_units.tsv (unit types), <dataset>_unit_positions.tsv (consensus positions),
    <dataset>_unit_instances.tsv, <dataset>_unit_genes.tsv, and <dataset>_unit_overlaps.tsv and
    <dataset>_module_overlaps.tsv (genes shared by pairs of units and of merged modules; a module's
    genes are those at the positions of its units). The primary column of the unit instances is False
    where a better unit instance covers the same genes. Returns the paths in the order of UNIT_TABLES.

    Memory: the input tables are split into one temporary file per module (next to the output),
    each worker reads only its own module, at most TASKS_PER_THREAD modules per thread are in
    flight, and unit instances and genes are written as modules finish. Peak memory therefore
    follows the largest modules, not the size of the dataset.
    """
    # ===============================
    # Check options and set up output file paths
    # ===============================
    if not 0.0 < unit_min_weight <= 1.0:
        raise ValueError('--unit_min_weight must be larger than 0 and at most 1')
    if partition_min_weight_high is not None and not 0.0 < partition_min_weight_high <= 1.0:
        raise ValueError('--partition_min_weight_high must be larger than 0 and at most 1')
    if not 0.0 < min_occupancy <= 1.0:
        raise ValueError('--min_occupancy must be larger than 0 and at most 1')
    max_flank = _flank_size(max_gap, max_flank)
    for path in (instances_path, genes_path):
        if not Path(path).is_file():
            raise FileNotFoundError(f"Not found: {path}")
    missing = set(UNIT_INSTANCE_INPUT_COLUMNS) - set(pd.read_csv(instances_path, sep='\t', nrows=0).columns)
    if missing:
        raise ValueError(f"{instances_path} lacks {', '.join(sorted(missing))}; write it again with cugo_units")
    if dataset is None:
        dataset = Path(instances_path).stem.removesuffix('_module_instances')
    paths = {name: ensure_path(output_dir, f'{dataset}_{name}.tsv', force=force)
             for name in UNIT_TABLES}

    # ===============================
    # Partition modules in parallel
    # ===============================
    logger.info("Step 3: partitioning modules into units")
    _check_max_flank(genes_path, max_flank)
    units, positions = [], []
    n_unit_instances, n_genes = 0, 0
    genomes = set()
    with tempfile.TemporaryDirectory(prefix=f'.{dataset}_split_', dir=Path(paths['units']).parent) as tmp:
        tmp = Path(tmp)
        logger.info("Splitting module instances and instance genes by module")
        gene_rows_per_module = _split_by_module(genes_path, GENE_COLUMNS, GENE_DTYPES, tmp, 'genes')
        _split_by_module(instances_path, UNIT_INSTANCE_INPUT_COLUMNS, INSTANCE_DTYPES, tmp, 'instances')
        # largest modules first, so the slowest tasks do not end up last
        modules = sorted(gene_rows_per_module, key=lambda m: (-gene_rows_per_module[m], m))

        with ProcessPoolExecutor(max_workers=threads, mp_context=multiprocessing.get_context('spawn')) as executor, \
                open(tmp / 'unit_instances.tsv', 'w') as instances_file, \
                open(paths['unit_genes'], 'w') as genes_file:
            genes_file.write('\t'.join(UNIT_GENE_COLUMNS) + '\n')

            tasks = ((module, tmp / f'genes_{module}.tsv', tmp / f'instances_{module}.tsv', max_gap,
                      max_flank, unit_min_weight, min_occupancy, partition_min_weight_high) for module in modules)
            with tqdm(total=len(modules), desc='Partitioning modules', unit='module') as bar:
                for unit_rows, position_rows, instance_rows, gene_text, n_rows in _ordered_results(
                        executor, _partition_module_files, tasks, threads):
                    units += unit_rows
                    positions += position_rows
                    if instance_rows:
                        frame = pd.DataFrame(instance_rows, columns=UNIT_INSTANCE_COLUMNS[:-1])
                        frame.to_csv(instances_file, sep='\t', index=False, header=False, float_format='%.4f')
                        genomes.update(frame['genome'].unique())
                        n_unit_instances += len(frame)
                    genes_file.write(gene_text)
                    n_genes += n_rows
                    bar.update(1)

        # ===============================
        # Find overlaps and primary instances
        # ===============================
        logger.info("Comparing units and modules for shared genes")
        unit_overlaps, module_overlaps, secondary = _find_overlaps(
            paths['unit_genes'], n_genes, {unit['unit']: unit['n_positions'] for unit in units}, tmp)
        _write_primary(tmp / 'unit_instances.tsv', paths['unit_instances'], secondary)

    # ===============================
    # Write overlap, unit and position tables
    # ===============================
    unit_overlaps.to_csv(paths['unit_overlaps'], sep='\t', index=False, float_format='%.4f')
    module_overlaps.to_csv(paths['module_overlaps'], sep='\t', index=False, float_format='%.4f')
    units = pd.DataFrame(units, columns=UNIT_COLUMNS)
    units['overlapping_units'] = units['unit'].map(_overlapping_units(unit_overlaps))
    units = units.iloc[sorted(range(len(units)), key=lambda i: _unit_key(units['unit'].iloc[i]))]
    units.to_csv(paths['units'], sep='\t', index=False, float_format='%.4f')
    positions = pd.DataFrame(positions, columns=POSITION_COLUMNS)
    positions = positions.iloc[sorted(range(len(positions)),
                                      key=lambda i: (_unit_key(positions['unit'].iloc[i]), positions['position'].iloc[i]))]
    positions.to_csv(paths['unit_positions'], sep='\t', index=False, float_format='%.4f')

    logger.info(f"Partitioned {len(modules)} modules into {len(units)} units "
                f"({units['n_positions'].median() if len(units) else 0:g} positions median, "
                f"{int(units['unannotated_positions'].gt(0).sum())} with unannotated positions); "
                f"{n_unit_instances} unit instances in {len(genomes)} genomes")
    logger.info(f"{int(units['overlapping_units'].notna().sum())} units share at least {LARGE_OVERLAP:.0%} of the genes "
                f"of the smaller unit with another unit ({int(unit_overlaps['large_overlap'].sum())} pairs of units, "
                f"{int(module_overlaps['large_overlap'].sum())} pairs of modules)")
    logger.info(f"{n_unit_instances - len(secondary)} of {n_unit_instances} unit instances are primary")
    for name, path in paths.items():
        logger.info(f"Wrote {path}")
    return tuple(paths.values())


# ======================================
# aastk cugo_units_export CLI FUNCTION
# ======================================
SEQUENCE_BATCH = 900           # proteins per database query


def _sequences_dir(output_dir: str, dataset: str) -> Path:
    """Return the directory of the exported sequences: <dataset>_unit_sequences in the output directory."""
    return Path(output_dir or '.') / f'{dataset}_unit_sequences'


def _exported_files(directory: Path) -> list:
    """List the FASTA files written by an earlier export_unit_sequences() run.

    Recognises them by their name and location (<unit>/<unit>_pos<position>.faa), so other files in the
    directory are never mistaken for exported ones.
    """
    return sorted(directory.glob('M*_U*/M*_U*_pos*.faa'))


def _check_export_dir(directory: Path, force: bool):
    """Stop when an export would overwrite an earlier one, unless force is set.

    Raises a FileExistsError if the directory holds exported FASTA files, or if its path is a file.
    """
    if directory.exists() and not directory.is_dir():
        raise FileExistsError(f"Path already exists and is not a directory: {directory}")
    if not force and _exported_files(directory):
        raise FileExistsError(f"Unit sequences already exist in {directory}")


def _unit_members(unit_genes_path: str):
    """Go through the unit gene table unit by unit, leaving out inserted genes.

    Reads the table in chunks and keeps the rows of the last unit of a chunk until the next one is read, as
    that unit may continue there. Only one chunk and one unit are in memory. The table must be grouped by
    unit, as written by partition_units(); a ValueError is raised if it is not.

    Yields (unit, table with columns unit, seqID and unit_position).
    """
    done, pending = set(), None
    for chunk in pd.read_csv(unit_genes_path, sep='\t', usecols=['unit', 'seqID', 'unit_position'], dtype=str,
                             keep_default_na=False, chunksize=SPLIT_CHUNK_ROWS):
        if chunk.empty:   # a table without units is read as one empty chunk
            continue
        if pending is not None:
            chunk = pd.concat([pending, chunk])
        if done & set(chunk['unit']):
            raise ValueError(f"{unit_genes_path} is not grouped by unit")
        last = chunk['unit'].iloc[-1]
        for unit, group in chunk[chunk['unit'] != last].groupby('unit', sort=False):
            done.add(unit)
            yield unit, group[group['unit_position'] != 'insert']
        pending = chunk[chunk['unit'] == last]
    if pending is not None:
        yield last, pending[pending['unit_position'] != 'insert']


def _read_sequences(conn, seq_ids: list) -> dict:
    """Return {seqID: protein sequence} of the proteins that have a sequence in the database.

    Queries SEQUENCE_BATCH proteins at a time, as SQLite limits the number of values in a query, and
    decompresses the stored sequences.
    """
    sequences = {}
    for start in range(0, len(seq_ids), SEQUENCE_BATCH):
        batch = seq_ids[start:start + SEQUENCE_BATCH]
        placeholders = ','.join('?' * len(batch))
        sequences.update((seq_id, decompress_sequence(blob)) for seq_id, blob in conn.execute(
            f"SELECT seqID, protein_seq FROM protein_data WHERE seqID IN ({placeholders})", batch) if blob)
    return sequences


def export_unit_sequences(db_path: str,
                          unit_genes_path: str,
                          output_dir: str = None,
                          force: bool = False) -> str:
    """Write the protein sequences of all members of all units as FASTA files (aastk cugo_units_export).

    Goes through the unit gene table of partition_units() unit by unit, reads the sequences of the genes at
    each position from the database and writes them to one directory per unit with one file per position:
    <dataset>_unit_sequences/<unit>/<unit>_pos<position>.faa, with seqIDs as headers.

    Members are the proteins at the positions of a unit, in all its instances; inserted genes are left
    out. A protein that is in several units is written for each of them. With force, FASTA files of an
    earlier export in the same directory are removed first, so no files of units that no longer exist
    stay behind.

    Returns the path of the <dataset>_unit_sequences directory.
    """
    # ===============================
    # Check input and output directory
    # ===============================
    for path in (db_path, unit_genes_path):
        if not Path(path).is_file():
            raise FileNotFoundError(f"Not found: {path}")
    directory = _sequences_dir(output_dir, Path(unit_genes_path).stem.removesuffix('_unit_genes'))
    _check_export_dir(directory, force)

    n_units, n_files, n_sequences, n_missing = 0, 0, 0, 0
    conn = _connect_readonly(db_path)
    try:
        # ===============================
        # Check the database and remove an earlier export
        # ===============================
        # find out that the database does not fit the table before an earlier export is removed
        head = pd.read_csv(unit_genes_path, sep='\t', usecols=['unit', 'seqID', 'unit_position'], dtype=str,
                           nrows=SEQUENCE_BATCH)
        if len(head) and not _read_sequences(conn, head['seqID'].tolist()):
            raise ValueError(f"{db_path} has none of the sequences of the first {len(head)} genes in "
                             f"{unit_genes_path}; use the database of the cugo_units run")
        old_files = _exported_files(directory)
        if old_files:
            logger.warning(f"Removing {len(old_files)} FASTA files of an earlier export in {directory}")
            for path in old_files:
                path.unlink()
            for unit_dir in {path.parent for path in old_files}:
                if not any(unit_dir.iterdir()):
                    unit_dir.rmdir()

        # ===============================
        # Write one FASTA file per unit position
        # ===============================
        directory.mkdir(parents=True, exist_ok=True)
        for unit, members in tqdm(_unit_members(unit_genes_path), desc='Exporting unit sequences', unit='unit'):
            n_units += 1
            unit_dir = directory / unit
            unit_dir.mkdir(exist_ok=True)
            for position, group in members.groupby('unit_position', sort=False):
                n_written = 0
                seq_ids = group['seqID'].drop_duplicates().tolist()
                with open(unit_dir / f'{unit}_pos{position}.faa', 'w') as out:
                    for start in range(0, len(seq_ids), SEQUENCE_BATCH):
                        batch = seq_ids[start:start + SEQUENCE_BATCH]
                        sequences = _read_sequences(conn, batch)
                        out.writelines(f'>{s}\n{sequences[s]}\n' for s in batch if s in sequences)
                        n_written += len(sequences)
                n_files += 1
                n_sequences += n_written
                n_missing += len(seq_ids) - n_written
    finally:
        conn.close()
    if n_missing:
        logger.warning(f"{n_missing} unit members have no sequence in {db_path} and were left out")
    logger.info(f"Wrote {n_sequences} sequences to {n_files} FASTA files of {n_units} units in {directory}")
    return str(directory)


# ======================================
# aastk cugo_units CLI FUNCTION
# ======================================
def cugo_units(db_path: str,
               cog_nodes: str = None,
               kegg_nodes: str = None,
               pfam_nodes: str = None,
               output_dir: str = None,
               genome_id_list: str = None,
               taxonomy_list: str = None,
               taxonomy_column: str = None,
               merge_min_overlap: float = 0.3,
               max_gap: int = 5,
               max_flank: int = None,
               cugo_border: bool = False,
               min_instance_members: int = 2,
               unit_min_weight: float = 0.5,
               partition_min_weight_high: float = None,
               min_occupancy: float = 0.5,
               export: bool = False,
               threads: int = 1,
               force: bool = False) -> tuple:
    """Go from network modules to genomic units: run steps 1-3 (aastk cugo_units).

    Checks the options and existing output first, so a long run does not fail at the end. Then merges the
    modules and locates their instances (module_instances) and partitions the modules into units
    (partition_units). With export, also writes the protein sequences of the units (export_unit_sequences).

    Returns the paths of the unit tables, in the order of UNIT_TABLES.
    """
    # ===============================
    # Check options and existing output
    # ===============================
    if not 0.0 < unit_min_weight <= 1.0:
        raise ValueError('--unit_min_weight must be larger than 0 and at most 1')
    if partition_min_weight_high is not None and not 0.0 < partition_min_weight_high <= 1.0:
        raise ValueError('--partition_min_weight_high must be larger than 0 and at most 1')
    if not 0.0 < min_occupancy <= 1.0:
        raise ValueError('--min_occupancy must be larger than 0 and at most 1')
    # fail on existing step 3 output before the steps 1-2 run
    dataset = _dataset_name(db_path, genome_id_list, taxonomy_list)
    for name in UNIT_TABLES:
        ensure_path(output_dir, f'{dataset}_{name}.tsv', force=force)
    if export:
        _check_export_dir(_sequences_dir(output_dir, dataset), force)

    # ===============================
    # Run steps 1-3 and export
    # ===============================
    _, instances_path, genes_path = module_instances(
        db_path=db_path, cog_nodes=cog_nodes, kegg_nodes=kegg_nodes, pfam_nodes=pfam_nodes,
        output_dir=output_dir, genome_id_list=genome_id_list, taxonomy_list=taxonomy_list,
        taxonomy_column=taxonomy_column, merge_min_overlap=merge_min_overlap, max_gap=max_gap,
        max_flank=max_flank, cugo_border=cugo_border, min_instance_members=min_instance_members,
        threads=threads, force=force)
    unit_paths = partition_units(instances_path=instances_path, genes_path=genes_path, output_dir=output_dir,
                                 max_gap=max_gap, max_flank=max_flank, unit_min_weight=unit_min_weight,
                                 partition_min_weight_high=partition_min_weight_high,
                                 min_occupancy=min_occupancy, threads=threads, force=force)
    if export:
        export_unit_sequences(db_path=db_path, unit_genes_path=unit_paths[UNIT_TABLES.index('unit_genes')],
                              output_dir=output_dir, force=force)
    return unit_paths
