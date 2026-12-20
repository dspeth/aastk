#!/usr/bin/env python3
"""From annotation network modules to genomic units (top-down CUGO).

Step 1 - merge modules: modules from COG, KEGG and Pfam networks (`aastk network --partition`)
are merged when they label the same proteins. Two source modules are linked when the proteins
they share make up at least --merge_min_overlap of the smaller module; merged modules are the
connected components of these links. A protein whose labels fall in different merged modules
is a member of each of them.

Step 2 - module instances: every contig is walked in gene order (gene_callers_id) and the
proteins of each merged module are grouped into instances: runs of members separated by at
most --max_gap other genes. A module can have any number of instances per genome (separate
loci, or copies); each is reported separately. An instance spans its first to last member,
including the non-member genes between them (inserts, annotated or not), plus up to --max_gap
flanking genes on each side, so unannotated genes at the edges of a unit are kept as well.
Instances are oriented on the majority strand of their members, so gene order and length
profiles read in the same direction in every genome. nearest_instance gives the number of genes
to the closest other instance of the same module on the same contig: small values point to one
locus split by an insertion longer than --max_gap, large values to separate loci.
"""
import logging
import multiprocessing
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from tqdm import tqdm

from aastk.network import _connect_readonly, select_genomes
from aastk.util import ensure_path

logger = logging.getLogger(__name__)

SOURCES = ['COG', 'KEGG', 'Pfam']
GENOMES_PER_TASK = 25

MERGED_MODULE_COLUMNS = ['module', 'source_modules', 'n_source_modules', 'n_annotations', 'member_proteins',
                         'instance_members', 'instances', 'genomes', 'multi_instance_genomes', 'max_instances',
                         'median_genes', 'single_cugo_fraction', 'annotations']
INSTANCE_COLUMNS = ['instance', 'module', 'genome', 'contig', 'copy', 'genome_copies', 'orientation',
                    'start_gene', 'end_gene', 'n_genes', 'n_members', 'n_distinct_members', 'n_inserts',
                    'n_unannotated_inserts', 'repeated_members', 'n_cugo_units', 'contig_edge', 'nearest_instance',
                    'strand_pattern', 'length_profile', 'member_profile']
GENE_COLUMNS = ['instance', 'module', 'position', 'role', 'seqID', 'gene', 'relative_strand', 'aa_length',
                'cugo_number', 'COG_ID', 'KEGG_ID', 'Pfam_ID', 'other_modules']


# ======================================
# Input: node tables with modules
# ======================================
def load_source_modules(nodes_paths: dict) -> dict:
    """Read {source: nodes TSV} and return {source: {annotation: 'source:module'}}."""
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
    """Warn when a node table's annotations hardly occur in its database column (swapped inputs)."""
    for source, mapping in labels.items():
        column = SOURCES.index(source)
        seen = {triple[column] for triple in triples}
        found = sum(1 for annotation in mapping if annotation in seen)
        if found < 0.5 * len(mapping):
            logger.warning(f"Only {found} of {len(mapping)} {source} module annotations occur in the "
                           f"{source}_ID column; is the node table for the right source?")


# ======================================
# Step 1: merge modules across sources
# ======================================
def _count_triples(db_path: str, genome_ids: list) -> Counter:
    """Count (COG_ID, KEGG_ID, Pfam_ID) combinations of proteins in a batch of genomes (worker)."""
    triples = Counter()
    conn = _connect_readonly(db_path)
    try:
        for genome_id in genome_ids:
            triples.update(conn.execute(
                "SELECT COG_ID, KEGG_ID, Pfam_ID FROM protein_data WHERE seqID >= ? AND seqID < ?",
                (f'{genome_id}___', f'{genome_id}__`')))
    finally:
        conn.close()
    return triples


def _protein_labels(labels: dict, triple: tuple) -> list:
    return [labels[source][annotation] for source, annotation in zip(SOURCES, triple)
            if source in labels and annotation in labels[source]]


def merge_modules(labels: dict, triples: Counter, min_overlap: float) -> tuple:
    """Merge source modules that label the same proteins.

    Returns ({source module: merged module}, merged module table without instance statistics).
    Merged modules are numbered 1, 2, ... by decreasing number of member proteins."""
    size = Counter()      # proteins per source module
    shared = Counter()    # proteins per pair of source modules
    for triple, count in triples.items():
        found = _protein_labels(labels, triple)
        size.update({label: count for label in found})
        for i in range(len(found)):
            for j in range(i + 1, len(found)):
                shared[tuple(sorted((found[i], found[j])))] += count

    # source modules whose annotations never occur in the selected genomes are left out
    names = sorted(size)
    index = {name: i for i, name in enumerate(names)}
    links = [(a, b) for (a, b), n in shared.items() if n / min(size[a], size[b]) >= min_overlap]
    adjacency = coo_matrix((np.ones(len(links)), ([index[a] for a, _ in links], [index[b] for _, b in links])),
                           shape=(len(names), len(names)))
    _, component = connected_components(adjacency, directed=False)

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
# Step 2: module instances
# ======================================
_WORKER = {}


def _init_worker(labels: dict, merged: dict, max_gap: int, min_members: int):
    # annotation -> merged modules, per source
    _WORKER['modules'] = {source: {a: merged[label] for a, label in mapping.items() if label in merged}
                          for source, mapping in labels.items()}
    _WORKER['max_gap'] = max_gap
    _WORKER['min_members'] = min_members


def _gene_modules(cog: str, kegg: str, pfam: str) -> tuple:
    found = set()
    for source, annotation in zip(SOURCES, (cog, kegg, pfam)):
        module = _WORKER['modules'].get(source, {}).get(annotation)
        if module is not None:
            found.add(module)
    return tuple(sorted(found))


def _member_key(gene: tuple, module: int) -> str:
    """Identity of a member gene within its module: its annotations that belong to the module."""
    parts = [annotation for source, annotation in zip(SOURCES, gene[5:8])
             if _WORKER['modules'].get(source, {}).get(annotation) == module]
    return '/'.join(parts)


def _contig_instances(genome_id: str, contig: str, genes: list) -> list:
    """Find module instances on one contig. genes: (gene, seqID, aa_length, strand, cugo, COG, KEGG, Pfam, modules)
    in gene order. Returns (module, start index, end index) per instance."""
    max_gap, min_members = _WORKER['max_gap'], _WORKER['min_members']
    positions = defaultdict(list)
    for i, gene in enumerate(genes):
        for module in gene[8]:
            positions[module].append(i)
    found = []
    for module, pos in positions.items():
        run = [pos[0]]
        for p in pos[1:] + [None]:
            if p is not None and p - run[-1] - 1 <= max_gap:
                run.append(p)
                continue
            if len({_member_key(genes[i], module) for i in run}) >= min_members:
                found.append((module, run))
            if p is not None:
                run = [p]
    return found


def _instance_rows(genome_id: str, contig: str, genes: list, module: int, run: list) -> tuple:
    max_gap = _WORKER['max_gap']
    first, last = run[0], run[-1]
    lo, hi = max(0, first - max_gap), min(len(genes) - 1, last + max_gap)
    member_set = set(run)
    plus = sum(1 for i in run if genes[i][3] == '+')
    orientation = '+' if plus >= len(run) - plus else '-'
    indices = list(range(lo, hi + 1))
    if orientation == '-':
        indices.reverse()

    span = [i for i in indices if first <= i <= last]
    keys = [_member_key(genes[i], module) for i in span if i in member_set]
    inserts = [i for i in span if i not in member_set]

    def relative(strand):
        return '>' if strand == orientation else '<'

    instance = {
        'module': module, 'genome': genome_id, 'contig': contig, 'orientation': orientation,
        'start_gene': genes[first][0], 'end_gene': genes[last][0],
        'n_genes': len(span), 'n_members': len(run), 'n_distinct_members': len(set(keys)),
        'n_inserts': len(inserts),
        'n_unannotated_inserts': sum(1 for i in inserts if all(a == 'NA' for a in genes[i][5:8])),
        'repeated_members': len(keys) - len(set(keys)),
        'n_cugo_units': len({genes[i][4] for i in span}),
        'contig_edge': first < max_gap or last > len(genes) - 1 - max_gap,
        'strand_pattern': ''.join(relative(genes[i][3]) for i in span),
        'length_profile': ','.join(str(genes[i][2]) for i in span),
        'member_profile': ','.join(_member_key(genes[i], module) if i in member_set else '-' for i in span),
    }
    gene_rows = []
    for position, i in enumerate(indices, start=1):
        gene = genes[i]
        role = 'member' if i in member_set else ('insert' if first <= i <= last else 'flank')
        gene_rows.append([module, position, role, gene[1], gene[0], relative(gene[3]), gene[2], gene[4],
                          gene[5], gene[6], gene[7], ','.join(str(m) for m in gene[8] if m != module)])
    return instance, gene_rows


def _find_batch_instances(db_path: str, genome_ids: list) -> tuple:
    """Find module instances in a batch of genomes (worker). Returns (instances, gene rows)."""
    query = """
        SELECT seqID, parent_ID, aa_length, strand, cugo_number, COG_ID, KEGG_ID, Pfam_ID
        FROM protein_data WHERE seqID >= ? AND seqID < ?
    """
    instances, gene_rows = [], []
    conn = _connect_readonly(db_path)
    try:
        for genome_id in genome_ids:
            contigs = defaultdict(list)
            for seq_id, contig, aa_length, strand, cugo, cog, kegg, pfam in conn.execute(
                    query, (f'{genome_id}___', f'{genome_id}__`')):
                gene = int(seq_id.rsplit('___', 1)[1])
                contigs[contig].append((gene, seq_id, aa_length, strand, cugo, cog, kegg, pfam,
                                        _gene_modules(cog, kegg, pfam)))
            genome_instances = []
            for contig in sorted(contigs):
                genes = sorted(contigs[contig])
                for module, run in _contig_instances(genome_id, contig, genes):
                    genome_instances.append((module, contig, run[0], run[-1],
                                             _instance_rows(genome_id, contig, genes, module, run)))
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
    return instances, gene_rows


def _batches(genome_ids: list) -> list:
    return [genome_ids[i:i + GENOMES_PER_TASK] for i in range(0, len(genome_ids), GENOMES_PER_TASK)]


def _instance_statistics(table: pd.DataFrame, instances: pd.DataFrame) -> pd.DataFrame:
    if instances.empty:
        stats = pd.DataFrame(index=table['module'])
    else:
        grouped = instances.groupby('module')
        per_genome = instances.groupby(['module', 'genome']).size()
        stats = pd.DataFrame({
            'instance_members': grouped['n_members'].sum(),
            'instances': grouped.size(),
            'genomes': grouped['genome'].nunique(),
            'multi_instance_genomes': (per_genome > 1).groupby(level='module').sum(),
            'max_instances': per_genome.groupby(level='module').max(),
            'median_genes': grouped['n_genes'].median(),
            'single_cugo_fraction': grouped['n_cugo_units'].apply(lambda s: (s == 1).mean()),
        })
    table = table.join(stats, on='module')
    for col in ('instance_members', 'instances', 'genomes', 'multi_instance_genomes', 'max_instances'):
        table[col] = table[col].fillna(0).astype(int)
    return table[MERGED_MODULE_COLUMNS]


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
               min_instance_members: int = 2,
               threads: int = 1,
               force: bool = False) -> tuple:
    """Merge network modules across annotation sources and locate their instances in the genomes.

    Writes <dataset>_merged_modules.tsv (one row per merged module), <dataset>_module_instances.tsv
    (one row per instance) and <dataset>_instance_genes.tsv (one row per gene of each instance,
    with role member / insert / flank).
    """
    if not Path(db_path).is_file():
        raise FileNotFoundError(f"Database not found: {db_path}")
    if not 0.0 < merge_min_overlap <= 1.0:
        raise ValueError('--merge_min_overlap must be larger than 0 and at most 1')
    if max_gap < 0:
        raise ValueError('--max_gap must be 0 or larger')
    if min_instance_members < 1:
        raise ValueError('--min_instance_members must be at least 1')
    nodes_paths = {source: path for source, path in zip(SOURCES, (cog_nodes, kegg_nodes, pfam_nodes)) if path}
    labels = load_source_modules(nodes_paths)

    name_parts = [Path(db_path).name.split('.')[0]]
    for filter_path in (genome_id_list, taxonomy_list):
        if filter_path:
            name_parts.append(Path(filter_path).stem)
    name_parts.append('cugo_units')
    dataset = '_'.join(name_parts)
    modules_path = ensure_path(output_dir, f'{dataset}_merged_modules.tsv', force=force)
    instances_path = ensure_path(output_dir, f'{dataset}_module_instances.tsv', force=force)
    genes_path = ensure_path(output_dir, f'{dataset}_instance_genes.tsv', force=force)

    genome_ids = select_genomes(db_path=db_path, genome_id_list=genome_id_list,
                                taxonomy_list=taxonomy_list, taxonomy_column=taxonomy_column)
    batches = _batches(genome_ids)
    context = multiprocessing.get_context('spawn')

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

    logger.info(f"Step 2: finding module instances (max_gap {max_gap}, "
                f"at least {min_instance_members} distinct members)")
    instance_frames = []
    n_genes = 0
    with ProcessPoolExecutor(max_workers=threads, mp_context=context,
                             initializer=_init_worker,
                             initargs=(labels, merged, max_gap, min_instance_members)) as executor, \
            open(genes_path, 'w') as genes_file:
        genes_file.write('\t'.join(GENE_COLUMNS) + '\n')
        with tqdm(total=len(genome_ids), desc='Finding module instances', unit='genome') as bar:
            # map keeps batch order, so output order follows the genome order
            for batch, (instances, gene_rows) in zip(
                    batches, executor.map(_find_batch_instances, [db_path] * len(batches), batches)):
                instance_frames.append(pd.DataFrame(instances, columns=INSTANCE_COLUMNS))
                genes_file.writelines('\t'.join('' if v is None else str(v) for v in row) + '\n'
                                      for row in gene_rows)
                n_genes += len(gene_rows)
                bar.update(len(batch))
    instances = pd.concat(instance_frames, ignore_index=True)
    instances.to_csv(instances_path, sep='\t', index=False)

    table = _instance_statistics(table, instances)
    table.to_csv(modules_path, sep='\t', index=False, float_format='%.4f')

    per_genome = instances.groupby(['module', 'genome']).size()
    logger.info(f"Found {len(instances)} instances of {instances['module'].nunique()} modules in "
                f"{instances['genome'].nunique()} genomes; {int((per_genome > 1).sum())} module/genome "
                f"combinations have more than one instance")
    logger.info(f"Wrote {modules_path}")
    logger.info(f"Wrote {instances_path}")
    logger.info(f"Wrote {n_genes} instance genes to {genes_path}")
    return modules_path, instances_path, genes_path
