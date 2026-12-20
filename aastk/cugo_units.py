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

Step 3 - units: each merged module is partitioned into units, using gene order and length.
Member annotations are split into length classes where their length distribution has more than
one peak (tokens). Tokens that occur in the same instances in a consistent order and relative
orientation (fraction of the more frequent token's instances >= --unit_min_weight) are grouped.
For each group, every instance window (the group's genes plus up to --max_gap flanking genes) is
aligned to a reference window - the most common arrangement - scoring shared annotation, length
similarity and relative strand, with a penalty per inserted gene, so the length profile must be
conserved but genes may be inserted. Unannotated genes take part, matched on length and strand.
Reference positions present in at least --min_occupancy of the windows that do not reach a contig
end form the unit; the unit is cut where neighbouring positions are rarely found together.

Unit instances are the windows that match at least two unit positions. Within a genome they are
grouped into loci: pieces that share no positions and are split by the assembly (both at contig
ends) or by an insertion of at most LOCUS_MAX_SPLIT genes form one locus; other instances are
separate loci (copies).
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
                'cugo_number', 'COG_ID', 'KEGG_ID', 'Pfam_ID', 'member_key', 'other_modules']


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
                          gene[5], gene[6], gene[7], _member_key(gene, module) if i in member_set else '',
                          ','.join(str(m) for m in gene[8] if m != module)])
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


def _dataset_name(db_path: str, genome_id_list: str = None, taxonomy_list: str = None) -> str:
    name_parts = [Path(db_path).name.split('.')[0]]
    for filter_path in (genome_id_list, taxonomy_list):
        if filter_path:
            name_parts.append(Path(filter_path).stem)
    name_parts.append('cugo_units')
    return '_'.join(name_parts)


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
                     min_instance_members: int = 2,
                     threads: int = 1,
                     force: bool = False) -> tuple:
    """Steps 1-2: merge network modules across annotation sources and locate their instances.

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

    dataset = _dataset_name(db_path, genome_id_list, taxonomy_list)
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


# ======================================
# Step 3: partition modules into units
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

UNIT_COLUMNS = ['unit', 'module', 'n_positions', 'consensus', 'length_profile', 'strand_pattern', 'cugo_segments',
                'unannotated_positions', 'instances', 'loci', 'genomes', 'multi_locus_genomes', 'max_loci',
                'complete_fraction', 'median_completeness', 'median_inserts', 'median_length_deviation',
                'single_cugo_fraction', 'tokens']
POSITION_COLUMNS = ['unit', 'position', 'label', 'occupancy', 'strand', 'median_length', 'length_q1',
                    'length_q3', 'unannotated_fraction', 'COG_ID', 'COG_fraction', 'KEGG_ID', 'KEGG_fraction',
                    'Pfam_ID', 'Pfam_fraction']
UNIT_INSTANCE_COLUMNS = ['unit_instance', 'unit', 'module_instance', 'genome', 'contig', 'locus', 'genome_loci',
                         'orientation', 'start_gene', 'end_gene', 'n_genes', 'matched_positions', 'completeness',
                         'n_inserts', 'length_deviation', 'score', 'contig_edge', 'n_cugo_units', 'strand_pattern',
                         'length_profile']
UNIT_GENE_COLUMNS = ['unit_instance', 'unit', 'seqID', 'gene', 'unit_position', 'relative_strand', 'aa_length',
                     'cugo_number', 'COG_ID', 'KEGG_ID', 'Pfam_ID']


def length_classes(lengths: np.ndarray) -> np.ndarray:
    """Cut points (in aa) that split a length distribution at clear density valleys; empty if unimodal."""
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
    """Token per member gene: its module annotations, split into length classes where needed."""
    tokens = members['member_key'].copy()
    for key, group in members.groupby('member_key'):
        cuts = length_classes(group['aa_length'].to_numpy())
        if len(cuts):
            classes = np.searchsorted(cuts, group['aa_length'].to_numpy())
            medians = group.groupby(classes)['aa_length'].median()
            tokens[group.index] = [f'{key}[{int(medians[c])}aa]' for c in classes]
    return tokens


def _unit_partition(members: pd.DataFrame, unit_min_weight: float) -> dict:
    """Group tokens into units: connected components of tokens that co-occur in module instances
    in a consistent order and relative orientation. Returns {token: unit index}."""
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
                arrangement = (positions[a] < positions[b], strands[a] == strands[b])
                arrangements[(tokens[a], tokens[b])][arrangement] += 1

    names = sorted(frequent)
    index = {name: k for k, name in enumerate(names)}
    links = [(a, b) for (a, b), counter in arrangements.items()
             if max(counter.values()) / max(n_instances[a], n_instances[b]) >= unit_min_weight]
    if not names:
        return {}
    adjacency = coo_matrix((np.ones(len(links)), ([index[a] for a, _ in links], [index[b] for _, b in links])),
                           shape=(len(names), len(names)))
    _, component = connected_components(adjacency, directed=False)
    sizes = Counter(component)
    return {name: c for name, c in zip(names, component) if sizes[c] >= 2}


def _score_matrix(a: dict, b: dict) -> np.ndarray:
    """Gene x gene match scores from annotations, length and relative strand."""
    shared = np.zeros((len(a['length']), len(b['length'])), dtype=bool)
    conflict = np.zeros_like(shared)
    for source in SOURCES:
        x = a[source][:, None]
        y = b[source][None, :]
        both = (x != 'NA') & (y != 'NA')
        shared |= both & (x == y)
        conflict |= both & (x != y)
    score = np.where(shared, SCORE_SHARED_ANNOTATION, np.where(conflict, SCORE_CONFLICTING_ANNOTATION, 0.0))
    ratio = np.abs(a['log_length'][:, None] - b['log_length'][None, :])
    score += np.clip(SCORE_LENGTH_MAX - SCORE_LENGTH_SLOPE * ratio, SCORE_LENGTH_MIN, SCORE_LENGTH_MAX)
    score += np.where(a['strand'][:, None] == b['strand'][None, :], 0.0, SCORE_STRAND_MISMATCH)
    return score


def _local_alignment(score: np.ndarray) -> tuple:
    """Smith-Waterman alignment with a linear gap penalty. Returns (score, [(i, j), ...])."""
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


def _window_arrays(window: pd.DataFrame) -> dict:
    arrays = {source: window[f'{source}_ID'].to_numpy(dtype=object) for source in SOURCES}
    arrays['length'] = window['aa_length'].to_numpy(dtype=float)
    arrays['log_length'] = np.log2(arrays['length'])
    arrays['strand'] = window['relative_strand'].to_numpy(dtype=object)
    return arrays


def _unit_windows(genes: pd.DataFrame, unit_tokens: set, max_gap: int) -> list:
    """Cut each module instance holding >= MIN_UNIT_MEMBERS distinct unit tokens down to the unit's genes
    plus up to max_gap flanking genes, oriented on the majority strand of the unit's genes.

    Returns [(module instance, window DataFrame, truncated, flipped)]: truncated when the window
    reaches a contig end, flipped when it is reversed relative to the module instance."""
    windows = []
    for instance, group in genes.groupby('instance', sort=False):
        is_unit = group['token'].isin(unit_tokens).to_numpy()
        if len(set(group['token'][is_unit])) < MIN_UNIT_MEMBERS:
            continue
        hits = np.flatnonzero(is_unit)
        lo, hi = hits[0] - max_gap, hits[-1] + max_gap
        # the module instance itself was cut short only at a contig end (fewer than max_gap flanking genes)
        roles = group['role'].to_numpy()
        lead = int(np.argmax(roles != 'flank')) if (roles != 'flank').any() else 0
        trail = int(np.argmax(roles[::-1] != 'flank')) if (roles != 'flank').any() else 0
        truncated_start = lo < 0 and lead < max_gap
        truncated_end = hi >= len(group) and trail < max_gap
        window = group.iloc[max(0, lo):hi + 1].copy()
        unit_strands = window['relative_strand'][window['token'].isin(unit_tokens)]
        flipped = bool((unit_strands == '<').sum() > (unit_strands == '>').sum())
        if flipped:
            window = window.iloc[::-1].copy()
            window['relative_strand'] = window['relative_strand'].map({'>': '<', '<': '>'})
        windows.append((instance, window, truncated_start or truncated_end, flipped))
    return windows


def _dominant(values: pd.Series) -> tuple:
    annotated = values[values != 'NA']
    if annotated.empty:
        return 'NA', 0.0
    counts = annotated.value_counts()
    return counts.index[0], counts.iloc[0] / len(values)


def _align_unit(genes: pd.DataFrame, tokens: set, max_gap: int, min_occupancy: float):
    """Align all windows of a token group to a reference window.

    Returns (reference, reference self scores, core positions, occupancy, aligned windows) or None.
    aligned: [(module instance, window, contig_edge, flipped, {window row: reference position}, pair scores)]."""
    windows = _unit_windows(genes, tokens, max_gap)
    if not windows:
        return None
    complete = [w for w in windows if not w[2]] or windows

    # reference: the most common order of the unit's tokens among complete windows, median window length
    def signature(window):
        return tuple(t for t in window['token'] if t in tokens)
    common = Counter(signature(w[1]) for w in complete).most_common(1)[0][0]
    candidates = sorted((w for w in complete if signature(w[1]) == common), key=lambda w: (len(w[1]), w[0]))
    reference = candidates[len(candidates) // 2][1]
    ref_arrays = _window_arrays(reference)
    self_scores = np.diag(_score_matrix(ref_arrays, ref_arrays))

    aligned = []
    occupancy = np.zeros(len(reference))
    for instance, window, edge, flipped in windows:
        score = _score_matrix(_window_arrays(window), ref_arrays)
        _, pairs = _local_alignment(score)
        aligned.append((instance, window, edge, flipped, dict(pairs), {i: score[i, j] for i, j in pairs}))
        if not edge or complete is windows:
            for _, j in pairs:
                occupancy[j] += 1
    occupancy /= len(complete)
    core = np.flatnonzero(occupancy >= min_occupancy)
    return reference, self_scores, core, occupancy, aligned, complete is windows


def _segments(core: np.ndarray, aligned: list, all_edge: bool, unit_min_weight: float) -> list:
    """Split the core positions where neighbouring positions are rarely found together.

    The link between consecutive core positions is the number of complete windows holding both,
    divided by the number holding the more frequent one (as weight_low in the network)."""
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


def _assign_loci(frame: pd.DataFrame) -> list:
    """Number the loci of a unit within each genome; frame is sorted by genome, contig, start_gene.

    Instances are pieces of one locus when they share no unit positions and either lie on the same
    contig at most LOCUS_MAX_SPLIT genes apart (split by an insertion) or both end at a contig end
    on different contigs (split by the assembly). Otherwise they are separate loci (copies)."""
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
    """Unit positions grouped into CUGO units (runs of one strand), e.g. '1-12,13,14-22'."""
    runs, start = [], 1
    for k in range(2, len(strands) + 2):
        if k > len(strands) or strands[k - 1] != strands[k - 2]:
            runs.append(f'{start}-{k - 1}' if k - 1 > start else str(start))
            start = k
    return ','.join(runs)


def _describe_positions(unit_id: str, segment: np.ndarray, occupancy: np.ndarray, matched: dict) -> list:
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


def _partition_module(module: int, genes: pd.DataFrame, instances: pd.DataFrame, max_gap: int,
                      unit_min_weight: float, min_occupancy: float) -> tuple:
    """Partition one merged module into units and place their instances (worker).

    1. tokens: member annotations, split into length classes;
    2. token groups: connected components of tokens co-occurring in a consistent order and orientation;
    3. per group, windows (group genes + flanks) are aligned to a reference window on annotation,
       length and strand, with a penalty per inserted gene; reference positions present in at least
       min_occupancy of the complete windows form the core, unannotated positions included;
    4. the core is cut where neighbouring positions are rarely found together; each segment of
       two or more positions is a unit, and each window matching two or more of its positions a
       unit instance.

    Returns (unit rows, position rows, unit instance rows, unit gene rows)."""
    genes = genes.sort_values(['instance', 'position']).reset_index(drop=True)
    members = genes[genes['role'] == 'member']
    genes['token'] = ''
    genes.loc[members.index, 'token'] = _tokens(members)
    group_of = _unit_partition(genes.loc[members.index], unit_min_weight)
    groups = defaultdict(set)
    for token, group in group_of.items():
        groups[group].add(token)
    instance_info = instances.set_index('instance')

    candidates = []
    for tokens in groups.values():
        result = _align_unit(genes, tokens, max_gap, min_occupancy)
        if result is None:
            continue
        reference, self_scores, core, occupancy, aligned, all_edge = result
        if len(core) < 2:
            continue
        for segment in _segments(core, aligned, all_edge, unit_min_weight):
            placed = []
            segment_index = {j: k for k, j in enumerate(segment, start=1)}
            for instance, window, edge, flipped, pairs, pair_scores in aligned:
                hits = [(i, segment_index[j]) for i, j in sorted(pairs.items()) if j in segment_index]
                if len(hits) >= 2:
                    placed.append((instance, window, edge, flipped, hits, pair_scores))
            if placed:
                candidates.append((reference, self_scores, segment, occupancy, placed))

    # number units by decreasing number of instances
    candidates.sort(key=lambda c: (-len(c[4]), str(c[0]['gene'].iloc[c[2][0]])))
    unit_rows, position_rows, instance_rows, gene_rows = [], [], [], []
    for rank, (reference, self_scores, segment, occupancy, placed) in enumerate(candidates, start=1):
        unit_id = f'{module}.{rank}'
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
        frame['unit_instance'] = (frame['genome'] + '_U' + unit_id + '_'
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


def _read_instance_genes(genes_path: str) -> pd.DataFrame:
    return pd.read_csv(genes_path, sep='\t', keep_default_na=False,
                       dtype={'instance': str, 'seqID': str, 'COG_ID': str, 'KEGG_ID': str, 'Pfam_ID': str,
                              'member_key': str, 'other_modules': str, 'role': str, 'relative_strand': str})


def partition_units(instances_path: str,
                    genes_path: str,
                    output_dir: str = None,
                    dataset: str = None,
                    max_gap: int = 5,
                    unit_min_weight: float = 0.5,
                    min_occupancy: float = 0.5,
                    threads: int = 1,
                    force: bool = False) -> tuple:
    """Step 3: partition every merged module into units and place the unit instances.

    Reads the module instance and instance gene tables of module_instances(); max_gap must be the
    value used there. Writes <dataset>_units.tsv (unit types), <dataset>_unit_positions.tsv
    (consensus positions), <dataset>_unit_instances.tsv and <dataset>_unit_genes.tsv.
    """
    if not 0.0 < unit_min_weight <= 1.0:
        raise ValueError('--unit_min_weight must be larger than 0 and at most 1')
    if not 0.0 < min_occupancy <= 1.0:
        raise ValueError('--min_occupancy must be larger than 0 and at most 1')
    for path in (instances_path, genes_path):
        if not Path(path).is_file():
            raise FileNotFoundError(f"Not found: {path}")
    if dataset is None:
        dataset = Path(instances_path).name.replace('_module_instances.tsv', '')
    paths = {name: ensure_path(output_dir, f'{dataset}_{name}.tsv', force=force)
             for name in ('units', 'unit_positions', 'unit_instances', 'unit_genes')}

    logger.info("Step 3: partitioning modules into units")
    instances = pd.read_csv(instances_path, sep='\t', usecols=['instance', 'module', 'genome', 'contig',
                                                                'orientation'])
    genes = _read_instance_genes(genes_path)
    modules = genes.groupby('module').size().sort_values(ascending=False).index.tolist()
    gene_groups = dict(tuple(genes.groupby('module')))
    instance_groups = dict(tuple(instances.groupby('module')))
    del genes

    units, positions, unit_instances = [], [], []
    n_genes = 0
    with ProcessPoolExecutor(max_workers=threads, mp_context=multiprocessing.get_context('spawn')) as executor, \
            open(paths['unit_genes'], 'w') as genes_file:
        genes_file.write('\t'.join(UNIT_GENE_COLUMNS) + '\n')
        futures = [executor.submit(_partition_module, module, gene_groups.pop(module), instance_groups[module],
                                   max_gap, unit_min_weight, min_occupancy) for module in modules]
        for future in tqdm(futures, desc='Partitioning modules', unit='module'):
            unit_rows, position_rows, instance_rows, gene_rows = future.result()
            units += unit_rows
            positions += position_rows
            unit_instances += instance_rows
            genes_file.writelines('\t'.join(str(v) for v in row) + '\n' for row in gene_rows)
            n_genes += len(gene_rows)

    def unit_key(unit):
        module, rank = unit.split('.')
        return int(module), int(rank)

    units = pd.DataFrame(units, columns=UNIT_COLUMNS)
    units = units.iloc[sorted(range(len(units)), key=lambda i: unit_key(units['unit'].iloc[i]))]
    units.to_csv(paths['units'], sep='\t', index=False, float_format='%.4f')
    positions = pd.DataFrame(positions, columns=POSITION_COLUMNS)
    positions = positions.iloc[sorted(range(len(positions)),
                                      key=lambda i: (unit_key(positions['unit'].iloc[i]), positions['position'].iloc[i]))]
    positions.to_csv(paths['unit_positions'], sep='\t', index=False, float_format='%.4f')
    unit_instances = pd.DataFrame(unit_instances, columns=UNIT_INSTANCE_COLUMNS)
    unit_instances.to_csv(paths['unit_instances'], sep='\t', index=False, float_format='%.4f')

    logger.info(f"Partitioned {len(modules)} modules into {len(units)} units "
                f"({units['n_positions'].median() if len(units) else 0:g} positions median, "
                f"{int(units['unannotated_positions'].gt(0).sum())} with unannotated positions); "
                f"{len(unit_instances)} unit instances in {unit_instances['genome'].nunique()} genomes")
    for name, path in paths.items():
        logger.info(f"Wrote {path}")
    return tuple(paths.values())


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
               unit_min_weight: float = 0.5,
               min_occupancy: float = 0.5,
               threads: int = 1,
               force: bool = False) -> tuple:
    """Run steps 1-3: merge modules, locate module instances, partition modules into units."""
    if not 0.0 < unit_min_weight <= 1.0:
        raise ValueError('--unit_min_weight must be larger than 0 and at most 1')
    if not 0.0 < min_occupancy <= 1.0:
        raise ValueError('--min_occupancy must be larger than 0 and at most 1')
    # fail on existing step 3 output before the steps 1-2 run
    dataset = _dataset_name(db_path, genome_id_list, taxonomy_list)
    for name in ('units', 'unit_positions', 'unit_instances', 'unit_genes'):
        ensure_path(output_dir, f'{dataset}_{name}.tsv', force=force)
    _, instances_path, genes_path = module_instances(
        db_path=db_path, cog_nodes=cog_nodes, kegg_nodes=kegg_nodes, pfam_nodes=pfam_nodes,
        output_dir=output_dir, genome_id_list=genome_id_list, taxonomy_list=taxonomy_list,
        taxonomy_column=taxonomy_column, merge_min_overlap=merge_min_overlap, max_gap=max_gap,
        min_instance_members=min_instance_members, threads=threads, force=force)
    return partition_units(instances_path=instances_path, genes_path=genes_path, output_dir=output_dir,
                           max_gap=max_gap, unit_min_weight=unit_min_weight, min_occupancy=min_occupancy,
                           threads=threads, force=force)
