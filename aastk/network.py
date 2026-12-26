#!/usr/bin/env python3
"""Annotation co-occurrence networks built from CUGO units and genomes.

Nodes are annotation IDs (COG, KEGG or Pfam). Two edge types link them:

- cugo:   the annotations occur in the same CUGO unit, or within --cugo_range CUGO units of
          each other on the same contig. CUGO numbers restart at 0 in every genome, so a
          CUGO unit is identified by (genome, contig, cugo_number).
- genome: the annotations occur in the same genome.

A protein with several annotations of one source (stored as 'A!!!B') counts for each of them.
Annotations found together only within a single protein are not linked by a cugo edge.

Each edge carries, for both of its annotations, the number of that annotation's occurrences
(CUGO units for cugo edges, genomes for genome edges) that have the other annotation as
partner, and that number as a fraction of all its occurrences. weight_high and weight_low
are the larger and smaller of the two fractions.
"""
import logging
import multiprocessing
import re
import sqlite3
from collections import Counter, defaultdict, deque
from concurrent.futures import ProcessPoolExecutor
from itertools import islice
from pathlib import Path
from xml.sax.saxutils import escape, quoteattr

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from mpl_toolkits.axes_grid1 import make_axes_locatable
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import squareform
from tqdm import tqdm

from aastk.util import ensure_path
from aastk.db.schema import ANNOTATION_COLUMNS, TAXONOMY_COLUMNS

logger = logging.getLogger(__name__)

# ======================================
# Settings and table columns
# ======================================
SQL_BATCH_SIZE = 900
GENOMES_PER_TASK = 50
TASKS_PER_THREAD = 2           # tasks submitted but not yet consumed, per thread (bounds memory)
ANNOTATION_SEPARATOR = '!!!'   # joins the annotations of a protein that has several from one source
GENOME_MATRIX_CHUNK = 1000
# genome co-occurrence counts are accumulated in float32, which is exact up to 2**24
MAX_GENOMES = 2 ** 24
# default thresholds for cugo edges that form modules (raised to the edge filters if those are stricter)
PARTITION_MIN_EDGE_COUNT = 5
PARTITION_MIN_WEIGHT_HIGH = 0.5
PARTITION_MIN_WEIGHT_LOW = 0.3    # keeps annotations with many partners from chaining most modules together

EDGE_TYPES = ['cugo', 'genome']
EDGE_COLUMNS = ['source', 'target', 'edge_type', 'source_count', 'target_count',
                'source_fraction', 'target_fraction', 'weight_high', 'weight_low', 'genome_count']
NODE_COLUMNS = ['annotation', 'protein_count', 'cugo_count', 'genome_count', 'degree_cugo', 'degree_genome']
MODULE_COLUMNS = ['module', 'size', 'cugo_edges', 'mean_weight_low', 'members']
DEFINITION_TABLES = {
    'COG': ('cog_data', 'COG_ID', 'COG_definition'),
    'KEGG': ('kegg_data', 'KEGG_ID', 'KEGG_definition'),
}
TAXONOMY_RANKS = [col for col in TAXONOMY_COLUMNS if col != 'genome_ID']


# ======================================
# General helper functions
# ======================================
def _connect_readonly(db_path: str) -> sqlite3.Connection:
    """Open the database without any chance of changing it.

    Connects through an SQLite URI with mode=ro, so writing is refused and a wrong path raises an error
    instead of creating an empty database.
    """
    return sqlite3.connect(f'{Path(db_path).resolve().as_uri()}?mode=ro', uri=True)


def _read_list(path: str) -> list:
    """Read a list of values (genome IDs or taxa) from a text file.

    Takes one value per line, trims whitespace and skips empty lines.
    """
    with open(path, 'r') as f:
        return [line.strip() for line in f if line.strip()]


def split_annotation(annotation: str) -> tuple:
    """Return the distinct annotations of a protein: 'A!!!B' -> ('A', 'B').

    Splits the database value at ANNOTATION_SEPARATOR and drops repeats, keeping the original order.
    """
    return tuple(dict.fromkeys(annotation.split(ANNOTATION_SEPARATOR)))


def _ordered_results(executor, function, tasks, threads: int):
    """Run a function on many tasks in parallel and yield the results in task order, with bounded memory.

    At most TASKS_PER_THREAD tasks per thread are submitted but not yet yielded; a new task is submitted
    each time a result is taken. Unlike executor.map, which submits every task at once, finished results
    cannot pile up while the caller is still processing earlier ones, so memory does not grow with the
    number of tasks.
    """
    window = max(1, threads) * TASKS_PER_THREAD
    tasks = iter(tasks)
    pending = deque(executor.submit(function, *task) for task in islice(tasks, window))
    while pending:
        result = pending.popleft().result()
        for task in islice(tasks, 1):
            pending.append(executor.submit(function, *task))
        yield result


# ======================================
# Check options and select genomes
# ======================================
def _resolve_edge_types(edge_types: str) -> list:
    """Translate the --edge_types option into the list of edge types to process.

    'both' becomes all EDGE_TYPES and a single type a list of one; any other value raises a ValueError.
    """
    if edge_types == 'both':
        return list(EDGE_TYPES)
    if edge_types in EDGE_TYPES:
        return [edge_types]
    raise ValueError(f"Invalid edge_types '{edge_types}'. Must be one of: cugo, genome, both")


def _validate_filters(min_edge_count: int, min_weight_high: float, min_weight_low: float):
    """Stop with a clear error when an edge filter has an impossible value.

    Checks that the minimum count is at least 1 and that both minimum weights, which are fractions, lie
    between 0 and 1.
    """
    if min_edge_count < 1:
        raise ValueError('--min_edge_count must be at least 1')
    for name, value in (('--min_weight_high', min_weight_high), ('--min_weight_low', min_weight_low)):
        if not 0.0 <= value <= 1.0:
            raise ValueError(f'{name} must be between 0 and 1')


def _partition_filters(partition: bool, types: list, min_edge_count: int, min_weight_low: float,
                       min_weight_high: float, partition_min_edge_count: int, partition_min_weight_low: float,
                       partition_min_weight_high: float) -> tuple:
    """Check the --partition options and return the thresholds for edges that form modules.

    Modules are based on weight_high, so an annotation joins a module when most of its own occurrences are
    next to a member, also if that member is often found elsewhere. This keeps modules broad; cugo_units
    splits them into units. The lower minimum weight_low is a safeguard: without it, annotations with many
    partners chain most of the network into one module. Thresholds that are not given get the defaults
    PARTITION_MIN_EDGE_COUNT, PARTITION_MIN_WEIGHT_HIGH and PARTITION_MIN_WEIGHT_LOW, raised to the edge
    filters where those are stricter, so by default modules rest on written edges only.
    Raises a ValueError for thresholds without --partition and for --partition without cugo edges.

    Returns (minimum count, minimum weight_low, minimum weight_high), or three times None without partition.
    """
    if not partition:
        if any(value is not None for value in (partition_min_edge_count, partition_min_weight_low,
                                               partition_min_weight_high)):
            raise ValueError('--partition_min_edge_count, --partition_min_weight_low and '
                             '--partition_min_weight_high need --partition')
        return None, None, None
    if 'cugo' not in types:
        raise ValueError('--partition uses cugo edges; it needs --edge_types cugo or both')
    if partition_min_edge_count is None:
        partition_min_edge_count = max(PARTITION_MIN_EDGE_COUNT, min_edge_count)
    if partition_min_weight_low is None:
        partition_min_weight_low = max(PARTITION_MIN_WEIGHT_LOW, min_weight_low)
    if partition_min_weight_high is None:
        partition_min_weight_high = max(PARTITION_MIN_WEIGHT_HIGH, min_weight_high)
    if partition_min_edge_count < 1:
        raise ValueError('--partition_min_edge_count must be at least 1')
    for name, value in (('--partition_min_weight_low', partition_min_weight_low),
                        ('--partition_min_weight_high', partition_min_weight_high)):
        if not 0.0 <= value <= 1.0:
            raise ValueError(f'{name} must be between 0 and 1')
    return partition_min_edge_count, partition_min_weight_low, partition_min_weight_high


def _protein_genomes(conn) -> list:
    """Return the IDs of all genomes that have proteins in the database, in seqID order.

    seqIDs are <genome ID>___<gene number>. Jumps from the first protein of one genome to that of the next
    through the primary key, so there is one index lookup per genome instead of a scan of all proteins.
    """
    genomes, start = [], ''
    while row := conn.execute("SELECT seqID FROM protein_data WHERE seqID >= ? ORDER BY seqID LIMIT 1",
                              (start,)).fetchone():
        genome_id, separator, _ = row[0].rpartition('___')
        if separator:
            genomes.append(genome_id)
            start = f'{genome_id}__`'   # '`' follows '_', so this sorts after all proteins of the genome
        else:
            start = row[0] + '\0'   # not a <genome ID>___<gene number> seqID: go to the next one
    return genomes


def _has_proteins(conn, genome_id: str) -> bool:
    """Return whether the genome has any proteins in the database."""
    return conn.execute("SELECT 1 FROM protein_data WHERE seqID >= ? AND seqID < ? LIMIT 1",
                        (f'{genome_id}___', f'{genome_id}__`')).fetchone() is not None


def select_genomes(db_path: str,
                   genome_id_list: str = None,
                   taxonomy_list: str = None,
                   taxonomy_column: str = None) -> list:
    """Return the genome IDs to include, optionally restricted by genome ID and/or taxon lists.

    Starts from all genomes in genome_data. That table is only filled from metadata (taxonomy, culture
    collection, environment), so without a taxonomy list the genomes that only have proteins are added.
    With a taxonomy list, keeps the genomes whose taxon at rank taxonomy_column is in the list (queried in
    batches of SQL_BATCH_SIZE values); with a genome ID list, keeps the genomes in that list. Requested
    genomes that are not available are skipped with a warning, and an empty selection raises a RuntimeError.
    """
    if bool(taxonomy_list) != bool(taxonomy_column):
        raise ValueError("--taxonomy_list and --taxonomy_column must be provided together")
    if taxonomy_column and taxonomy_column not in TAXONOMY_RANKS:
        raise ValueError(f"Invalid taxonomy_column '{taxonomy_column}'. "
                         f"Must be one of: {', '.join(TAXONOMY_RANKS)}")

    requested = set(_read_list(genome_id_list)) if genome_id_list else None
    conn = _connect_readonly(db_path)
    try:
        genomes = [row[0] for row in conn.execute("SELECT genome_ID FROM genome_data ORDER BY genome_ID")]

        if taxonomy_list:
            taxa = _read_list(taxonomy_list)
            matched = set()
            for i in range(0, len(taxa), SQL_BATCH_SIZE):
                batch = taxa[i:i + SQL_BATCH_SIZE]
                placeholders = ','.join('?' * len(batch))
                matched.update(row[0] for row in conn.execute(
                    f"SELECT genome_ID FROM genome_data WHERE {taxonomy_column} IN ({placeholders})", batch))
            genomes = [g for g in genomes if g in matched]
            logger.info(f"{len(genomes)} genomes match {len(taxa)} {taxonomy_column} value(s)")
        else:
            known = set(genomes)
            if requested is None:
                added = [g for g in _protein_genomes(conn) if g not in known]
            else:
                added = [g for g in requested - known if _has_proteins(conn, g)]
            if added:
                logger.info(f"{len(added)} genomes have proteins but no metadata in genome_data; including them")
                genomes = sorted(genomes + added)
    finally:
        conn.close()

    if requested is not None:
        missing = requested - set(genomes)
        if missing:
            logger.warning(f"{len(missing)} genome ID(s) from {genome_id_list} are not in the database "
                           f"(or excluded by the taxonomy filter) and are skipped")
        genomes = [g for g in genomes if g in requested]

    if not genomes:
        raise RuntimeError("No genomes selected; check the genome ID and taxonomy filters")
    return genomes


# ======================================
# Count annotation co-occurrence
# ======================================
def _single_protein_pairs(proteins: list) -> set:
    """Find the annotation pairs of a CUGO unit that occur together in one protein only.

    Such pairs say something about one protein, not about neighbouring genes, so they do not become cugo
    edges. A pair is reported when both annotations are on the same protein and on no other protein of
    the unit. CUGO units in which every protein has a single annotation are skipped right away.

    proteins: the annotations of each protein in the unit. Returns a set with both directions of each pair.
    """
    if all(len(annotations) == 1 for annotations in proteins):
        return set()
    n_proteins = Counter(a for annotations in proteins for a in annotations)
    return {(a, b) for annotations in proteins for a in annotations for b in annotations
            if a != b and n_proteins[a] == 1 and n_proteins[b] == 1}


def _count_genome_batch(db_path: str,
                        genome_ids: list,
                        annotation_column: str,
                        cugo_range: int,
                        cugo_edges: bool,
                        genome_edges: bool) -> dict:
    """Count annotations and their co-occurrences in a batch of genomes (process worker).

    For each genome, the annotated proteins are read with a range scan on the primary key and grouped by
    CUGO unit (contig, cugo_number). Every annotation is counted per protein, per CUGO unit and per genome.
    For cugo edges, each annotation of a unit is then paired with all other annotations in that unit and in
    the units up to cugo_range before and after it on the same contig, except pairs found together only
    within a single protein (see _single_protein_pairs). For genome edges, the set of annotations in each genome is
    returned and counted by the main process.

    Returns a dict of Counters and totals that can be added up over batches.
    """
    counts = {
        'node_protein': Counter(),
        'node_cugo': Counter(),
        'node_genome': Counter(),
        # (a, b) -> number of CUGO units holding a that have b within cugo_range
        'cugo_directed': Counter(),
        # sorted (a, b) -> number of genomes in which a and b are CUGO-linked
        'cugo_pair_genomes': Counter(),
        'genome_sets': [],
        'n_cugo': 0,
        'empty_genomes': 0,
    }
    # seqIDs are '<genome_ID>___<gene_callers_id>'; '`' is the character after '_', so
    # [G___, G__`) covers exactly the seqIDs of genome G as a primary-key range scan
    query = f"""
        SELECT parent_ID, cugo_number, {annotation_column}
        FROM protein_data
        WHERE seqID >= ? AND seqID < ?
          AND cugo_number IS NOT NULL
          AND {annotation_column} IS NOT NULL
          AND {annotation_column} != 'NA'
    """

    conn = _connect_readonly(db_path)
    try:
        for genome_id in genome_ids:
            # ===============================
            # Read proteins and group them by CUGO unit
            # ===============================
            unit_proteins = defaultdict(list)
            for parent_id, cugo_number, annotation in conn.execute(
                    query, (f'{genome_id}___', f'{genome_id}__`')):
                annotations = split_annotation(annotation)
                counts['node_protein'].update(annotations)
                unit_proteins[(parent_id, cugo_number)].append(annotations)

            if not unit_proteins:
                counts['empty_genomes'] += 1
                continue
            units = {unit: set().union(*proteins) for unit, proteins in unit_proteins.items()}

            # ===============================
            # Count annotations per CUGO unit and per genome
            # ===============================
            genome_annotations = set()
            for annotations in units.values():
                counts['node_cugo'].update(annotations)
                genome_annotations.update(annotations)
            counts['node_genome'].update(genome_annotations)
            counts['n_cugo'] += len(units)

            if genome_edges:
                counts['genome_sets'].append(tuple(genome_annotations))

            # ===============================
            # Count pairs within cugo_range CUGO units
            # ===============================
            if cugo_edges:
                genome_pairs = set()
                for (parent_id, cugo_number), annotations in units.items():
                    # cugo_range units on either side on the same contig
                    nearby = set()
                    for offset in range(1, cugo_range + 1):
                        nearby.update(units.get((parent_id, cugo_number - offset), ()))
                        nearby.update(units.get((parent_id, cugo_number + offset), ()))
                    neighbourhood = annotations | nearby
                    same_protein = _single_protein_pairs(unit_proteins[(parent_id, cugo_number)])
                    # an annotation is never its own partner, so there are no self-loops
                    for a in annotations:
                        for b in neighbourhood:
                            if a != b and (b in nearby or (a, b) not in same_protein):
                                counts['cugo_directed'][(a, b)] += 1
                                genome_pairs.add((a, b) if a < b else (b, a))
                counts['cugo_pair_genomes'].update(genome_pairs)
    finally:
        conn.close()

    return counts


class _GenomeMatrix:
    """Counts in how many genomes each pair of annotations occurs together.

    Accumulates the annotation x annotation matrix as A += X^T X over chunks of genomes, where X is the
    genome x annotation presence matrix. One matrix product per chunk is much faster than counting pairs
    one by one, and only the matrix and one chunk of genomes are in memory.
    """

    def __init__(self):
        """Start with an empty matrix, no known annotations and an empty buffer of genomes."""
        self.index = {}
        self.names = []
        self.matrix = np.zeros((0, 0), dtype=np.float32)
        self.buffer = []

    def add(self, genome_sets: list):
        """Add the annotation sets of a batch of genomes.

        The sets are buffered and only counted once GENOME_MATRIX_CHUNK genomes have been collected.
        """
        self.buffer.extend(genome_sets)
        if len(self.buffer) >= GENOME_MATRIX_CHUNK:
            self.flush()

    def flush(self):
        """Count the buffered genomes and empty the buffer.

        New annotations get the next free row and column; when the matrix is full it is copied to one of at
        least twice the size, so it rarely has to grow. The presence matrix of the buffered genomes is then
        multiplied with itself and added to the counts.
        """
        if not self.buffer:
            return
        for annotations in self.buffer:
            for annotation in annotations:
                if annotation not in self.index:
                    self.index[annotation] = len(self.names)
                    self.names.append(annotation)

        n = len(self.names)
        if n > self.matrix.shape[0]:
            capacity = max(n, 2 * self.matrix.shape[0])
            grown = np.zeros((capacity, capacity), dtype=np.float32)
            old = self.matrix.shape[0]
            grown[:old, :old] = self.matrix
            self.matrix = grown

        presence = np.zeros((len(self.buffer), n), dtype=np.float32)
        for row, annotations in enumerate(self.buffer):
            presence[row, [self.index[a] for a in annotations]] = 1.0
        self.matrix[:n, :n] += presence.T @ presence
        self.buffer = []

    def result(self) -> tuple:
        """Return (annotation names, matrix) after counting the genomes still in the buffer.

        The matrix is cut down from its reserved size to the annotations in use.
        """
        self.flush()
        n = len(self.names)
        return self.names, self.matrix[:n, :n]


def cooccurrence(db_path: str,
                 genome_ids: list,
                 annotation_source: str = 'COG',
                 cugo_range: int = 0,
                 edge_types: str = 'both',
                 threads: int = 1) -> dict:
    """Count annotation occurrences and co-occurrences across the given genomes.

    Splits the genomes into batches of GENOMES_PER_TASK, counts the batches in parallel processes
    (_count_genome_batch) and adds up the results as they come in. Genome co-occurrence is counted in the
    main process as a matrix (_GenomeMatrix), because many more pairs of
    annotations share a genome than a CUGO unit.

    Returns a dict with node Counters (node_protein, node_cugo, node_genome), CUGO edge Counters
    (cugo_directed, cugo_pair_genomes) and, for genome edges, genome_names / genome_matrix
    (annotation x annotation genome co-occurrence counts, diagonal = genomes per annotation).
    """
    # ===============================
    # Check options
    # ===============================
    annotation_column = f'{annotation_source}_ID'
    if annotation_column not in ANNOTATION_COLUMNS:
        raise ValueError('Invalid annotation source. Please select one of the following: COG, KEGG, Pfam')
    if cugo_range < 0:
        raise ValueError('--cugo_range must be 0 or larger')
    if len(genome_ids) >= MAX_GENOMES:
        raise ValueError(f'At most {MAX_GENOMES - 1} genomes are supported')

    types = _resolve_edge_types(edge_types)
    cugo_edges = 'cugo' in types
    genome_edges = 'genome' in types

    # ===============================
    # Count batches of genomes in parallel and add them up
    # ===============================
    batches = [genome_ids[i:i + GENOMES_PER_TASK] for i in range(0, len(genome_ids), GENOMES_PER_TASK)]
    totals = None
    genome_matrix = _GenomeMatrix() if genome_edges else None

    # spawn rather than fork: the main process runs BLAS (genome matrix) while workers are started
    with ProcessPoolExecutor(max_workers=threads, mp_context=multiprocessing.get_context('spawn')) as executor:
        tasks = ((db_path, batch, annotation_column, cugo_range, cugo_edges, genome_edges) for batch in batches)
        with tqdm(total=len(genome_ids), desc=f"Counting {annotation_source} co-occurrence", unit='genome') as bar:
            for batch, result in zip(batches, _ordered_results(executor, _count_genome_batch, tasks, threads)):
                genome_sets = result.pop('genome_sets')
                if genome_matrix is not None:
                    genome_matrix.add(genome_sets)
                if totals is None:
                    totals = result
                else:
                    for key, value in result.items():
                        if isinstance(value, Counter):
                            totals[key].update(value)
                        else:
                            totals[key] += value
                bar.update(len(batch))

    if genome_matrix is not None:
        totals['genome_names'], totals['genome_matrix'] = genome_matrix.result()

    if totals['empty_genomes']:
        logger.warning(f"{totals['empty_genomes']} genome(s) have no {annotation_source}-annotated proteins")
    logger.info(f"Processed {len(genome_ids)} genomes: {totals['n_cugo']} CUGO units and "
                f"{len(totals['node_protein'])} distinct {annotation_source} annotations")
    return totals


# ======================================
# Edge tables
# ======================================
def _edge_table(source, target, edge_type, source_count, target_count,
                source_total, target_total, genome_count) -> pd.DataFrame:
    """Build an edge table with the same columns and weights for both edge types.

    Divides the count of each annotation of a pair by its total number of occurrences, which gives the two
    fractions; weight_high and weight_low are the larger and the smaller of these.
    """
    source_count = np.asarray(source_count, dtype=np.int64)
    target_count = np.asarray(target_count, dtype=np.int64)
    source_fraction = source_count / np.asarray(source_total, dtype=np.float64)
    target_fraction = target_count / np.asarray(target_total, dtype=np.float64)
    return pd.DataFrame({
        'source': source,
        'target': target,
        'edge_type': edge_type,
        'source_count': source_count,
        'target_count': target_count,
        'source_fraction': source_fraction,
        'target_fraction': target_fraction,
        'weight_high': np.maximum(source_fraction, target_fraction),
        'weight_low': np.minimum(source_fraction, target_fraction),
        'genome_count': np.asarray(genome_count, dtype=np.int64),
    }, columns=EDGE_COLUMNS)


def cugo_edge_table(counts: dict) -> pd.DataFrame:
    """Build the table of cugo edges: annotations within --cugo_range CUGO units of each other.

    Takes every pair that is linked in at least one genome. The count of an annotation is the number of its
    CUGO units that have the other annotation nearby, and its fraction is relative to all CUGO units that
    hold it. Pairs are in alphabetical order.
    """
    directed = counts['cugo_directed']
    node_cugo = counts['node_cugo']
    pairs = sorted(counts['cugo_pair_genomes'])
    return _edge_table(
        source=[a for a, _ in pairs],
        target=[b for _, b in pairs],
        edge_type='cugo',
        source_count=[directed[(a, b)] for a, b in pairs],
        target_count=[directed[(b, a)] for a, b in pairs],
        source_total=[node_cugo[a] for a, _ in pairs],
        target_total=[node_cugo[b] for _, b in pairs],
        genome_count=[counts['cugo_pair_genomes'][pair] for pair in pairs],
    )


def genome_edge_table(counts: dict, min_edge_count: int = 1) -> pd.DataFrame:
    """Build the table of genome edges: annotations that occur in the same genome.

    Reads the pairs with at least min_edge_count shared genomes from the upper triangle of the genome
    matrix, so each pair is taken once, and orients them alphabetically. Fractions are relative to the
    number of genomes with each annotation, which is on the diagonal of the matrix.
    """
    names = np.array(counts['genome_names'], dtype=object)
    matrix = counts['genome_matrix']
    totals = np.diag(matrix)
    rows, cols = np.nonzero(np.triu(matrix >= max(1, min_edge_count), k=1))
    pair_counts = matrix[rows, cols]
    # orient each pair alphabetically, as for cugo edges
    swap = names[rows] > names[cols]
    rows, cols = np.where(swap, cols, rows), np.where(swap, rows, cols)
    return _edge_table(
        source=names[rows],
        target=names[cols],
        edge_type='genome',
        source_count=pair_counts,
        target_count=pair_counts,
        source_total=totals[rows],
        target_total=totals[cols],
        genome_count=pair_counts,
    )


# ======================================
# Annotation definitions
# ======================================
def _fetch_definitions(db_path: str, annotation_source: str) -> dict:
    """Return {annotation: definition}, used to describe the nodes in the node table.

    Reads the definition table of the annotation source (see DEFINITION_TABLES). Returns an empty dict when
    the source has no such table (Pfam) or the database does not contain it.
    """
    if annotation_source not in DEFINITION_TABLES:
        return {}
    table, id_column, definition_column = DEFINITION_TABLES[annotation_source]
    conn = _connect_readonly(db_path)
    try:
        exists = conn.execute("SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = ?", (table,)).fetchone()
        if not exists:
            logger.info(f"No {table} table in database; node table is written without definitions")
            return {}
        return {annotation: definition for annotation, definition in conn.execute(
            f"SELECT {id_column}, {definition_column} FROM {table} WHERE {definition_column} IS NOT NULL")}
    finally:
        conn.close()


# ======================================
# GraphML export
# ======================================
def _graphml_type(series: pd.Series) -> str:
    """Return the GraphML attribute type of a table column.

    Integer columns become 'long', floating point columns 'double' and all others 'string'.
    """
    if series.dtype.kind in 'iu':
        return 'long'
    if series.dtype.kind == 'f':
        return 'double'
    return 'string'


def _graphml_value(value) -> str:
    """Format a single table value for GraphML.

    Floating point numbers are shortened to 6 significant digits; in all other values the characters that
    have a meaning in XML are escaped.
    """
    if isinstance(value, (float, np.floating)):
        return f'{value:.6g}'
    return escape(str(value))


def write_graphml(nodes: pd.DataFrame, edges: pd.DataFrame, graphml_path: str):
    """Write the network as undirected GraphML, to open it in Cytoscape, Gephi, networkx or igraph.

    Declares every column of the node and edge tables as an attribute, then writes the nodes and edges row
    by row; missing values, such as the module of an annotation without one, are left out. A pair linked by
    both edge types gets two parallel edges, told apart by the edge_type attribute.
    """
    node_attributes = [col for col in nodes.columns if col != 'annotation']
    edge_attributes = [col for col in edges.columns if col not in ('source', 'target')]

    with open(graphml_path, 'w', encoding='utf-8') as f:
        f.write('<?xml version="1.0" encoding="UTF-8"?>\n'
                '<graphml xmlns="http://graphml.graphdrawing.org/xmlns" '
                'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" '
                'xsi:schemaLocation="http://graphml.graphdrawing.org/xmlns '
                'http://graphml.graphdrawing.org/xmlns/1.0/graphml.xsd">\n')
        for col in node_attributes:
            f.write(f'  <key id="n_{col}" for="node" attr.name="{col}" attr.type="{_graphml_type(nodes[col])}"/>\n')
        for col in edge_attributes:
            f.write(f'  <key id="e_{col}" for="edge" attr.name="{col}" attr.type="{_graphml_type(edges[col])}"/>\n')
        f.write('  <graph id="G" edgedefault="undirected">\n')

        for row in zip(nodes['annotation'], *(nodes[col] for col in node_attributes)):
            # missing values (e.g. no module) are left out, as GraphML intends
            data = ''.join(f'<data key="n_{col}">{_graphml_value(value)}</data>'
                           for col, value in zip(node_attributes, row[1:]) if not pd.isna(value))
            f.write(f'    <node id={quoteattr(str(row[0]))}>{data}</node>\n')

        for i, row in enumerate(zip(edges['source'], edges['target'], *(edges[col] for col in edge_attributes))):
            data = ''.join(f'<data key="e_{col}">{_graphml_value(value)}</data>'
                           for col, value in zip(edge_attributes, row[2:]) if not pd.isna(value))
            f.write(f'    <edge id="e{i}" source={quoteattr(str(row[0]))} target={quoteattr(str(row[1]))}>'
                    f'{data}</edge>\n')

        f.write('  </graph>\n</graphml>\n')


# ======================================
# Partition the network into modules
# ======================================
def cugo_modules(edges: pd.DataFrame) -> tuple:
    """Partition annotations into modules: connected components of the cugo edges.

    Builds a sparse adjacency matrix of the given edges and finds its connected components, so two
    annotations are in one module when a chain of edges links them. Modules are numbered 1, 2, ... by
    decreasing size (ties broken by first member name); annotations without cugo edges get no module.

    Returns ({annotation: module}, module table); cugo_edges and mean_weight_low in the module table
    describe the edges used for the partition.
    """
    cugo = edges[edges['edge_type'] == 'cugo']
    if cugo.empty:
        return {}, pd.DataFrame(columns=MODULE_COLUMNS)

    names = np.array(sorted(set(cugo['source']) | set(cugo['target'])), dtype=object)
    index = {name: i for i, name in enumerate(names)}
    rows = cugo['source'].map(index).to_numpy()
    cols = cugo['target'].map(index).to_numpy()
    adjacency = coo_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(len(names), len(names)))
    _, labels = connected_components(adjacency, directed=False)

    # names are sorted, so the first member of each component is its alphabetically first annotation
    components = pd.DataFrame({'annotation': names, 'component': labels})
    summary = components.groupby('component')['annotation'].agg(['size', 'first'])
    summary = summary.sort_values(['size', 'first'], ascending=[False, True])
    module_of_component = {component: rank for rank, component in enumerate(summary.index, start=1)}
    module = dict(zip(names, (module_of_component[c] for c in labels)))

    edge_module = cugo['source'].map(module)
    modules = pd.DataFrame({
        'module': range(1, len(summary) + 1),
        'size': summary['size'].to_numpy(),
    })
    modules['cugo_edges'] = modules['module'].map(edge_module.value_counts()).astype(int)
    modules['mean_weight_low'] = modules['module'].map(cugo.groupby(edge_module)['weight_low'].mean())
    members = components.assign(module=components['component'].map(module_of_component))
    modules['members'] = modules['module'].map(members.groupby('module')['annotation'].agg(','.join))
    return module, modules[MODULE_COLUMNS]


# ======================================
# Write node, edge and module tables
# ======================================
def write_network(counts: dict,
                  output_dir: str,
                  dataset: str,
                  annotation_source: str = 'COG',
                  edge_types: str = 'both',
                  min_edge_count: int = 1,
                  min_weight_high: float = 0.0,
                  min_weight_low: float = 0.0,
                  graphml: bool = False,
                  partition: bool = False,
                  partition_min_edge_count: int = None,
                  partition_min_weight_low: float = None,
                  partition_min_weight_high: float = None,
                  db_path: str = None,
                  force: bool = False) -> tuple:
    """Write the node and edge tables of the network as TSV, and optionally modules and GraphML.

    Builds the edge table of each edge type from the counts, finds the modules, applies the edge filters
    and describes the nodes. An edge is written when min(source_count, target_count) >= min_edge_count and
    its weight_high and weight_low reach the given minimums. All annotations are written as nodes, with
    per-edge-type degrees computed from the edges that are written.

    With partition, annotations are split into modules: the connected components of the cugo edges with
    min(source_count, target_count) >= partition_min_edge_count, weight_high >= partition_min_weight_high
    and weight_low >= partition_min_weight_low. These default to PARTITION_MIN_EDGE_COUNT,
    PARTITION_MIN_WEIGHT_HIGH and PARTITION_MIN_WEIGHT_LOW, or to the edge filters if those are stricter;
    when given they are independent of the edge filters, so a strict partition can be combined with a
    permissive edge table. Modules are added to the nodes (module, module_size), to the written cugo edges
    that were used for the partition (module), and written as a module table.

    Returns (node table path, edge table path).
    """
    _validate_filters(min_edge_count, min_weight_high, min_weight_low)
    types = _resolve_edge_types(edge_types)
    partition_min_edge_count, partition_min_weight_low, partition_min_weight_high = _partition_filters(
        partition, types, min_edge_count, min_weight_low, min_weight_high,
        partition_min_edge_count, partition_min_weight_low, partition_min_weight_high)
    edges_path = ensure_path(output_dir, f'{dataset}_network_edges.tsv', force=force)
    nodes_path = ensure_path(output_dir, f'{dataset}_network_nodes.tsv', force=force)

    # ===============================
    # Build the edge table
    # ===============================
    tables = []
    if 'cugo' in types:
        tables.append(cugo_edge_table(counts))
    if 'genome' in types:
        tables.append(genome_edge_table(counts, min_edge_count=min_edge_count))
    edges = pd.concat(tables, ignore_index=True)

    # ===============================
    # Partition annotations into modules
    # ===============================
    if partition:
        min_count = np.minimum(edges['source_count'], edges['target_count'])
        in_partition = ((edges['edge_type'] == 'cugo')
                        & (min_count >= partition_min_edge_count)
                        & (edges['weight_low'] >= partition_min_weight_low)
                        & (edges['weight_high'] >= partition_min_weight_high))
        module, modules = cugo_modules(edges[in_partition])
        edges['module'] = edges['source'].map(module).where(in_partition).astype('Int64')

    # ===============================
    # Filter and write edges
    # ===============================
    keep = ((np.minimum(edges['source_count'], edges['target_count']) >= min_edge_count)
            & (edges['weight_high'] >= min_weight_high)
            & (edges['weight_low'] >= min_weight_low))
    edges = edges[keep].sort_values(['edge_type', 'weight_low', 'genome_count', 'source', 'target'],
                                    ascending=[True, False, False, True, True])
    edges.to_csv(edges_path, sep='\t', index=False, float_format='%.4f')

    # ===============================
    # Describe and write nodes
    # ===============================
    node_protein = counts['node_protein']
    nodes = pd.DataFrame({'annotation': sorted(node_protein, key=lambda a: (-node_protein[a], a))})
    nodes['protein_count'] = nodes['annotation'].map(node_protein)
    nodes['cugo_count'] = nodes['annotation'].map(counts['node_cugo'])
    nodes['genome_count'] = nodes['annotation'].map(counts['node_genome'])
    for edge_type in EDGE_TYPES:
        typed = edges[edges['edge_type'] == edge_type]
        degree = pd.concat([typed['source'], typed['target']]).value_counts()
        nodes[f'degree_{edge_type}'] = nodes['annotation'].map(degree).fillna(0).astype(int)
    if partition:
        nodes['module'] = nodes['annotation'].map(module).astype('Int64')
        nodes['module_size'] = nodes['module'].map(dict(zip(modules['module'], modules['size']))).astype('Int64')
    definitions = _fetch_definitions(db_path, annotation_source) if db_path else {}
    if definitions:
        nodes['definition'] = nodes['annotation'].map(definitions).fillna('')
    nodes.to_csv(nodes_path, sep='\t', index=False)

    # ===============================
    # Write modules and GraphML
    # ===============================
    if partition:
        modules_path = ensure_path(output_dir, f'{dataset}_network_modules.tsv', force=force)
        modules.to_csv(modules_path, sep='\t', index=False, float_format='%.4f')
        sizes = modules['size']
        logger.info(f"Partitioned {int(sizes.sum())} annotations into {len(modules)} modules using "
                    f"{int(modules['cugo_edges'].sum())} cugo edges with min count >= {partition_min_edge_count}, "
                    f"weight_high >= {partition_min_weight_high:g} and weight_low >= {partition_min_weight_low:g} "
                    f"(largest {int(sizes.max()) if len(sizes) else 0}, "
                    f"{int((sizes == 2).sum())} pairs); wrote {modules_path}")

    if graphml:
        graphml_path = ensure_path(output_dir, f'{dataset}_network.graphml', force=force)
        logger.info(f"Writing GraphML ({len(nodes)} nodes, {len(edges)} edges)...")
        write_graphml(nodes, edges, graphml_path)
        logger.info(f"Wrote GraphML to {graphml_path}")

    for edge_type in types:
        logger.info(f"Wrote {int((edges['edge_type'] == edge_type).sum())} {edge_type} edges to {edges_path}")
    logger.info(f"Wrote {len(nodes)} nodes to {nodes_path}")
    return nodes_path, edges_path


# ======================================
# aastk network CLI FUNCTION
# ======================================
def network(db_path: str,
            annotation_source: str = 'COG',
            output_dir: str = None,
            edge_types: str = 'both',
            cugo_range: int = 0,
            genome_id_list: str = None,
            taxonomy_list: str = None,
            taxonomy_column: str = None,
            min_edge_count: int = 1,
            min_weight_high: float = 0.0,
            min_weight_low: float = 0.0,
            graphml: bool = False,
            partition: bool = False,
            partition_min_edge_count: int = None,
            partition_min_weight_low: float = None,
            partition_min_weight_high: float = None,
            threads: int = 1,
            force: bool = False) -> tuple:
    """Build an annotation co-occurrence network and write its tables (aastk network).

    Checks the options and existing output first, so a long run does not fail at the end. Then selects the
    genomes, counts how often annotations occur together in CUGO units and/or genomes (cooccurrence) and
    writes the network (write_network). Output files are named after the database, the genome and taxonomy
    lists, the annotation source and the CUGO range.

    Returns (node table path, edge table path).
    """
    # ===============================
    # Check options
    # ===============================
    if not Path(db_path).is_file():
        raise FileNotFoundError(f"Database not found: {db_path}")
    types = _resolve_edge_types(edge_types)
    if cugo_range < 0:
        raise ValueError('--cugo_range must be 0 or larger')
    _validate_filters(min_edge_count, min_weight_high, min_weight_low)
    _partition_filters(partition, types, min_edge_count, min_weight_low, min_weight_high,
                       partition_min_edge_count, partition_min_weight_low, partition_min_weight_high)

    # ===============================
    # Output file names
    # ===============================
    name_parts = [Path(db_path).name.split('.')[0]]
    for filter_path in (genome_id_list, taxonomy_list):
        if filter_path:
            name_parts.append(Path(filter_path).stem)
    name_parts.append(annotation_source)
    if 'cugo' in types and cugo_range:
        name_parts.append(f'r{cugo_range}')
    dataset = '_'.join(name_parts)

    # fail on existing output before the (potentially long) counting step
    for suffix in ('edges', 'nodes'):
        ensure_path(output_dir, f'{dataset}_network_{suffix}.tsv', force=force)
    if graphml:
        ensure_path(output_dir, f'{dataset}_network.graphml', force=force)
    if partition:
        ensure_path(output_dir, f'{dataset}_network_modules.tsv', force=force)

    # ===============================
    # Select genomes, count and write the network
    # ===============================
    logger.info("Selecting genomes...")
    genome_ids = select_genomes(db_path=db_path,
                                genome_id_list=genome_id_list,
                                taxonomy_list=taxonomy_list,
                                taxonomy_column=taxonomy_column)
    logger.info(f"Building {annotation_source} network ({', '.join(types)} edges"
                f"{f', cugo_range {cugo_range}' if 'cugo' in types else ''}) from {len(genome_ids)} genomes")

    counts = cooccurrence(db_path=db_path,
                          genome_ids=genome_ids,
                          annotation_source=annotation_source,
                          cugo_range=cugo_range,
                          edge_types=edge_types,
                          threads=threads)

    return write_network(counts=counts,
                         output_dir=output_dir,
                         dataset=dataset,
                         annotation_source=annotation_source,
                         edge_types=edge_types,
                         min_edge_count=min_edge_count,
                         min_weight_high=min_weight_high,
                         min_weight_low=min_weight_low,
                         graphml=graphml,
                         partition=partition,
                         partition_min_edge_count=partition_min_edge_count,
                         partition_min_weight_low=partition_min_weight_low,
                         partition_min_weight_high=partition_min_weight_high,
                         db_path=db_path,
                         force=force)


# ======================================
# network_plot: settings
# ======================================
PLOT_TYPES = ['ego', 'heatmap']
PLOT_WEIGHTS = ['weight_low', 'weight_high', 'fraction']
EDGE_READ_CHUNK = 2_000_000
MAX_MODULE_COLOURS = 20
NO_MODULE_COLOUR = 'white'
OTHER_MODULE_COLOUR = '#bbbbbb'


# ======================================
# network_plot: read tables and name output
# ======================================
def _safe_name(values: list, max_length: int = 60) -> str:
    """Turn a list of annotations into text that can be used in a file name.

    Joins them with '_', replaces every run of other special characters by '-' and cuts the result to
    max_length characters.
    """
    return re.sub(r'[^A-Za-z0-9._-]+', '-', '_'.join(values))[:max_length]


def _dataset_from_edges(edges_path: str) -> str:
    """Return the dataset name of an edge table, used to name and title the plots.

    Removes '_network_edges.tsv' from the file name, or only the extension if the file is named otherwise.
    """
    name = Path(edges_path).name
    suffix = '_network_edges.tsv'
    return name[:-len(suffix)] if name.endswith(suffix) else Path(edges_path).stem


def load_edges(edges_path: str,
               edge_types: str = 'both',
               min_edge_count: int = 1,
               min_weight_high: float = 0.0,
               min_weight_low: float = 0.0) -> pd.DataFrame:
    """Read the edges to plot from a network edge table.

    Reads the table in chunks of EDGE_READ_CHUNK rows and keeps only the edges of the given types that pass
    the filters, so a large table does not have to fit in memory. Raises an error if columns are missing or
    if no edges are left.
    """
    _validate_filters(min_edge_count, min_weight_high, min_weight_low)
    types = _resolve_edge_types(edge_types)
    kept = []
    reader = pd.read_csv(edges_path, sep='\t', chunksize=EDGE_READ_CHUNK,
                         dtype={'source': str, 'target': str, 'edge_type': str})
    for chunk in reader:
        missing = set(EDGE_COLUMNS) - set(chunk.columns)
        if missing:
            raise ValueError(f"{edges_path} is not an aastk network edge table (missing: {', '.join(sorted(missing))})")
        keep = (chunk['edge_type'].isin(types)
                & (np.minimum(chunk['source_count'], chunk['target_count']) >= min_edge_count)
                & (chunk['weight_high'] >= min_weight_high)
                & (chunk['weight_low'] >= min_weight_low))
        kept.append(chunk[keep])
    edges = pd.concat(kept, ignore_index=True)
    if edges.empty:
        raise RuntimeError(f"No {'/'.join(types)} edges in {edges_path} pass the filters")
    logger.info(f"Loaded {len(edges)} {'/'.join(types)} edges from {edges_path}")
    return edges


def _default_nodes_path(edges_path: str) -> str:
    """Return the path of the node table that `network` writes next to an edge table.

    Replaces '_network_edges.tsv' at the end of the path by '_network_nodes.tsv'; returns None if the edge
    table has another name.
    """
    edges_path = Path(edges_path)
    suffix = '_network_edges.tsv'
    if not edges_path.name.endswith(suffix):
        return None
    return str(edges_path.with_name(edges_path.name[:-len(suffix)] + '_network_nodes.tsv'))


def load_nodes(nodes_path: str) -> pd.DataFrame:
    """Read the node table, which provides node sizes and modules for the plots.

    Returns a table indexed by annotation. The node table is optional: if it cannot be found, a warning is
    given and None returned, and plots are made without node sizes and modules.
    """
    if not nodes_path:
        logger.warning('The edge table is not named <dataset>_network_edges.tsv, so its node table cannot be found; '
                       'plotting without node sizes and modules (use --nodes_path to give the node table)')
        return None
    if not Path(nodes_path).is_file():
        logger.warning(f"Node table not found ({nodes_path}); plotting without node sizes and modules")
        return None
    nodes = pd.read_csv(nodes_path, sep='\t', dtype={'annotation': str}).set_index('annotation')
    for col in ('module', 'module_size'):
        if col in nodes.columns:
            nodes[col] = nodes[col].astype('Int64')
    return nodes


# ======================================
# network_plot: select and colour annotations
# ======================================
def module_members(nodes: pd.DataFrame, modules: list) -> list:
    """Return the annotations of the given modules, to plot modules instead of single annotations.

    Looks the modules up in the node table and lists their members module by module, largest protein count
    first. Modules that do not exist are skipped with a warning; it is an error if none exist or if the
    node table has no modules.
    """
    if nodes is None or 'module' not in nodes.columns:
        raise ValueError('--modules needs a node table with modules; run network with --partition '
                         '(and pass --nodes_path if the node table is not next to the edge table)')
    present = set(nodes['module'].dropna().astype(int))
    missing = [m for m in modules if m not in present]
    if missing:
        logger.warning(f"Module(s) not in the node table, skipped: {', '.join(map(str, missing))}")
    members = []
    for m in dict.fromkeys(modules):
        if m in present:
            group = nodes[nodes['module'] == m]
            sort_by = 'protein_count' if 'protein_count' in nodes.columns else 'module'
            members += list(group.sort_values(sort_by, ascending=False, kind='stable').index)
    if not members:
        raise RuntimeError('None of the requested modules are in the node table')
    return members


def module_colours(nodes: pd.DataFrame, names: list) -> tuple:
    """Colour annotations by module.

    The modules with most annotations among `names` (at most MAX_MODULE_COLOURS) get their own colour,
    other modules share a grey and annotations without a module are white.

    Returns (colour per name, legend handles), or (None, []) if there are no modules to show.
    """
    if nodes is None or 'module' not in nodes.columns:
        return None, []
    module = nodes['module'].reindex(names)
    counts = module.dropna().astype(int).value_counts()
    if counts.empty:
        return None, []
    ranked = sorted(counts.index, key=lambda m: (-counts[m], m))[:MAX_MODULE_COLOURS]
    cmap = matplotlib.colormaps['tab10' if len(ranked) <= 10 else 'tab20']
    colour_of = {m: cmap(i) for i, m in enumerate(sorted(ranked))}
    colours = [NO_MODULE_COLOUR if pd.isna(m) else colour_of.get(int(m), OTHER_MODULE_COLOUR) for m in module]

    sizes = nodes.groupby('module').size()  # module sizes within the node table
    handles = [Line2D([0], [0], marker='o', ls='', markerfacecolor=colour_of[m], markeredgecolor='black',
                      markersize=8, label=f'module {m} ({counts[m]} of {int(sizes[m])})')
               for m in sorted(ranked)]
    if len(counts) > len(ranked):
        handles.append(Line2D([0], [0], marker='o', ls='', markerfacecolor=OTHER_MODULE_COLOUR,
                              markeredgecolor='black', markersize=8,
                              label=f'{len(counts) - len(ranked)} other modules'))
    if module.isna().any():
        handles.append(Line2D([0], [0], marker='o', ls='', markerfacecolor=NO_MODULE_COLOUR,
                              markeredgecolor='black', markersize=8, label='no module'))
    return colours, handles


def _check_annotations(edges: pd.DataFrame, annotations: list) -> list:
    """Return the requested annotations that can be plotted.

    Keeps the annotations that are part of at least one edge, without repeats. The others are skipped with a
    warning; it is an error if none are left.
    """
    present = set(edges['source']) | set(edges['target'])
    found = [a for a in dict.fromkeys(annotations) if a in present]
    missing = [a for a in annotations if a not in present]
    if missing:
        logger.warning(f"Annotation(s) without edges after filtering, skipped: {', '.join(missing)}")
    if not found:
        raise RuntimeError("None of the requested annotations have edges after filtering")
    return found


def select_partners(edges: pd.DataFrame, annotations: list, top: int, weight: str) -> list:
    """Return the `top` partners of the given annotations, to add their closest neighbours to a plot.

    Collects all edges of the given annotations, scores each partner by its strongest edge to any of them
    and returns the best scoring ones, strongest first.
    """
    if top <= 0:
        return []
    query = set(annotations)
    incident = edges[edges['source'].isin(query) | edges['target'].isin(query)]
    partner = np.where(incident['source'].isin(query), incident['target'], incident['source'])
    scores = pd.Series(incident[weight].to_numpy(), index=partner)
    scores = scores[~scores.index.isin(query)].groupby(level=0).max()
    return list(scores.sort_values(ascending=False, kind='stable').head(top).index)


# ======================================
# network_plot: ego network
# ======================================
def _weight_matrix(edges: pd.DataFrame, names: list, weight: str) -> np.ndarray:
    """Turn an edge table into an annotation x annotation matrix of an edge weight.

    Every edge fills the cells [i, j] and [j, i]; cells without an edge are NaN. For weight='fraction' the
    two differ: cell [i, j] is the fraction of annotation i's occurrences that have annotation j as partner.
    """
    index = {name: i for i, name in enumerate(names)}
    matrix = np.full((len(names), len(names)), np.nan)
    sub = edges[edges['source'].isin(index) & edges['target'].isin(index)]
    rows = sub['source'].map(index).to_numpy()
    cols = sub['target'].map(index).to_numpy()
    if weight == 'fraction':
        matrix[rows, cols] = sub['source_fraction'].to_numpy()
        matrix[cols, rows] = sub['target_fraction'].to_numpy()
    else:
        matrix[rows, cols] = sub[weight].to_numpy()
        matrix[cols, rows] = sub[weight].to_numpy()
    return matrix


def _stress_layout(distances: np.ndarray, iterations: int = 300) -> np.ndarray:
    """Place points in 2D so that their distances resemble the given distances.

    Starts from classical multidimensional scaling (the two main eigenvectors of the centred distance
    matrix) and improves it with a fixed number of SMACOF iterations, each of which lowers the difference
    between the given distances and those in the plot. The result is the same in every run.
    """
    n = distances.shape[0]
    if n == 1:
        return np.zeros((1, 2))
    if n == 2:
        return np.array([[-distances[0, 1] / 2, 0.0], [distances[0, 1] / 2, 0.0]])

    centering = np.eye(n) - np.ones((n, n)) / n
    gram = -0.5 * centering @ (distances ** 2) @ centering
    values, vectors = np.linalg.eigh(gram)
    positions = vectors[:, -2:] * np.sqrt(np.clip(values[-2:], 1e-9, None))
    # small deterministic jitter so coincident points can separate
    positions += np.random.default_rng(0).normal(scale=1e-3, size=positions.shape)

    for _ in range(iterations):
        current = np.sqrt(((positions[:, None, :] - positions[None, :, :]) ** 2).sum(axis=2))
        with np.errstate(divide='ignore', invalid='ignore'):
            ratio = np.where(current > 0, distances / current, 0.0)
        guttman = -ratio
        np.fill_diagonal(guttman, 0.0)
        np.fill_diagonal(guttman, -guttman.sum(axis=1))
        positions = guttman @ positions / n
    return positions


def plot_ego_network(edges: pd.DataFrame,
                     nodes: pd.DataFrame,
                     annotations: list,
                     top: int,
                     weight: str,
                     title: str,
                     plot_paths: list):
    """Plot the given annotations and their top partners, with all edges among them.

    Selects the partners with the strongest edges, places the annotations with _stress_layout using
    1 - strongest weight as distance, so strongly linked annotations sit close together, and draws the
    edges and nodes. Line width shows the weight, line colour the edge type, node size the protein count
    and node colour the module. The figure is saved to each of plot_paths (one per file format).
    """
    # ===============================
    # Select annotations and their edges
    # ===============================
    centres = _check_annotations(edges, annotations)
    names = centres + select_partners(edges, centres, top, weight)
    if len(names) == len(centres) and len(centres) == 1:
        raise RuntimeError(f"{centres[0]} has no partners after filtering")

    index = {name: i for i, name in enumerate(names)}
    sub = edges[edges['source'].isin(index) & edges['target'].isin(index)]

    # ===============================
    # Layout
    # ===============================
    # layout: strongly linked annotations close together (distance = 1 - strongest weight)
    strength = np.zeros((len(names), len(names)))
    rows = sub['source'].map(index).to_numpy()
    cols = sub['target'].map(index).to_numpy()
    np.maximum.at(strength, (rows, cols), sub[weight].to_numpy())
    strength = np.maximum(strength, strength.T)
    distances = 1.0 - strength
    np.fill_diagonal(distances, 0.0)
    positions = _stress_layout(distances)

    # ===============================
    # Draw edges
    # ===============================
    fig, ax = plt.subplots(figsize=(10, 10))
    types = sorted(sub['edge_type'].unique())
    cmap = plt.get_cmap('tab10')
    type_colours = {edge_type: cmap(i) for i, edge_type in enumerate(types)}

    # a pair linked by several edge types gets parallel lines, shifted sideways so each stays visible
    span = np.ptp(positions, axis=0).max() or 1.0
    spacing = 0.008 * span
    pair_types = sub.groupby(['source', 'target'])['edge_type'].agg(lambda t: sorted(t)).to_dict()

    def segment(source, target, edge_type):
        """Return the line (start, end) of an edge.

        Pairs linked by several edge types get parallel lines: each line is moved sideways, at a right angle to
        the edge, by a distance that depends on its edge type.
        """
        start, end = positions[index[source]], positions[index[target]]
        shared = pair_types[(source, target)]
        if len(shared) == 1:
            return [start, end]
        direction = end - start
        normal = np.array([-direction[1], direction[0]]) / (np.linalg.norm(direction) or 1.0)
        shift = (shared.index(edge_type) - (len(shared) - 1) / 2) * spacing
        return [start + shift * normal, end + shift * normal]

    legend_handles = []
    # draw genome edges below cugo edges
    for edge_type in sorted(types, key=lambda t: t != 'genome'):
        typed = sub[sub['edge_type'] == edge_type]
        segments = [segment(s, t, edge_type) for s, t in zip(typed['source'], typed['target'])]
        widths = 0.3 + 4.0 * typed[weight].to_numpy()
        ax.add_collection(LineCollection(segments, colors=[type_colours[edge_type]], linewidths=widths,
                                         alpha=0.6, zorder=1))
        legend_handles.append(Line2D([0], [0], color=type_colours[edge_type], lw=2.5,
                                     label=f'{edge_type} edge ({len(typed)})'))
    for w in (0.25, 0.5, 1.0):
        legend_handles.append(Line2D([0], [0], color='grey', lw=0.3 + 4.0 * w, label=f'{weight} = {w:g}'))

    # ===============================
    # Draw nodes and labels
    # ===============================
    if nodes is not None and 'protein_count' in nodes.columns:
        counts = nodes['protein_count'].reindex(names).fillna(1).to_numpy(dtype=float)
        sizes = 40 + 460 * np.sqrt(counts / counts.max())
        size_note = 'node size: protein count'
    else:
        sizes = np.full(len(names), 150.0)
        size_note = None
    is_centre = np.array([name in centres for name in names])
    colours, module_handles = module_colours(nodes, names)
    if colours is None:
        # no modules: query annotations black, partners white
        face = np.array(['black' if centre else 'white' for centre in is_centre], dtype=object)
        centre_width = 0.8
    else:
        # modules: fill by module, query annotations with a thick outline
        face = np.array(colours, dtype=object)
        centre_width = 2.5
        legend_handles += [Line2D([], [], ls='', label='')] + module_handles
        legend_handles.append(Line2D([0], [0], marker='o', ls='', markerfacecolor='white', markeredgecolor='black',
                                     markeredgewidth=2.5, markersize=8, label='query annotation'))
    ax.scatter(positions[~is_centre, 0], positions[~is_centre, 1], s=sizes[~is_centre],
               c=list(face[~is_centre]), edgecolors='black', linewidths=0.8, zorder=2)
    ax.scatter(positions[is_centre, 0], positions[is_centre, 1], s=sizes[is_centre],
               c=list(face[is_centre]), edgecolors='black', linewidths=centre_width, zorder=3)
    label_size = max(5, min(9, 400 / len(names)))
    for name, (x, y), centre in zip(names, positions, is_centre):
        ax.annotate(name, (x, y), xytext=(0, 7), textcoords='offset points', ha='center',
                    fontsize=label_size, fontweight='bold' if centre else 'normal', zorder=4)

    # ===============================
    # Title, legend and output
    # ===============================
    ax.set_title(title + (f'\n{size_note}' if size_note else ''), fontsize=11)
    ax.legend(handles=legend_handles, loc='upper left', bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=9)
    ax.set_aspect('equal')
    ax.margins(0.08)
    ax.axis('off')
    for plot_path in plot_paths:
        plt.savefig(plot_path, dpi=300, bbox_inches='tight')
    plt.close(fig)


# ======================================
# network_plot: heatmap
# ======================================
def heatmap_data(edges: pd.DataFrame,
                 annotations: list,
                 top: int,
                 edge_types: str,
                 weight: str) -> tuple:
    """Select and order the annotations of a heatmap and return its values.

    Rows are the given annotations plus their top partners, or without annotations the `top`
    annotations with the highest degree. With both edge types, the upper triangle holds cugo
    weights and the lower triangle genome weights. Order follows average-linkage clustering
    on 1 - weight (mean of the edge types, symmetrised for fractions).

    Returns (ordered names, matrix, order), with order the index of each row before clustering.
    """
    types = _resolve_edge_types(edge_types)
    if weight == 'fraction' and len(types) > 1:
        raise ValueError("weight 'fraction' gives an asymmetric matrix; use it with a single --edge_types")

    # ===============================
    # Select annotations
    # ===============================
    if annotations:
        selected = _check_annotations(edges, annotations)
        names = selected + select_partners(edges, selected, top, weight if weight != 'fraction' else 'weight_high')
    else:
        if top < 2:
            raise ValueError('--top must be at least 2 for a heatmap without --annotations')
        degree = pd.concat([edges['source'], edges['target']]).value_counts()
        names = list(degree.head(top).index)
    if len(names) < 2:
        raise RuntimeError("Fewer than two annotations to show; add annotations or raise --top")

    # ===============================
    # Weights per edge type, ordered by clustering
    # ===============================
    matrices = {edge_type: _weight_matrix(edges[edges['edge_type'] == edge_type], names, weight)
                for edge_type in types}

    if len(names) > 2:
        symmetric = [np.nan_to_num((m + m.T) / 2) for m in matrices.values()]
        distances = 1.0 - np.mean(symmetric, axis=0)
        np.fill_diagonal(distances, 0.0)
        order = dendrogram(linkage(squareform(distances, checks=False), method='average',
                                   optimal_ordering=True), no_plot=True)['leaves']
    else:
        order = list(range(len(names)))
    names = [names[i] for i in order]
    matrices = {t: m[np.ix_(order, order)] for t, m in matrices.items()}

    # ===============================
    # Combine edge types in one matrix
    # ===============================
    if len(types) == 2:
        upper = np.triu(np.ones((len(names), len(names)), dtype=bool), k=1)
        matrix = np.where(upper, matrices['cugo'], matrices['genome'])
    else:
        matrix = matrices[types[0]]
    np.fill_diagonal(matrix, np.nan)
    return names, matrix, order


def plot_heatmap(names: list,
                 matrix: np.ndarray,
                 edge_types: str,
                 weight: str,
                 title: str,
                 plot_path: str,
                 nodes: pd.DataFrame = None):
    """Draw the matrix of heatmap_data() as a heatmap and save it.

    Weights are coloured on a fixed scale from 0 to 1 and pairs without an edge are light grey. With modules
    in the node table, a colour strip along both axes marks each annotation's module. Figure and label size
    follow the number of annotations.
    """
    # ===============================
    # Draw the matrix
    # ===============================
    n = len(names)
    types = _resolve_edge_types(edge_types)
    colours, module_handles = module_colours(nodes, names)
    size = min(30.0, max(6.0, 0.18 * n + 3))
    fig, ax = plt.subplots(figsize=(size + (3.5 if colours else 1.5), size))
    cmap = matplotlib.colormaps['viridis'].copy()
    cmap.set_bad('#eeeeee')
    image = ax.imshow(np.ma.masked_invalid(matrix), cmap=cmap, vmin=0, vmax=1, interpolation='nearest')
    divider = make_axes_locatable(ax)

    # ===============================
    # Axis labels and module colours
    # ===============================
    label_size = max(3, min(9, 500 / n))
    ax.set_xticks(range(n))
    ax.set_xticklabels(names, rotation=90, fontsize=label_size)
    ax.tick_params(length=0)
    label_ax = ax
    if colours:
        strip = np.array([matplotlib.colors.to_rgba(c) for c in colours])
        left = divider.append_axes('left', size=0.15, pad=0.02)
        top = divider.append_axes('top', size=0.15, pad=0.02)
        left.imshow(strip[:, None, :], aspect='auto', interpolation='nearest')
        top.imshow(strip[None, :, :], aspect='auto', interpolation='nearest')
        top.set_xticks([])
        top.set_yticks([])
        left.set_xticks([])
        ax.set_yticks([])
        label_ax = left
    label_ax.set_yticks(range(n))
    label_ax.set_yticklabels(names, fontsize=label_size)
    label_ax.tick_params(length=0)

    # ===============================
    # Title, colour bar, legend and output
    # ===============================
    if len(types) == 2:
        ax.plot([-0.5, n - 0.5], [-0.5, n - 0.5], color='white', lw=1)
        ax.text(n - 1, 0, 'cugo', ha='right', va='top', color='white', fontsize=10, fontweight='bold')
        ax.text(0, n - 1, 'genome', ha='left', va='bottom', color='white', fontsize=10, fontweight='bold')
        title += '\nupper triangle: cugo edges, lower triangle: genome edges'
    elif weight == 'fraction':
        title += '\ncell = fraction of the row annotation\'s occurrences with the column annotation'

    colourbar = fig.colorbar(image, cax=divider.append_axes('right', size=0.25, pad=0.15))
    colourbar.set_label(weight)
    if colours:
        legend_ax = divider.append_axes('right', size=2.0, pad=0.9)
        legend_ax.axis('off')
        legend_ax.legend(handles=module_handles, loc='upper left', frameon=False, fontsize=9, title='node module')
    (top if colours else ax).set_title(title, fontsize=11)
    plt.savefig(plot_path, dpi=300, bbox_inches='tight')
    plt.close(fig)


# ======================================
# aastk network_plot CLI FUNCTION
# ======================================
def network_plot(edges_path: str,
                 plot_type: str,
                 output_dir: str = None,
                 nodes_path: str = None,
                 annotations: list = None,
                 modules: list = None,
                 top: int = 30,
                 edge_types: str = 'both',
                 weight: str = 'weight_low',
                 min_edge_count: int = 1,
                 min_weight_high: float = 0.0,
                 min_weight_low: float = 0.0,
                 svg: bool = False,
                 force: bool = False) -> list:
    """Plot a network written by `network` as an ego network or a clustered heatmap (aastk network_plot).

    Checks the options, reads the node and edge tables, collects the requested annotations and module
    members, and passes these on to the plot function.

    ego:     the given annotations and/or the members of the given modules, plus their `top`
             strongest partners, laid out so that strongly linked annotations sit close
             together, with all edges among them.
    heatmap: annotation x annotation weight matrix of the given annotations and/or module
             members plus their `top` partners, or of the `top` highest-degree annotations,
             ordered by clustering. The matrix is written as a table as well.

    If the node table holds modules (network --partition), nodes are coloured by module.
    Use --top 0 to show only the selected annotations / modules.

    Returns the paths of the plots.
    """
    # ===============================
    # Check options
    # ===============================
    if plot_type not in PLOT_TYPES:
        raise ValueError(f"Invalid plot_type '{plot_type}'. Must be one of: {', '.join(PLOT_TYPES)}")
    if weight not in PLOT_WEIGHTS:
        raise ValueError(f"Invalid weight '{weight}'. Must be one of: {', '.join(PLOT_WEIGHTS)}")
    if top < 0:
        raise ValueError('--top must be 0 or larger')
    if not Path(edges_path).is_file():
        raise FileNotFoundError(f"Edge table not found: {edges_path}")
    types = _resolve_edge_types(edge_types)
    if plot_type == 'ego':
        if not annotations and not modules:
            raise ValueError('An ego network plot requires --annotations and/or --modules')
        if weight == 'fraction':
            raise ValueError("weight 'fraction' is directional and only available for heatmaps")
    _validate_filters(min_edge_count, min_weight_high, min_weight_low)

    # ===============================
    # Read tables and collect annotations
    # ===============================
    if nodes_path is None:
        nodes_path = _default_nodes_path(edges_path)
    nodes = load_nodes(nodes_path)
    selection = list(annotations or [])
    if modules:
        selection += [m for m in module_members(nodes, modules) if m not in selection]

    edges = load_edges(edges_path, edge_types=edge_types, min_edge_count=min_edge_count,
                       min_weight_high=min_weight_high, min_weight_low=min_weight_low)
    # name outputs after the edge types present (an edge table may hold only one type)
    types = [t for t in types if (edges['edge_type'] == t).any()]
    edge_types = types[0] if len(types) == 1 else 'both'

    # ===============================
    # Output file names
    # ===============================
    dataset = _dataset_from_edges(edges_path)
    name_parts = [dataset, plot_type]
    if annotations:
        name_parts.append(_safe_name(annotations))
    if modules:
        name_parts.append('m' + '-'.join(str(m) for m in dict.fromkeys(modules)))
    name_parts += ['_'.join(types), weight]
    stem = '_'.join(name_parts)
    extensions = ['.png', '.svg'] if svg else ['.png']
    plot_paths = [ensure_path(output_dir, stem + ext, force=force) for ext in extensions]
    matrix_path = ensure_path(output_dir, stem + '.tsv', force=force) if plot_type == 'heatmap' else None

    # ===============================
    # Plot
    # ===============================
    described = list(annotations or []) + [f'module {m}' for m in dict.fromkeys(modules or [])]
    if plot_type == 'ego':
        title = f"{dataset}: ego network of {', '.join(described)} ({weight})"
        plot_ego_network(edges, nodes, selection, top, weight, title, plot_paths)
    else:
        names, matrix, _ = heatmap_data(edges, selection, top, edge_types, weight)
        title = f"{dataset}: {'/'.join(types)} {weight}, {len(names)} annotations"
        if described:
            title += f" ({', '.join(described)}{f' + top {top} partners' if top else ''})"
        for plot_path in plot_paths:
            plot_heatmap(names, matrix, edge_types, weight, title, plot_path, nodes=nodes)
        pd.DataFrame(matrix, index=names, columns=names).to_csv(matrix_path, sep='\t', float_format='%.4f',
                                                                index_label='annotation')
        logger.info(f"Wrote heatmap matrix to {matrix_path}")

    for plot_path in plot_paths:
        logger.info(f"Wrote {plot_type} plot to {plot_path}")
    return plot_paths
