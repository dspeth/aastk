#!/usr/bin/env python3
"""Annotation co-occurrence networks built from CUGO units and genomes.

Nodes are annotation IDs (COG, KEGG or Pfam). Two edge types link them:

- cugo:   the annotations occur in the same CUGO unit, or within --cugo_range CUGO units of
          each other on the same contig. CUGO numbers restart at 0 in every genome, so a
          CUGO unit is identified by (genome, contig, cugo_number).
- genome: the annotations occur in the same genome.

Each edge carries, for both of its annotations, the number of that annotation's occurrences
(CUGO units for cugo edges, genomes for genome edges) that have the other annotation as
partner, and that number as a fraction of all its occurrences. weight_high and weight_low
are the larger and smaller of the two fractions.
"""
import logging
import multiprocessing
import re
import sqlite3
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from xml.sax.saxutils import escape, quoteattr

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform
from tqdm import tqdm

from aastk.util import ensure_path
from aastk.db.schema import ANNOTATION_COLUMNS, TAXONOMY_COLUMNS

logger = logging.getLogger(__name__)

SQL_BATCH_SIZE = 900
GENOMES_PER_TASK = 50
GENOME_MATRIX_CHUNK = 1000
# genome co-occurrence counts are accumulated in float32, which is exact up to 2**24
MAX_GENOMES = 2 ** 24

EDGE_TYPES = ['cugo', 'genome']
EDGE_COLUMNS = ['source', 'target', 'edge_type', 'source_count', 'target_count',
                'source_fraction', 'target_fraction', 'weight_high', 'weight_low', 'genome_count']
NODE_COLUMNS = ['annotation', 'protein_count', 'cugo_count', 'genome_count', 'degree_cugo', 'degree_genome']
DEFINITION_TABLES = {
    'COG': ('cog_data', 'COG_ID', 'COG_definition'),
    'KEGG': ('kegg_data', 'KEGG_ID', 'KEGG_definition'),
}
TAXONOMY_RANKS = [col for col in TAXONOMY_COLUMNS if col != 'genome_ID']


def _connect_readonly(db_path: str) -> sqlite3.Connection:
    return sqlite3.connect(f'{Path(db_path).resolve().as_uri()}?mode=ro', uri=True)


def _read_list(path: str) -> list:
    with open(path, 'r') as f:
        return [line.strip() for line in f if line.strip()]


def _resolve_edge_types(edge_types: str) -> list:
    if edge_types == 'both':
        return list(EDGE_TYPES)
    if edge_types in EDGE_TYPES:
        return [edge_types]
    raise ValueError(f"Invalid edge_types '{edge_types}'. Must be one of: cugo, genome, both")


def _validate_filters(min_edge_count: int, min_weight_high: float, min_weight_low: float):
    if min_edge_count < 1:
        raise ValueError('--min_edge_count must be at least 1')
    for name, value in (('--min_weight_high', min_weight_high), ('--min_weight_low', min_weight_low)):
        if not 0.0 <= value <= 1.0:
            raise ValueError(f'{name} must be between 0 and 1')


def select_genomes(db_path: str,
                   genome_id_list: str = None,
                   taxonomy_list: str = None,
                   taxonomy_column: str = None) -> list:
    """Return the genome IDs to include, optionally restricted by genome ID and/or taxon lists."""
    if bool(taxonomy_list) != bool(taxonomy_column):
        raise ValueError("--taxonomy_list and --taxonomy_column must be provided together")
    if taxonomy_column and taxonomy_column not in TAXONOMY_RANKS:
        raise ValueError(f"Invalid taxonomy_column '{taxonomy_column}'. "
                         f"Must be one of: {', '.join(TAXONOMY_RANKS)}")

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
    finally:
        conn.close()

    if genome_id_list:
        requested = set(_read_list(genome_id_list))
        missing = requested - set(genomes)
        if missing:
            logger.warning(f"{len(missing)} genome ID(s) from {genome_id_list} are not in genome_data "
                           f"(or excluded by the taxonomy filter) and are skipped")
        genomes = [g for g in genomes if g in requested]

    if not genomes:
        raise RuntimeError("No genomes selected; check the genome ID and taxonomy filters")
    return genomes


def _count_genome_batch(db_path: str,
                        genome_ids: list,
                        annotation_column: str,
                        cugo_range: int,
                        cugo_edges: bool,
                        genome_edges: bool) -> dict:
    """Collect node counts, directed CUGO co-occurrence counts and per-genome annotation sets
    for a batch of genomes (process worker)."""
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
            units = defaultdict(set)
            for parent_id, cugo_number, annotation in conn.execute(
                    query, (f'{genome_id}___', f'{genome_id}__`')):
                counts['node_protein'][annotation] += 1
                units[(parent_id, cugo_number)].add(annotation)

            if not units:
                counts['empty_genomes'] += 1
                continue

            genome_annotations = set()
            for annotations in units.values():
                counts['node_cugo'].update(annotations)
                genome_annotations.update(annotations)
            counts['node_genome'].update(genome_annotations)
            counts['n_cugo'] += len(units)

            if genome_edges:
                counts['genome_sets'].append(tuple(genome_annotations))

            if cugo_edges:
                genome_pairs = set()
                for (parent_id, cugo_number), annotations in units.items():
                    # neighbourhood: this unit plus cugo_range units on either side on the same contig
                    neighbourhood = set(annotations)
                    for offset in range(1, cugo_range + 1):
                        neighbourhood.update(units.get((parent_id, cugo_number - offset), ()))
                        neighbourhood.update(units.get((parent_id, cugo_number + offset), ()))
                    # an annotation is never its own partner, so there are no self-loops
                    for a in annotations:
                        for b in neighbourhood:
                            if a != b:
                                counts['cugo_directed'][(a, b)] += 1
                                genome_pairs.add((a, b) if a < b else (b, a))
                counts['cugo_pair_genomes'].update(genome_pairs)
    finally:
        conn.close()

    return counts


class _GenomeMatrix:
    """Accumulates the annotation x annotation genome co-occurrence matrix as A += X^T X over
    chunks of genomes, where X is the genome x annotation presence matrix."""

    def __init__(self):
        self.index = {}
        self.names = []
        self.matrix = np.zeros((0, 0), dtype=np.float32)
        self.buffer = []

    def add(self, genome_sets: list):
        self.buffer.extend(genome_sets)
        if len(self.buffer) >= GENOME_MATRIX_CHUNK:
            self.flush()

    def flush(self):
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

    Returns a dict with node Counters (node_protein, node_cugo, node_genome), CUGO edge Counters
    (cugo_directed, cugo_pair_genomes) and, for genome edges, genome_names / genome_matrix
    (annotation x annotation genome co-occurrence counts, diagonal = genomes per annotation).
    """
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

    batches = [genome_ids[i:i + GENOMES_PER_TASK] for i in range(0, len(genome_ids), GENOMES_PER_TASK)]
    totals = None
    genome_matrix = _GenomeMatrix() if genome_edges else None

    # spawn rather than fork: the main process runs BLAS (genome matrix) while workers are started
    with ProcessPoolExecutor(max_workers=threads, mp_context=multiprocessing.get_context('spawn')) as executor:
        futures = {executor.submit(_count_genome_batch, db_path, batch, annotation_column,
                                   cugo_range, cugo_edges, genome_edges): len(batch)
                   for batch in batches}
        with tqdm(total=len(genome_ids), desc=f"Counting {annotation_source} co-occurrence", unit='genome') as bar:
            for future in as_completed(futures):
                result = future.result()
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
                bar.update(futures[future])

    if genome_matrix is not None:
        totals['genome_names'], totals['genome_matrix'] = genome_matrix.result()

    if totals['empty_genomes']:
        logger.warning(f"{totals['empty_genomes']} genome(s) have no {annotation_source}-annotated proteins")
    logger.info(f"Processed {len(genome_ids)} genomes: {totals['n_cugo']} CUGO units and "
                f"{len(totals['node_protein'])} distinct {annotation_source} annotations")
    return totals


def _edge_table(source, target, edge_type, source_count, target_count,
                source_total, target_total, genome_count) -> pd.DataFrame:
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
    """Edges between annotations within --cugo_range CUGO units; fractions relative to CUGO units."""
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
    """Edges between annotations in the same genome; fractions relative to genomes."""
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


def _fetch_definitions(db_path: str, annotation_source: str) -> dict:
    """Return {annotation: definition} if the database holds a definitions table for this source."""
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


def _graphml_type(series: pd.Series) -> str:
    if series.dtype.kind in 'iu':
        return 'long'
    if series.dtype.kind == 'f':
        return 'double'
    return 'string'


def _graphml_value(value) -> str:
    if isinstance(value, (float, np.floating)):
        return f'{value:.6g}'
    return escape(str(value))


def write_graphml(nodes: pd.DataFrame, edges: pd.DataFrame, graphml_path: str):
    """Write the network as undirected GraphML with all node and edge table columns as attributes.

    A pair linked by both edge types gets two parallel edges, told apart by the edge_type attribute.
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
            data = ''.join(f'<data key="n_{col}">{_graphml_value(value)}</data>'
                           for col, value in zip(node_attributes, row[1:]))
            f.write(f'    <node id={quoteattr(str(row[0]))}>{data}</node>\n')

        for i, row in enumerate(zip(edges['source'], edges['target'], *(edges[col] for col in edge_attributes))):
            data = ''.join(f'<data key="e_{col}">{_graphml_value(value)}</data>'
                           for col, value in zip(edge_attributes, row[2:]))
            f.write(f'    <edge id="e{i}" source={quoteattr(str(row[0]))} target={quoteattr(str(row[1]))}>'
                    f'{data}</edge>\n')

        f.write('  </graph>\n</graphml>\n')


def write_network(counts: dict,
                  output_dir: str,
                  dataset: str,
                  annotation_source: str = 'COG',
                  edge_types: str = 'both',
                  min_edge_count: int = 1,
                  min_weight_high: float = 0.0,
                  min_weight_low: float = 0.0,
                  graphml: bool = False,
                  db_path: str = None,
                  force: bool = False) -> tuple:
    """Write the node and edge tables of the network as TSV, and optionally as GraphML.

    An edge is written when min(source_count, target_count) >= min_edge_count and its
    weight_high and weight_low reach the given minimums. All annotations are written as nodes,
    with per-edge-type degrees computed from the edges that are written.
    """
    _validate_filters(min_edge_count, min_weight_high, min_weight_low)
    types = _resolve_edge_types(edge_types)
    edges_path = ensure_path(output_dir, f'{dataset}_network_edges.tsv', force=force)
    nodes_path = ensure_path(output_dir, f'{dataset}_network_nodes.tsv', force=force)

    tables = []
    if 'cugo' in types:
        tables.append(cugo_edge_table(counts))
    if 'genome' in types:
        tables.append(genome_edge_table(counts, min_edge_count=min_edge_count))
    edges = pd.concat(tables, ignore_index=True)

    keep = ((np.minimum(edges['source_count'], edges['target_count']) >= min_edge_count)
            & (edges['weight_high'] >= min_weight_high)
            & (edges['weight_low'] >= min_weight_low))
    edges = edges[keep].sort_values(['edge_type', 'weight_low', 'genome_count', 'source', 'target'],
                                    ascending=[True, False, False, True, True])
    edges.to_csv(edges_path, sep='\t', index=False, float_format='%.4f')

    node_protein = counts['node_protein']
    nodes = pd.DataFrame({'annotation': sorted(node_protein, key=lambda a: (-node_protein[a], a))})
    nodes['protein_count'] = nodes['annotation'].map(node_protein)
    nodes['cugo_count'] = nodes['annotation'].map(counts['node_cugo'])
    nodes['genome_count'] = nodes['annotation'].map(counts['node_genome'])
    for edge_type in EDGE_TYPES:
        typed = edges[edges['edge_type'] == edge_type]
        degree = pd.concat([typed['source'], typed['target']]).value_counts()
        nodes[f'degree_{edge_type}'] = nodes['annotation'].map(degree).fillna(0).astype(int)
    definitions = _fetch_definitions(db_path, annotation_source) if db_path else {}
    if definitions:
        nodes['definition'] = nodes['annotation'].map(definitions).fillna('')
    nodes.to_csv(nodes_path, sep='\t', index=False)

    if graphml:
        graphml_path = ensure_path(output_dir, f'{dataset}_network.graphml', force=force)
        logger.info(f"Writing GraphML ({len(nodes)} nodes, {len(edges)} edges)...")
        write_graphml(nodes, edges, graphml_path)
        logger.info(f"Wrote GraphML to {graphml_path}")

    for edge_type in types:
        logger.info(f"Wrote {int((edges['edge_type'] == edge_type).sum())} {edge_type} edges to {edges_path}")
    logger.info(f"Wrote {len(nodes)} nodes to {nodes_path}")
    return nodes_path, edges_path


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
            threads: int = 1,
            force: bool = False) -> tuple:
    """Build an annotation co-occurrence network (cugo and/or genome edges) and write node/edge TSV tables."""
    if not Path(db_path).is_file():
        raise FileNotFoundError(f"Database not found: {db_path}")
    types = _resolve_edge_types(edge_types)
    if cugo_range < 0:
        raise ValueError('--cugo_range must be 0 or larger')
    _validate_filters(min_edge_count, min_weight_high, min_weight_low)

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
                         db_path=db_path,
                         force=force)


# ======================================
# network_plot: ego network and heatmap
# ======================================
PLOT_TYPES = ['ego', 'heatmap']
PLOT_WEIGHTS = ['weight_low', 'weight_high', 'fraction']
EDGE_READ_CHUNK = 2_000_000


def _safe_name(values: list, max_length: int = 60) -> str:
    return re.sub(r'[^A-Za-z0-9._-]+', '-', '_'.join(values))[:max_length]


def _dataset_from_edges(edges_path: str) -> str:
    name = Path(edges_path).name
    suffix = '_network_edges.tsv'
    return name[:-len(suffix)] if name.endswith(suffix) else Path(edges_path).stem


def load_edges(edges_path: str,
               edge_types: str = 'both',
               min_edge_count: int = 1,
               min_weight_high: float = 0.0,
               min_weight_low: float = 0.0) -> pd.DataFrame:
    """Read a network edge table in chunks, keeping only edges of the given types that pass the filters."""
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


def load_nodes(nodes_path: str) -> pd.DataFrame:
    if not nodes_path or not Path(nodes_path).is_file():
        logger.warning(f"Node table not found ({nodes_path}); nodes are drawn at equal size")
        return None
    return pd.read_csv(nodes_path, sep='\t', dtype={'annotation': str}).set_index('annotation')


def _check_annotations(edges: pd.DataFrame, annotations: list) -> list:
    present = set(edges['source']) | set(edges['target'])
    found = [a for a in dict.fromkeys(annotations) if a in present]
    missing = [a for a in annotations if a not in present]
    if missing:
        logger.warning(f"Annotation(s) without edges after filtering, skipped: {', '.join(missing)}")
    if not found:
        raise RuntimeError("None of the requested annotations have edges after filtering")
    return found


def select_partners(edges: pd.DataFrame, annotations: list, top: int, weight: str) -> list:
    """Return the top partners of the given annotations, ranked by their strongest edge."""
    if top <= 0:
        return []
    query = set(annotations)
    incident = edges[edges['source'].isin(query) | edges['target'].isin(query)]
    partner = np.where(incident['source'].isin(query), incident['target'], incident['source'])
    scores = pd.Series(incident[weight].to_numpy(), index=partner)
    scores = scores[~scores.index.isin(query)].groupby(level=0).max()
    return list(scores.sort_values(ascending=False, kind='stable').head(top).index)


def _weight_matrix(edges: pd.DataFrame, names: list, weight: str) -> np.ndarray:
    """Annotation x annotation matrix of an edge weight (NaN where there is no edge).

    For weight='fraction', cell [i, j] is the fraction of annotation i's occurrences that
    have annotation j as partner."""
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
    """2D layout approximating the given distances: classical MDS start, refined by SMACOF."""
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
                     plot_path: str):
    """Plot the annotations and their top partners, with all edges among them."""
    centres = _check_annotations(edges, annotations)
    names = centres + select_partners(edges, centres, top, weight)
    if len(names) == len(centres) and len(centres) == 1:
        raise RuntimeError(f"{centres[0]} has no partners after filtering")

    index = {name: i for i, name in enumerate(names)}
    sub = edges[edges['source'].isin(index) & edges['target'].isin(index)]

    # layout: strongly linked annotations close together (distance = 1 - strongest weight)
    strength = np.zeros((len(names), len(names)))
    rows = sub['source'].map(index).to_numpy()
    cols = sub['target'].map(index).to_numpy()
    np.maximum.at(strength, (rows, cols), sub[weight].to_numpy())
    strength = np.maximum(strength, strength.T)
    distances = 1.0 - strength
    np.fill_diagonal(distances, 0.0)
    positions = _stress_layout(distances)

    fig, ax = plt.subplots(figsize=(10, 10))
    types = sorted(sub['edge_type'].unique())
    cmap = plt.get_cmap('tab10')
    type_colours = {edge_type: cmap(i) for i, edge_type in enumerate(types)}

    # a pair linked by several edge types gets parallel lines, shifted sideways so each stays visible
    span = np.ptp(positions, axis=0).max() or 1.0
    spacing = 0.008 * span
    pair_types = sub.groupby(['source', 'target'])['edge_type'].agg(lambda t: sorted(t)).to_dict()

    def segment(source, target, edge_type):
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

    if nodes is not None and 'protein_count' in nodes.columns:
        counts = nodes['protein_count'].reindex(names).fillna(1).to_numpy(dtype=float)
        sizes = 40 + 460 * np.sqrt(counts / counts.max())
        size_note = 'node size: protein count'
    else:
        sizes = np.full(len(names), 150.0)
        size_note = None
    is_centre = np.array([name in centres for name in names])
    ax.scatter(positions[~is_centre, 0], positions[~is_centre, 1], s=sizes[~is_centre],
               c='white', edgecolors='black', linewidths=0.8, zorder=2)
    ax.scatter(positions[is_centre, 0], positions[is_centre, 1], s=sizes[is_centre],
               c='black', edgecolors='black', linewidths=0.8, zorder=3)
    label_size = max(5, min(9, 400 / len(names)))
    for name, (x, y), centre in zip(names, positions, is_centre):
        ax.annotate(name, (x, y), xytext=(0, 7), textcoords='offset points', ha='center',
                    fontsize=label_size, fontweight='bold' if centre else 'normal', zorder=4)

    ax.set_title(title + (f'\n{size_note}' if size_note else ''), fontsize=11)
    ax.legend(handles=legend_handles, loc='upper left', bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=9)
    ax.set_aspect('equal')
    ax.margins(0.08)
    ax.axis('off')
    plt.savefig(plot_path, dpi=300, bbox_inches='tight')
    plt.close(fig)


def heatmap_data(edges: pd.DataFrame,
                 annotations: list,
                 top: int,
                 edge_types: str,
                 weight: str) -> tuple:
    """Return (ordered names, matrix) for the heatmap.

    Rows are the given annotations plus their top partners, or without annotations the `top`
    annotations with the highest degree. With both edge types, the upper triangle holds cugo
    weights and the lower triangle genome weights. Order follows average-linkage clustering
    on 1 - weight (mean of the edge types, symmetrised for fractions)."""
    types = _resolve_edge_types(edge_types)
    if weight == 'fraction' and len(types) > 1:
        raise ValueError("weight 'fraction' gives an asymmetric matrix; use it with a single --edge_types")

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
                 plot_path: str):
    n = len(names)
    types = _resolve_edge_types(edge_types)
    size = min(30.0, max(6.0, 0.18 * n + 3))
    fig, ax = plt.subplots(figsize=(size + 1.5, size))
    cmap = plt.get_cmap('viridis').copy()
    cmap.set_bad('#eeeeee')
    image = ax.imshow(np.ma.masked_invalid(matrix), cmap=cmap, vmin=0, vmax=1, interpolation='nearest')

    label_size = max(3, min(9, 500 / n))
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(names, rotation=90, fontsize=label_size)
    ax.set_yticklabels(names, fontsize=label_size)
    ax.tick_params(length=0)

    if len(types) == 2:
        ax.plot([-0.5, n - 0.5], [-0.5, n - 0.5], color='white', lw=1)
        ax.text(n - 1, 0, 'cugo', ha='right', va='top', color='white', fontsize=10, fontweight='bold')
        ax.text(0, n - 1, 'genome', ha='left', va='bottom', color='white', fontsize=10, fontweight='bold')
        title += '\nupper triangle: cugo edges, lower triangle: genome edges'
    elif weight == 'fraction':
        title += '\ncell = fraction of the row annotation\'s occurrences with the column annotation'

    colourbar = fig.colorbar(image, ax=ax, fraction=0.04, pad=0.02)
    colourbar.set_label(weight)
    ax.set_title(title, fontsize=11)
    plt.savefig(plot_path, dpi=300, bbox_inches='tight')
    plt.close(fig)


def network_plot(edges_path: str,
                 plot_type: str,
                 output_dir: str = None,
                 nodes_path: str = None,
                 annotations: list = None,
                 top: int = 30,
                 edge_types: str = 'both',
                 weight: str = 'weight_low',
                 min_edge_count: int = 1,
                 min_weight_high: float = 0.0,
                 min_weight_low: float = 0.0,
                 svg: bool = False,
                 force: bool = False) -> list:
    """Plot a network written by `network` as an ego network or a clustered heatmap.

    ego:     the given annotations (required) and their `top` strongest partners, laid out so
             that strongly linked annotations sit close together, with all edges among them.
    heatmap: annotation x annotation weight matrix of the given annotations plus their `top`
             partners, or of the `top` highest-degree annotations, ordered by clustering.
    """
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
        if not annotations:
            raise ValueError('An ego network plot requires --annotations')
        if weight == 'fraction':
            raise ValueError("weight 'fraction' is directional and only available for heatmaps")
    _validate_filters(min_edge_count, min_weight_high, min_weight_low)

    edges = load_edges(edges_path, edge_types=edge_types, min_edge_count=min_edge_count,
                       min_weight_high=min_weight_high, min_weight_low=min_weight_low)
    # name outputs after the edge types present (an edge table may hold only one type)
    types = [t for t in types if (edges['edge_type'] == t).any()]
    edge_types = types[0] if len(types) == 1 else 'both'

    dataset = _dataset_from_edges(edges_path)
    name_parts = [dataset, plot_type]
    if annotations:
        name_parts.append(_safe_name(annotations))
    name_parts += ['_'.join(types), weight]
    stem = '_'.join(name_parts)
    extensions = ['.png', '.svg'] if svg else ['.png']
    plot_paths = [ensure_path(output_dir, stem + ext, force=force) for ext in extensions]
    matrix_path = ensure_path(output_dir, stem + '.tsv', force=force) if plot_type == 'heatmap' else None

    if plot_type == 'ego':
        if nodes_path is None:
            nodes_path = str(edges_path).replace('_network_edges.tsv', '_network_nodes.tsv')
        nodes = load_nodes(nodes_path)
        title = f"{dataset}: ego network of {', '.join(annotations)} ({weight})"
        for plot_path in plot_paths:
            plot_ego_network(edges, nodes, annotations, top, weight, title, plot_path)
    else:
        names, matrix, _ = heatmap_data(edges, annotations, top, edge_types, weight)
        title = f"{dataset}: {'/'.join(types)} {weight}, {len(names)} annotations"
        for plot_path in plot_paths:
            plot_heatmap(names, matrix, edge_types, weight, title, plot_path)
        pd.DataFrame(matrix, index=names, columns=names).to_csv(matrix_path, sep='\t', float_format='%.4f',
                                                                index_label='annotation')
        logger.info(f"Wrote heatmap matrix to {matrix_path}")

    for plot_path in plot_paths:
        logger.info(f"Wrote {plot_type} plot to {plot_path}")
    return plot_paths
