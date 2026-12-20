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
import sqlite3
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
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


def write_network(counts: dict,
                  output_dir: str,
                  dataset: str,
                  annotation_source: str = 'COG',
                  edge_types: str = 'both',
                  min_edge_count: int = 1,
                  min_weight_high: float = 0.0,
                  min_weight_low: float = 0.0,
                  db_path: str = None,
                  force: bool = False) -> tuple:
    """Write the node and edge tables of the network as TSV.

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
                         db_path=db_path,
                         force=force)
