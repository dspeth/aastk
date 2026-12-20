#!/usr/bin/env python3
"""Annotation co-occurrence networks built from CUGO units.

Nodes are annotation IDs (COG, KEGG or Pfam). Two annotations are linked when proteins
carrying them sit in the same CUGO unit of the same genome. CUGO numbers restart at 0 in
every genome, so a CUGO unit is identified by (genome_ID, cugo_number).
"""
import logging
import sqlite3
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations
from pathlib import Path

from tqdm import tqdm

from aastk.util import ensure_path
from aastk.db.schema import ANNOTATION_COLUMNS, TAXONOMY_COLUMNS

logger = logging.getLogger(__name__)

SQL_BATCH_SIZE = 900
GENOMES_PER_TASK = 50

EDGE_COLUMNS = ['source', 'target', 'cugo_count', 'genome_count', 'jaccard']
NODE_COLUMNS = ['annotation', 'degree', 'protein_count', 'cugo_count', 'genome_count']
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
        known = set(genomes)
        missing = requested - known
        if missing:
            logger.warning(f"{len(missing)} genome ID(s) from {genome_id_list} are not in genome_data "
                           f"(or excluded by the taxonomy filter) and are skipped")
        genomes = [g for g in genomes if g in requested]

    if not genomes:
        raise RuntimeError("No genomes selected; check the genome ID and taxonomy filters")
    return genomes


def _count_genome_batch(db_path: str, genome_ids: list, annotation_column: str) -> dict:
    """Count annotation co-occurrence within CUGO units for a batch of genomes (process worker)."""
    counts = {
        'edge_cugo': Counter(),
        'edge_genome': Counter(),
        'node_protein': Counter(),
        'node_cugo': Counter(),
        'node_genome': Counter(),
        'n_cugo': 0,
        'empty_genomes': 0,
    }
    # seqIDs are '<genome_ID>___<gene_callers_id>'; '`' is the character after '_', so
    # [G___, G__`) covers exactly the seqIDs of genome G as a primary-key range scan
    query = f"""
        SELECT cugo_number, {annotation_column}
        FROM protein_data
        WHERE seqID >= ? AND seqID < ?
          AND cugo_number IS NOT NULL
          AND {annotation_column} IS NOT NULL
          AND {annotation_column} != 'NA'
    """

    conn = _connect_readonly(db_path)
    try:
        for genome_id in genome_ids:
            lower = f'{genome_id}___'
            upper = f'{genome_id}__`'

            cugo_units = defaultdict(set)
            for cugo_number, annotation in conn.execute(query, (lower, upper)):
                counts['node_protein'][annotation] += 1
                cugo_units[cugo_number].add(annotation)

            if not cugo_units:
                counts['empty_genomes'] += 1
                continue

            genome_pairs = set()
            genome_nodes = set()
            for annotations in cugo_units.values():
                counts['node_cugo'].update(annotations)
                genome_nodes.update(annotations)
                # an annotation occurring twice in one CUGO unit gives no self-loop
                for pair in combinations(sorted(annotations), 2):
                    counts['edge_cugo'][pair] += 1
                    genome_pairs.add(pair)

            counts['n_cugo'] += len(cugo_units)
            counts['edge_genome'].update(genome_pairs)
            counts['node_genome'].update(genome_nodes)
    finally:
        conn.close()

    return counts


def cooccurrence(db_path: str,
                 genome_ids: list,
                 annotation_source: str = 'COG',
                 threads: int = 1) -> dict:
    """Count annotation co-occurrence in CUGO units across the given genomes.

    Returns a dict of Counters: edge_cugo / edge_genome (keyed by sorted annotation pair),
    node_protein / node_cugo / node_genome (keyed by annotation), plus n_cugo and empty_genomes.
    """
    annotation_column = f'{annotation_source}_ID'
    if annotation_column not in ANNOTATION_COLUMNS:
        raise ValueError('Invalid annotation source. Please select one of the following: COG, KEGG, Pfam')

    batches = [genome_ids[i:i + GENOMES_PER_TASK] for i in range(0, len(genome_ids), GENOMES_PER_TASK)]
    totals = None

    with ProcessPoolExecutor(max_workers=threads) as executor:
        futures = {executor.submit(_count_genome_batch, db_path, batch, annotation_column): len(batch)
                   for batch in batches}
        with tqdm(total=len(genome_ids), desc=f"Counting {annotation_source} co-occurrence", unit='genome') as bar:
            for future in as_completed(futures):
                result = future.result()
                if totals is None:
                    totals = result
                else:
                    for key, value in result.items():
                        if isinstance(value, Counter):
                            totals[key].update(value)
                        else:
                            totals[key] += value
                bar.update(futures[future])

    if totals['empty_genomes']:
        logger.warning(f"{totals['empty_genomes']} genome(s) have no {annotation_source}-annotated proteins")
    logger.info(f"Processed {len(genome_ids)} genomes, {totals['n_cugo']} CUGO units with "
                f"{annotation_source} annotation: {len(totals['node_protein'])} annotations, "
                f"{len(totals['edge_cugo'])} co-occurring annotation pairs")
    return totals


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
                  min_edge_weight: int = 1,
                  db_path: str = None,
                  force: bool = False) -> tuple:
    """Write the node and edge tables of the network as TSV.

    Edges with a cugo_count below min_edge_weight are left out; all annotations are kept as nodes,
    with their degree computed from the edges that are written.
    """
    if min_edge_weight < 1:
        raise ValueError('--min_edge_weight must be at least 1')

    edges_path = ensure_path(output_dir, f'{dataset}_network_edges.tsv', force=force)
    nodes_path = ensure_path(output_dir, f'{dataset}_network_nodes.tsv', force=force)

    edge_cugo = counts['edge_cugo']
    edge_genome = counts['edge_genome']
    node_cugo = counts['node_cugo']

    kept_edges = sorted(
        ((pair, n) for pair, n in edge_cugo.items() if n >= min_edge_weight),
        key=lambda item: (-item[1], item[0])
    )

    degree = Counter()
    with open(edges_path, 'w') as f:
        f.write('\t'.join(EDGE_COLUMNS) + '\n')
        for (source, target), n_cugo in kept_edges:
            degree[source] += 1
            degree[target] += 1
            jaccard = n_cugo / (node_cugo[source] + node_cugo[target] - n_cugo)
            f.write(f'{source}\t{target}\t{n_cugo}\t{edge_genome[(source, target)]}\t{jaccard:.4f}\n')

    definitions = _fetch_definitions(db_path, annotation_source) if db_path else {}
    node_columns = NODE_COLUMNS + (['definition'] if definitions else [])

    with open(nodes_path, 'w') as f:
        f.write('\t'.join(node_columns) + '\n')
        for annotation in sorted(counts['node_protein'], key=lambda a: (-counts['node_protein'][a], a)):
            row = [annotation, degree[annotation], counts['node_protein'][annotation],
                   node_cugo[annotation], counts['node_genome'][annotation]]
            if definitions:
                row.append(definitions.get(annotation, ''))
            f.write('\t'.join(map(str, row)) + '\n')

    logger.info(f"Wrote {len(kept_edges)} edges (cugo_count >= {min_edge_weight}) to {edges_path}")
    logger.info(f"Wrote {len(counts['node_protein'])} nodes to {nodes_path}")
    return nodes_path, edges_path


def network(db_path: str,
            annotation_source: str = 'COG',
            output_dir: str = None,
            genome_id_list: str = None,
            taxonomy_list: str = None,
            taxonomy_column: str = None,
            min_edge_weight: int = 1,
            threads: int = 1,
            force: bool = False) -> tuple:
    """Build an annotation co-occurrence network from CUGO units and write node/edge TSV tables."""
    if not Path(db_path).is_file():
        raise FileNotFoundError(f"Database not found: {db_path}")

    name_parts = [Path(db_path).name.split('.')[0]]
    for filter_path in (genome_id_list, taxonomy_list):
        if filter_path:
            name_parts.append(Path(filter_path).stem)
    name_parts.append(annotation_source)
    dataset = '_'.join(name_parts)

    # fail on existing output before the (potentially long) counting step
    for suffix in ('edges', 'nodes'):
        ensure_path(output_dir, f'{dataset}_network_{suffix}.tsv', force=force)

    logger.info("Selecting genomes...")
    genome_ids = select_genomes(db_path=db_path,
                                genome_id_list=genome_id_list,
                                taxonomy_list=taxonomy_list,
                                taxonomy_column=taxonomy_column)
    logger.info(f"Building {annotation_source} network from {len(genome_ids)} genomes")

    counts = cooccurrence(db_path=db_path,
                          genome_ids=genome_ids,
                          annotation_source=annotation_source,
                          threads=threads)

    return write_network(counts=counts,
                         output_dir=output_dir,
                         dataset=dataset,
                         annotation_source=annotation_source,
                         min_edge_weight=min_edge_weight,
                         db_path=db_path,
                         force=force)
