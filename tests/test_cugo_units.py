"""Regression tests for genome selection, module instances and unit export. Run: python -m unittest"""
import logging
import tempfile
import unittest
from collections import Counter
from pathlib import Path

import pandas as pd

from aastk import cugo_units as cu
from aastk.db.setup import setup_database
from aastk.network import _partition_filters, select_genomes, write_network
from aastk.util import compress_sequence

MEMBERS = ['COG0001', 'COG0002', 'COG0003']


class DatabaseTest(unittest.TestCase):
    """Gives every test an empty database in a temporary directory."""

    def setUp(self):
        logging.disable(logging.CRITICAL)
        self.addCleanup(logging.disable, logging.NOTSET)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        self.db = str(self.dir / 'test.db')
        self.conn = setup_database(self.db)
        self.addCleanup(self.conn.close)

    def add_genome(self, genome_id: str):
        """Add a genome with one contig, on which the MEMBERS are neighbouring genes."""
        self.conn.executemany(
            "INSERT INTO protein_data (seqID, parent_ID, aa_length, strand, COG_ID, cugo_number, protein_seq) "
            "VALUES (?, ?, 100, '+', ?, 1, ?)",
            [(f'{genome_id}___{i}', f'{genome_id}_c1', cog, compress_sequence('MKV'))
             for i, cog in enumerate(MEMBERS, 1)])
        self.conn.commit()

    def add_metadata(self, genome_id: str, phylum: str = None):
        self.conn.execute("INSERT INTO genome_data (genome_ID, phylum) VALUES (?, ?)", (genome_id, phylum))
        self.conn.commit()

    def write(self, name: str, text: str) -> str:
        path = self.dir / name
        path.write_text(text)
        return str(path)


class SelectGenomesTest(DatabaseTest):
    def test_without_metadata(self):
        for genome_id in ('G1', 'G10', 'G1_2', 'G2'):
            self.add_genome(genome_id)
        self.assertEqual(sorted(select_genomes(self.db)), ['G1', 'G10', 'G1_2', 'G2'])

    def test_partial_metadata(self):
        self.add_genome('G1')
        self.add_genome('G2')
        self.add_metadata('G2')
        self.assertEqual(select_genomes(self.db), ['G1', 'G2'])

    def test_genome_list(self):
        self.add_genome('G1')
        self.add_genome('G2')
        self.add_metadata('G2')
        genome_list = self.write('genomes.txt', 'G1\nabsent\n')
        self.assertEqual(select_genomes(self.db, genome_id_list=genome_list), ['G1'])

    def test_taxonomy_needs_metadata(self):
        for genome_id in ('G1', 'G2', 'G3'):
            self.add_genome(genome_id)
        self.add_metadata('G2', phylum='P')
        self.add_metadata('G3', phylum='Q')
        taxa = self.write('taxa.txt', 'P\n')
        self.assertEqual(select_genomes(self.db, taxonomy_list=taxa, taxonomy_column='phylum'), ['G2'])

    def test_unusual_seqids_are_skipped(self):
        self.add_genome('G1')
        self.conn.execute("INSERT INTO protein_data (seqID) VALUES ('A'), ('Z')")
        self.conn.commit()
        self.assertEqual(select_genomes(self.db), ['G1'])

    def test_empty_database(self):
        with self.assertRaises(RuntimeError):
            select_genomes(self.db)


class CugoUnitsTest(DatabaseTest):
    def run_units(self, n_genomes: int, incomplete: bool = False) -> tuple:
        """Run cugo_units with export on n_genomes genomes; returns (unit gene table, FASTA files)."""
        for i in range(n_genomes):
            self.add_genome(f'G{i}')
            self.add_metadata(f'G{i}')
            if incomplete:   # as added by the TMHMM import for a protein that is not in the anvi'o data
                self.conn.execute("INSERT INTO protein_data (seqID, no_tmh) VALUES (?, 2)", (f'G{i}___4',))
        self.conn.commit()
        nodes = self.write('nodes.tsv', 'annotation\tmodule\n' + ''.join(f'{m}\t1\n' for m in MEMBERS))
        paths = cu.cugo_units(self.db, cog_nodes=nodes, output_dir=str(self.dir / 'out'), export=True)
        genes = pd.read_csv(paths[cu.UNIT_TABLES.index('unit_genes')], sep='\t')
        return genes, list((self.dir / 'out').rglob('*.faa'))

    def test_units_are_exported(self):
        genes, files = self.run_units(8)
        self.assertEqual(len(genes), 24)
        self.assertEqual(len(files), 3)
        for path in files:
            self.assertEqual(path.read_text().count('>'), 8)

    def test_proteins_without_contig_are_left_out(self):
        genes, files = self.run_units(8, incomplete=True)
        self.assertEqual(len(genes), 24)
        self.assertEqual(len(files), 3)

    def test_export_without_units(self):
        genes, files = self.run_units(2)   # too few instances to define units
        self.assertEqual(len(genes), 0)
        self.assertEqual(files, [])

    def test_units_split_over_chunks(self):
        path = self.write('x_unit_genes.tsv', 'unit\tseqID\tunit_position\n'
                          'U1\ta\t1\nU1\tb\tinsert\nU1\tc\t2\nU2\td\t1\nU2\te\t2\n')
        original, cu.SPLIT_CHUNK_ROWS = cu.SPLIT_CHUNK_ROWS, 2
        self.addCleanup(setattr, cu, 'SPLIT_CHUNK_ROWS', original)
        members = [(unit, group['seqID'].tolist()) for unit, group in cu._unit_members(path)]
        self.assertEqual(members, [('U1', ['a', 'c']), ('U2', ['d', 'e'])])


class PartitionWeightTest(DatabaseTest):
    # A occurs in 10 CUGO units, B in 40; they share 6, so weight_high is 0.6 and weight_low 0.15
    COUNTS = {'node_protein': Counter(A=10, B=40), 'node_cugo': Counter(A=10, B=40),
              'node_genome': Counter(A=10, B=40), 'cugo_directed': Counter({('A', 'B'): 6, ('B', 'A'): 6}),
              'cugo_pair_genomes': Counter({('A', 'B'): 6})}

    def n_modules(self, **options) -> int:
        nodes_path, _ = write_network(self.COUNTS, str(self.dir), 'x', edge_types='cugo', partition=True,
                                      force=True, **options)
        return pd.read_csv(nodes_path, sep='\t')['module'].nunique()

    def test_network_modules(self):
        self.assertEqual(self.n_modules(), 0)   # below the default minimum weight_low
        self.assertEqual(self.n_modules(partition_min_weight_low=0.1), 1)
        self.assertEqual(self.n_modules(partition_min_weight_low=0.1, partition_min_weight_high=0.7), 0)

    def test_thresholds_follow_edge_filters(self):
        self.assertEqual(_partition_filters(True, ['cugo'], 1, 0.0, 0.0, None, None, None), (5, 0.3, 0.5))
        self.assertEqual(_partition_filters(True, ['cugo'], 8, 0.4, 0.6, None, None, None), (8, 0.4, 0.6))
        self.assertEqual(_partition_filters(True, ['cugo'], 8, 0.4, 0.6, 1, 0.0, 0.2), (1, 0.0, 0.2))
        with self.assertRaises(ValueError):
            _partition_filters(False, ['cugo'], 1, 0.0, 0.0, None, None, 0.5)

    def test_unit_groups(self):
        # B is in all 20 instances, A only in 8 of them
        rows = [(i, token, position, '>') for i in range(20) for position, token in enumerate('AB')
                if token == 'B' or i < 8]
        members = pd.DataFrame(rows, columns=['instance', 'token', 'position', 'relative_strand'])
        self.assertEqual(cu._unit_partition(members, 0.5), {})
        self.assertEqual(set(cu._unit_partition(members, 0.5, 0.9)), {'A', 'B'})


if __name__ == '__main__':
    unittest.main()
