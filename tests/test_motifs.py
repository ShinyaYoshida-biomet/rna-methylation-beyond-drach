import tempfile
from pathlib import Path
import unittest
import numpy as np
import pandas as pd
from src.motifs.evaluate import score, paired_interval, read_motifs
from src.motifs.prepare import prepare

class MotifTests(unittest.TestCase):
    def test_rejects_gene_leakage_and_sequence_corruption(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            rows = []
            for fold in range(5):
                for label in ['positive', 'candidate_negative']:
                    sequence = ('ACGT'[fold % 4] * 47 + 'AC' + 'A' + 'AC' + 'G' * 49)[:101]
                    sequence = sequence[:48] + 'GGACT' + sequence[53:]
                    rows.append(dict(pair_id=f'p{fold}', label=label, gene_id='shared_gene',
                        chrom='chr1', strand='+', region_class='exon', drach_5mer='GGACT',
                        sequence_101nt=sequence, fold=fold, sample_key=f'p{fold}|{label}'))
            frame = pd.DataFrame(rows)
            frame.drop(columns='fold').to_csv(root / 'sites.tsv', sep='\t', index=False)
            frame.to_csv(root / 'folds.tsv', sep='\t', index=False)
            config = {'path': 'sites.tsv', 'folds': 'folds.tsv', 'expected_pairs': 5}
            with self.assertRaisesRegex(ValueError, 'Gene occurs across folds'):
                prepare(root, config, root / 'output')
            frame.loc[0, 'sequence_101nt'] = 'A' * 100
            frame.drop(columns='fold').to_csv(root / 'sites.tsv', sep='\t', index=False)
            with self.assertRaisesRegex(ValueError, 'Invalid sequence'):
                prepare(root, config, root / 'output')

    def test_forward_scanning_and_position(self):
        weights = np.full((3, 4), -4.0)
        weights[np.arange(3), [0, 1, 2]] = 2
        self.assertEqual(score('UUACGU', weights), (6.0, 2))
        self.assertLess(score('CGUUUU', weights)[0], 6)  # reverse complement is not searched

    def test_gene_cluster_interval_and_pair_alignment(self):
        frame = pd.DataFrame([
            {'gene_id': gene, 'pair_id': pair, 'label': label, 'hit': label == 'positive'}
            for gene, pair in [('g1', 'p1'), ('g1', 'p2'), ('g2', 'p3')]
            for label in ['candidate_negative', 'positive']])
        self.assertEqual(paired_interval(frame.sample(frac=1), 100, 42), (1.0, 1.0, 1.0))

    def test_meme_matrix_parser(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'streme.txt'
            path.write_text('MEME version 5\nMOTIF 1-ACG ACG\nletter-probability matrix: alength= 4 w= 3 nsites= 10\n1 0 0 0\n0 1 0 0\n0 0 1 0\n')
            motifs = read_motifs(path)
            self.assertEqual(motifs[0][0], '1-ACG')
            np.testing.assert_equal(motifs[0][1].argmax(axis=1), [0, 1, 2])

if __name__ == '__main__':
    unittest.main()
