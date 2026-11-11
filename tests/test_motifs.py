import tempfile
from pathlib import Path
import unittest
from unittest.mock import patch
import numpy as np
import pandas as pd
from src.motifs.evaluate import score, paired_interval, read_motifs, evaluate
from src.motifs.prepare import prepare, write_full_dataset_fasta
from src.motifs.report import report_full_dataset

class MotifTests(unittest.TestCase):
    def test_full_dataset_uses_all_rows_without_heldout_intervals(self):
        sites = pd.DataFrame([
            dict(gene_id=f'g{fold}', pair_id=f'p{fold}', fold=fold,
                 sample_key=f'p{fold}|{label}', label=label,
                 sequence_101nt=('ACG' if label == 'positive' else 'UUU') + 'A' * 98)
            for fold in range(5) for label in ['positive', 'candidate_negative']])
        pwm = np.eye(4)[[0, 1, 2]]
        with patch('src.motifs.evaluate.paired_interval', side_effect=AssertionError('No held-out inference')):
            result = evaluate(sites, None, (0, 48), [('1-ACG', pwm)],
                              {'control_quantile': .95}, 42, 'upstream')
        summary, occurrences, _ = result
        self.assertEqual(len(occurrences), 10)
        self.assertEqual(summary[0]['test_pairs'], 5)
        self.assertIsNone(summary[0]['ci_low'])
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            write_full_dataset_fasta(sites, root / 'inputs', (0, 48))
            for label in ['positive', 'candidate_negative']:
                lines = (root / 'inputs' / f'train_{label}.fa').read_text().splitlines()
                self.assertEqual(len(lines), 10)
                self.assertTrue(all(len(s) == 48 for s in lines[1::2]))
            report_full_dataset(root, *result)
            saved = pd.read_csv(root / 'full_dataset/summary/motifs.tsv', sep='\t')
            self.assertIn('in_sample_positive_rate', saved)
            self.assertNotIn('ci_low', saved)
            self.assertNotIn('test_pairs', saved)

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
