import unittest
import numpy as np
import pandas as pd
from scripts.analyze_motif_followup import holm, position_tests, similarity


class FollowupTests(unittest.TestCase):
    def test_forward_alignment_and_neutral_flank(self):
        motif = np.eye(4)
        self.assertAlmostEqual(similarity(motif, motif)[0], 1.)
        extended = np.vstack([np.full((1, 4), .25), motif])
        self.assertAlmostEqual(similarity(motif, extended)[0], 1.)
        self.assertEqual(similarity(motif, extended)[1], -1)

    def test_holm_restores_input_order(self):
        np.testing.assert_allclose(holm([.04, .01, .03]), [.06, .03, .06])

    def test_equal_occurrence_different_positions_and_identical_null(self):
        rows = [dict(gene_id=f'g{i}', pair_id=f'p{i}', label=label, hit=True,
                     start_relative_to_A=(-40 if label == 'positive' else -10))
                for i in range(12) for label in ['positive', 'candidate_negative']]
        frame = pd.DataFrame(rows)
        p, _ = position_tests(frame, [-50, -25, 0], 999, 42)
        self.assertEqual(p[0], 1.)
        self.assertLess(p[1], .01)
        self.assertLess(p[2], .01)
        frame.start_relative_to_A = -40
        self.assertEqual(position_tests(frame, [-50, -25, 0], 999, 42)[0], [1., 1., 1.])


if __name__ == '__main__':
    unittest.main()
