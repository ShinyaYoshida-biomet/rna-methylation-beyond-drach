"""Check the simulated paired test, Holm decisions and published power table."""

import csv
import itertools
import unittest
from pathlib import Path

import numpy as np

from scripts.analyze_motif_followup import holm
from src.human.motif_power import holm_rejections, tail

ROOT = Path(__file__).resolve().parents[1]


class MotifPowerTests(unittest.TestCase):
    def test_sign_flip_tail_matches_enumeration(self):
        for differences in ([0, 0], [0, 2, 1, 1], [2, -3, -1, 1], [1, 1, -1, 2, 3, 1]):
            observed = abs(sum(differences))
            signs = itertools.product([-1, 1], repeat=len(differences))
            exact = np.mean([abs(np.dot(differences, s)) >= observed for s in signs])
            magnitudes = list(map(abs, differences))
            hist = tuple(magnitudes.count(j) for j in range(1, 4))
            self.assertAlmostEqual(tail(hist, observed), exact)

    def test_holm_matches_original_including_ties_and_early_stopping(self):
        trials = np.array(
            [
                [0.02, 0.001, 0.04],
                [0.03, 0.001, 0.04],
                [0.01, 0.01, 0.05],
                [0.2, 0.3, 0.4],
            ]
        )
        expected = np.array([holm(p) <= 0.05 for p in trials])
        np.testing.assert_array_equal(holm_rejections(trials), expected)

    def test_methods_rows_match_tsv(self):
        doc = (ROOT / "docs/methods/chipmunk_motif_enrichment.md").read_text()
        with (ROOT / "results/human_deepm6aseq/power_summary.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(len(rows), 24)
        selected = [
            r for r in rows if r["positive_pct"] == "8" and r["control_pct"] == "5"
        ]
        self.assertEqual([int(r["candidates"]) for r in selected], [10, 20, 40, 100])
        for r in selected:
            count = int(r["detections"])
            pct = 100 * count / int(r["simulations"])
            self.assertAlmostEqual(pct, float(r["estimate_pct"]))
            self.assertIn(
                f"| {r['per_flank']} | {r['candidates']} | {count:,} | {pct:.1f}% |",
                doc.replace("**", ""),
            )
