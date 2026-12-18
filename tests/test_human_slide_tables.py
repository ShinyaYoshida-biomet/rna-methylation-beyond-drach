"""Regression tests for the human presentation table on page 15."""

import unittest
from pathlib import Path

import pandas as pd

from src.human.sources import source_enrichment

REFERENCE = Path(__file__).resolve().parents[1] / "results/human_deepm6aseq"


class CellSourceTableTests(unittest.TestCase):
    def test_slide_rows_include_all_pairs_only_in_the_pooled_row(self):
        counts = pd.read_table(REFERENCE / "source_counts.tsv", index_col="source")
        actual = source_enrichment(counts).round(2)
        saved = pd.read_table(REFERENCE / "source_enrichment.tsv", index_col=0)
        pd.testing.assert_frame_equal(actual, saved)
        self.assertEqual(actual.matched_pairs.tolist(), [2227, 521, 276, 544])
        self.assertEqual(actual.positive_hits.tolist(), [176, 51, 26, 31])
        self.assertEqual(actual.matched_control_hits.tolist(), [115, 25, 11, 35])
        self.assertEqual(actual.difference_pp.tolist(), [2.74, 4.99, 5.43, -0.74])

    def test_subtract_before_rounding(self):
        counts = pd.DataFrame(
            {
                "windows": [3, 3, 3],
                "positive_hits": [2, 1, 1],
                "matched_control_hits": [1, 1, 1],
            },
            index=["A549", "CD8T", "HEK293"],
        )
        a549 = source_enrichment(counts).iloc[1].round(2)
        self.assertEqual(a549.positive_pct, 66.67)
        self.assertEqual(a549.matched_control_pct, 33.33)
        self.assertEqual(a549.difference_pp, 33.33)
