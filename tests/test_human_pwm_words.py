"""Check the manuscript protein table against the archived per-word scores."""

import unittest
from pathlib import Path

import pandas as pd

from src.human.pwm_words import compare

REFERENCE = Path(__file__).resolve().parents[1] / "results/human_deepm6aseq"


class ProteinRankingTests(unittest.TestCase):
    def test_accepted_words_and_consensus(self):
        words = pd.read_table(REFERENCE / "pwm_words.tsv")
        ranks = pd.read_table(REFERENCE / "all_ranks.tsv")
        self.assertEqual(words.word.nunique(), 11)
        self.assertEqual(set(words.word), set(ranks.word))
        self.assertTrue(words.word.str.fullmatch("[AGU][AGU]G[AC][AC][ACU]").all())
        self.assertTrue((words.pwm_bits >= words.cutoff_bits).all())
        self.assertEqual(
            words.loc[words.pwm_bits == words.cutoff_bits, "word"].tolist(), ["UUGACA"]
        )
        summary = compare(ranks, REFERENCE / "protein_preferences.tsv")
        saved = pd.read_table(REFERENCE / "protein_summary.tsv")
        pd.testing.assert_frame_equal(
            summary.reset_index(drop=True), saved, atol=1e-10, rtol=0
        )

    def test_manuscript_includes_both_entries_at_ten(self):
        summary = pd.read_table(REFERENCE / "protein_summary.tsv")
        selected = summary.loc[summary.median_rank <= 10]
        self.assertEqual(len(selected), 9)
        self.assertEqual(
            set(selected.loc[selected.median_rank == 10, "protein"]),
            {"RBMY1J", "RC3H2"},
        )
        self.assertEqual(selected.iloc[0].protein, "RBMY1F")
        self.assertEqual(selected.iloc[0].median_rank, 4)
        self.assertEqual(selected.iloc[0].top_ten, 9)
