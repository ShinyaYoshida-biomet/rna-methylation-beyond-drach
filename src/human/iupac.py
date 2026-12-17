"""Describe both human-only ChIPMunk fits using 95% per-position IUPAC coverage."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from src.human.enrichment import selected_motif
from src.motifs.chipmunk import read_chipmunk


def main(paths):
    codes = dict(
        zip(
            [
                "A",
                "C",
                "G",
                "U",
                "AG",
                "CU",
                "CG",
                "AU",
                "GU",
                "AC",
                "CGU",
                "AGU",
                "ACU",
                "ACG",
                "ACGU",
            ],
            "ACGURYSWKMBDHVN",
            strict=False,
        )
    )
    summaries, candidates = [], []
    for fit, matrix_file, tests_file in [("first", *paths[:2]), ("repeat", *paths[2:])]:
        target = selected_motif(tests_file)
        matrix = dict(read_chipmunk(matrix_file)[0])[target.motif]
        for pos, probs in enumerate(matrix, 1):
            order = np.argsort(-probs, kind="stable")
            end = np.searchsorted(np.cumsum(probs[order]), 0.95) + 1
            keep = order[:end]
            letters = "".join("ACGU"[i] for i in keep)
            summaries.append(
                (fit, pos, letters, probs[keep].sum(), codes["".join(sorted(letters))])
            )
        tests = pd.read_table(tests_file).query("analysis == 'original'").copy()
        tests["fit"] = fit
        tests["positive_windows"] = (tests.positive * tests.pairs).round().astype(int)
        tests["control_windows"] = (tests.control * tests.pairs).round().astype(int)
        candidates.append(
            tests[
                [
                    "fit",
                    "side",
                    "motif",
                    "consensus",
                    "pairs",
                    "positive_windows",
                    "control_windows",
                    "p",
                    "holm",
                ]
            ]
        )
    pd.DataFrame(
        summaries, columns=["fit", "position", "bases", "coverage", "iupac"]
    ).to_csv("iupac.tsv", sep="\t", index=False)
    pd.concat(candidates).to_csv("candidates.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main(list(map(Path, sys.argv[1:])))
