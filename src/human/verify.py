"""Check the presentation results against archived human analysis outputs."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

TABLES = [
    "all_ranks",
    "anchor_qc",
    "candidate_codes",
    "candidates",
    "coverage",
    "cutoff",
    "distance_effects",
    "exact_words",
    "first",
    "iupac",
    "matching_words",
    "peak_positions",
    "peak_summary",
    "protein_preferences",
    "protein_summary",
    "published_split",
    "pwm_words",
    "refit",
    "repeat",
    "source_counts",
    "source_enrichment",
    "source_tests",
    "top_three",
    "word_leaders",
]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def verify(out, ref):
    check(out.resolve() != ref.resolve(), "Verification requires a separate replay")
    for name, expected in [
        ("hs.tsv", "2c47a18a856d7bb4eec2a11c9eeb1cac6953a6c45492d913d09389b282e188d9"),
        (
            "anchors.tsv",
            "f252063b05ab90eefe8479961dcf8f000c7937ad0763209f428e55b86ade1d29",
        ),
    ]:
        with (out / name).open("rb") as stream:
            actual = hashlib.file_digest(stream, "sha256").hexdigest()
        check(actual == expected, f"{name} SHA-256 mismatch: {actual}")
    print("Verified published human windows and matched pairs")
    for table in TABLES:
        name = table + ".tsv"
        actual, expected = [pd.read_table(directory / name) for directory in (out, ref)]
        tol = 2e-6 if table in {"distance_effects", "cutoff"} else 1e-10
        pd.testing.assert_frame_equal(actual, expected, obj=name, atol=tol, rtol=0)
        print("Verified", name, len(actual), "rows")
    metrics, saved = [
        json.loads((directory / "cnn_metrics.json").read_text())
        for directory in (out, ref)
    ]
    check(metrics["test"] == saved["test"] == 12611, "Unexpected CNN test set")
    check(metrics["scores"].keys() == saved["scores"].keys(), "Unexpected metrics")
    for key, value in saved["scores"].items():
        np.testing.assert_allclose(
            metrics["scores"][key], value, atol=2e-6, rtol=0, err_msg=key
        )
    print("Verified CNN test metrics, AUROC", metrics["scores"]["auroc"])
    words = pd.read_table(out / "matching_words.tsv")
    exact = pd.read_table(out / "exact_words.tsv")
    subset = exact.pattern.str.fullmatch("[AGU][AGU]G[AC][AC][ACU]")
    pd.testing.assert_frame_equal(words, exact[subset].reset_index(drop=True))
    check(len(words) == 108 and (words.windows > 9).sum() == 23, "DDGMMH ranks changed")
    for name in ("training_logo", "strong_peaks", "roc", "distance"):
        for location in (out, ref / "figures"):
            with Image.open(location / (name + ".png")) as img:
                img.verify()
    print("PASS: human presentation replay matches the archived results.")


if __name__ == "__main__":
    verify(*map(Path, sys.argv[1:]))
