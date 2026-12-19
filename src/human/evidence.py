"""Compute matrix overlap with strong peaks and score the consensus against CisBP-RNA."""

import argparse
import re
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from src.human.enrichment import log_odds, selected_motif
from src.human.sources import score_hits
from src.motifs.chipmunk import read_chipmunk


def peak_overlap(anchors, peak_windows, motifs, results):
    data = pd.read_table(anchors)
    peaks = pd.read_table(peak_windows)
    target = selected_motif(results)
    matrix = dict(read_chipmunk(motifs)[0])[target.motif]
    data["matrix_hit"] = score_hits(data, matrix, target.threshold)
    calibration = data.query("split == 'train' and label == 'candidate_negative'")
    flanks = "".join(
        r.seq[r.anchor + 3 : r.anchor + 23] for r in calibration.itertuples()
    )
    background = np.array([flanks.count(b) + 1 for b in "ACGT"], dtype=float)
    weights = log_odds(matrix, background)
    test = data.query("split == 'test' and label == 'positive'")
    subset = peaks.merge(test, on="pair", validate="one_to_one")
    assert len(subset) == len(peaks)
    rows = []
    for r in subset.itertuples():
        word = target.consensus.replace("U", "T")
        flank = r.seq[r.anchor + 3 : r.anchor + 23]
        starts = [m.start() + 3 for m in re.finditer("(?=" + word + ")", flank)]
        matrix_starts = []
        for start in range(len(flank) - len(word) + 1):
            indices = ["ACGT".index(b) for b in flank[start : start + len(word)]]
            if weights[np.arange(len(word)), indices].sum() >= target.threshold:
                matrix_starts.append(start + 3)
        assert bool(matrix_starts) == bool(r.matrix_hit)
        matrix_overlap = any(
            p <= r.peak_offset + 3 and p + len(word) - 1 >= r.peak_offset
            for p in matrix_starts
        )
        overlaps = any(
            pos <= r.peak_offset + 3 and pos + len(word) - 1 >= r.peak_offset
            for pos in starts
        )
        rows.append(
            (
                r.pair,
                int(r.matrix_hit),
                word in r.seq,
                bool(starts),
                overlaps,
                matrix_overlap,
                r.other_in_101,
            )
        )
    cols = [
        "pair",
        "matrix_hit_in_flank",
        "exact_anywhere",
        "exact_in_flank",
        "peak_overlaps_exact_in_flank",
        "peak_overlaps_matrix_in_flank",
        "second_DRACH",
    ]
    frame = pd.DataFrame(rows, columns=cols)
    frame.to_csv("peak_windows.tsv", sep="\t", index=False)
    frame.iloc[:, 1:].sum().rename("windows").to_frame().assign(
        total=len(frame)
    ).to_csv("peak_summary.tsv", sep="\t")


def protein_scores(meme, annotation, words):
    """Yield each protein's median score vector in the supplied word order."""
    length = words.shape[1]
    columns = np.arange(length)
    metadata = pd.read_table(annotation).set_index("RBP_motif_ID")
    scores = {}
    for entry in re.split(r"(?m)^MOTIF ", meme.read_text())[1:]:
        header, spec, *body = entry.splitlines()
        ident, protein = header.split()[:2]
        width = int(re.search(r"\bw=\s*(\d+)", spec)[1])
        if width < length:
            continue
        assert metadata.loc[ident, "RBP_name"] == protein
        pwm = np.array([row.split() for row in body[:width]], dtype=float)
        weights = np.log2(np.maximum(pwm / pwm.sum(axis=1, keepdims=True), 1e-8) / 0.25)
        scores[(protein, ident)] = np.max(
            [
                weights[start + columns, words].sum(axis=1)
                for start in range(width - length + 1)
            ],
            axis=0,
        )
    for protein, matrices in pd.DataFrame(scores).T.groupby(level=0):
        values = matrices.median(axis=0).to_numpy()
        ids = matrices.index.get_level_values(1)
        pmids = ",".join(sorted(set(metadata.loc[ids, "Reference"].astype(str))))
        yield protein, len(ids), values, pmids


def protein_screen(results, meme, annotation):
    word = selected_motif(results).consensus
    bases = "ACGU"
    words = np.array(list(product(range(4), repeat=len(word))))
    index = np.flatnonzero((words == [bases.index(b) for b in word]).all(axis=1)).item()
    records = []
    for protein, count, values, pmids in protein_scores(meme, annotation, words):
        records.append(
            (
                protein,
                count,
                values[index],
                1 + int((values > values[index] + 1e-10).sum()),
                pmids,
            )
        )
    pd.DataFrame(
        records,
        columns=[
            "protein",
            "matrix_count",
            "median_log_odds_bits",
            "word_rank_of_4096",
            "reference_PMIDs",
        ],
    ).sort_values(["median_log_odds_bits", "protein"], ascending=[False, True]).to_csv(
        "protein_preferences.tsv", sep="\t", index=False
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["peak", "proteins"])
    parser.add_argument("inputs", nargs="+", type=Path)
    args = parser.parse_args()
    {"peak": peak_overlap, "proteins": protein_screen}[args.mode](*args.inputs)
