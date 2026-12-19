"""Rank human RBPs for every six-mer accepted by the original downstream PWM."""

import argparse
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from src.human.enrichment import log_odds, read_chipmunk, selected_motif
from src.human.evidence import protein_scores


def save(frame, name):
    frame.to_csv(name + ".tsv", sep="\t", index=False)


def accepted_words(anchors, results, raw, words):
    fit = selected_motif(results)
    motif = dict(read_chipmunk(raw)[0])[fit.motif]
    data = pd.read_table(anchors)
    flanks = pd.Series([r.seq[r.anchor + 3 : r.anchor + 23] for r in data.itertuples()])
    training = flanks[(data.split == "train") & (data.label == "candidate_negative")]
    assert len(training) == 8989 and flanks.str.fullmatch("[ACGT]{20}").all()
    bases = "".join(training)
    weights = log_odds(motif, np.array([bases.count(b) + 1 for b in "ACGT"]))
    cols = np.arange(6)
    names = np.array(["".join("ACGU"[i] for i in w) for w in words])
    pwm = weights[cols, words].sum(axis=1)
    accepted = np.flatnonzero(pwm >= fit.threshold)
    assert len(accepted) == 11 and "UUGACA" in names[accepted]
    queries = pd.DataFrame(
        {
            "word": names[accepted],
            "pwm_bits": pwm[accepted],
            "cutoff_bits": fit.threshold,
        }
    )
    for label, col, expected in [
        ("positive", "positive_windows", 176),
        ("candidate_negative", "control_windows", 115),
    ]:
        selected = flanks[(data.split == "test") & (data.label == label)].str.replace(
            "T", "U"
        )
        hits = pd.DataFrame(
            {w: selected.str.contains(w, regex=False) for w in queries.word}
        )
        assert len(selected) == 2227 and hits.any(axis=1).sum() == expected
        queries[col] = hits.sum().to_numpy()
    save(queries.sort_values("pwm_bits", ascending=False), "pwm_words")

    return {i: names[i] for i in accepted}


def screen(meme, annotation, words, accepted):
    records = []
    for protein, count, medians, _ in protein_scores(meme, annotation, words):
        for i in accepted:
            rank = 1 + np.count_nonzero(medians > medians[i] + 1e-10)
            records.append((accepted[i], protein, count, medians[i], rank))
    out = pd.DataFrame(
        records,
        columns=[
            "word",
            "protein",
            "matrix_count",
            "median_log_odds_bits",
            "word_rank_of_4096",
        ],
    )
    assert out.protein.nunique() == 224 and np.isfinite(out.median_log_odds_bits).all()
    out["protein_rank"] = (
        out.groupby("word")
        .median_log_odds_bits.rank(ascending=False, method="min")
        .astype(int)
    )
    out = out.sort_values(["word", "protein_rank", "protein"])
    save(out, "all_ranks")
    save(out[out.protein_rank <= 3], "top_three")
    return out


def compare(frame, original):
    old = pd.read_table(original).set_index("protein").sort_index()
    current = frame[frame.word == "UGGCCA"].set_index("protein").sort_index()
    pd.testing.assert_frame_equal(
        current[old.columns.drop("reference_PMIDs")],
        old.drop(columns="reference_PMIDs"),
        atol=1e-10,
        rtol=0,
    )
    assert frame.groupby("word").size().eq(224).all() and len(frame) == 2464
    assert not frame.duplicated(["word", "protein"]).any()
    return summarize(frame, current.protein_rank)


def summarize(frame, consensus_rank):
    summary = frame.groupby("protein").agg(
        median_rank=("protein_rank", "median"),
        best_rank=("protein_rank", "min"),
        worst_rank=("protein_rank", "max"),
        first=("protein_rank", lambda x: (x == 1).sum()),
        top_three=("protein_rank", lambda x: (x <= 3).sum()),
        top_ten=("protein_rank", lambda x: (x <= 10).sum()),
        positive_scores=("median_log_odds_bits", lambda x: (x > 0).sum()),
        median_bits=("median_log_odds_bits", "median"),
    )
    summary["median_rank_other_ten"] = (
        frame[frame.word != "UGGCCA"].groupby("protein").protein_rank.median()
    )
    summary["consensus_rank"] = consensus_rank
    summary = summary.reset_index().sort_values(["median_rank", "protein"])
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("anchors", "results", "raw", "meme", "annotation", "consensus"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    words = np.array(list(product(range(4), repeat=6)))
    accepted = accepted_words(args.anchors, args.results, args.raw, words)
    frame = screen(args.meme, args.annotation, words, accepted)
    save(compare(frame, args.consensus), "protein_summary")
    per_word = frame[frame.protein_rank == 1][
        ["word", "protein", "median_log_odds_bits"]
    ]
    rbmy = frame[frame.protein.str.startswith("RBMY")].pivot(
        index="word", columns="protein", values="protein_rank"
    )
    save(per_word.merge(rbmy.add_suffix("_rank"), on="word"), "word_leaders")
