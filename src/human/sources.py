"""Compare motif-hit rates across human test loci linked to source-study site calls."""

import argparse
import csv
import gzip
import re
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import f, t

from scripts.analyze_motif_followup import holm
from src.human.enrichment import log_odds, selected_motif
from src.motifs.chipmunk import read_chipmunk

SOURCES = {"GSE71154": {"A549", "CD8T"}, "GSE63753": {"HEK293"}}
GROUPS = ["A549", "CD8T", "HEK293"]


def site_key(row):
    chrom, left, right, strand = re.fullmatch(
        r"([^:]+):(\d+)-(\d+)\(([+-])\)", row.header.split("::")[-1]
    ).groups()
    assert int(right) - int(left) == len(row.seq) == 101
    position = int(left) + row.anchor + 1 if strand == "+" else int(right) - row.anchor
    return "chr" + chrom, position, strand


def source_calls(atlas, targets):
    calls = defaultdict(set)
    genes = defaultdict(set)
    with gzip.open(atlas, "rt") as stream:
        for r in csv.DictReader(stream, delimiter="\t"):
            key = (r["seqnames"], int(r["start"]), r["strand"])
            if key not in targets or r["width"] != "1":
                continue
            context = r["SeqCont"][28:73]
            for obs in r["GSE_tech_species_cellLine_treatment_C_count_Coverage"].split(
                "|"
            ):
                accession, _, _, cell, *_ = obs.split(";")
                if cell in SOURCES.get(accession, set()):
                    calls[key, context].add(cell)
                    if r["Ensembl_ID"]:
                        genes[key, context].update(r["Ensembl_ID"].split(";"))
    return calls, genes


def score_hits(anchors, matrix, threshold):
    flanks = [r.seq[r.anchor + 3 : r.anchor + 23] for r in anchors.itertuples()]
    bases = np.array([["ACGT".index(b) for b in seq] for seq in flanks])
    calibration = (anchors.split == "train") & (anchors.label == "candidate_negative")
    counts = np.bincount(bases[calibration].ravel(), minlength=4) + 1
    weights = log_odds(matrix, counts)
    words = np.lib.stride_tricks.sliding_window_view(bases, len(matrix), axis=1)
    maxima = weights[np.arange(len(matrix)), words].sum(axis=2).max(1)
    assert (
        abs(np.quantile(maxima[calibration], 0.95, method="higher") - threshold) < 1e-10
    )
    return (maxima >= threshold).astype(int)


def cluster_ids(positive, control):
    # Link test pairs sharing a mapped gene, transcript, original pair ID or exact sequence.
    parent = {i: i for i in positive.index}

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    seen = {}
    for i, row in positive.iterrows():
        tokens = [("gene", g) for g in row.genes.split(";") if g]
        tokens.append(("transcript", row.header.split(";")[2]))
        for rec in (row, control.loc[i]):
            tokens.extend([("source_pair", rec.source_pair), ("sequence", rec.seq)])
        for token in tokens:
            if token in seen:
                parent[root(i)] = root(seen[token])
            else:
                seen[token] = i
    return [root(i) for i in positive.index]


def source_tests(frame):
    results = []
    x = (frame.source.to_numpy()[:, None] == np.array(GROUPS)).astype(float)
    inv = np.linalg.inv(x.T @ x)
    ids = frame.cluster.to_numpy()
    clusters = np.unique(ids)
    correction = (
        len(clusters)
        / (len(clusters) - 1)
        * (len(frame) - 1)
        / (len(frame) - len(GROUPS))
    )
    for outcome in ("hit", "paired_excess"):
        y = frame[outcome].to_numpy()
        means = inv @ x.T @ y
        scores = x * (y - x @ means)[:, None]
        blocks = pd.DataFrame(scores).groupby(ids).sum().to_numpy()
        cov = correction * inv @ (blocks.T @ blocks) @ inv
        contrasts = np.array([[1, -1, 0], [1, 0, -1]])
        delta = contrasts @ means
        stat = delta @ np.linalg.solve(contrasts @ cov @ contrasts.T, delta) / 2
        df = len(clusters) - 1
        results.append(
            {
                "outcome": outcome,
                "comparison": "overall",
                "p": f.sf(stat, 2, df),
                "clusters": len(clusters),
            }
        )
        for i, j in combinations(range(3), 2):
            c = np.eye(3)[i] - np.eye(3)[j]
            value = c @ means
            se = np.sqrt(c @ cov @ c)
            margin = t.ppf(0.975, df) * se
            results.append(
                {
                    "outcome": outcome,
                    "comparison": f"{GROUPS[i]} minus {GROUPS[j]}",
                    "difference": value,
                    "low": value - margin,
                    "high": value + margin,
                    "p": 2 * t.sf(abs(value / se), df),
                    "clusters": len(clusters),
                }
            )
    table = pd.DataFrame(results)
    for indices in table.groupby(table.comparison.eq("overall")).groups.values():
        table.loc[indices, "holm_p"] = holm(table.loc[indices, "p"].to_numpy())
    return table


def source_enrichment(summary):
    """Report PDF page 15 using the source linked to the positive in each pair."""
    labels = {
        "A549": "A549 lung cancer cells only",
        "CD8T": "CD8+ T cells only",
        "HEK293": "HEK293 embryonic kidney–derived cells only",
    }
    # Include multi-source and unassigned pairs in the pooled row only.
    counts = summary[["windows", "positive_hits", "matched_control_hits"]]
    rows = pd.concat(
        [
            counts.sum().to_frame("All human test pairs").T,
            counts.loc[GROUPS].rename(index=labels),
        ]
    )
    rows = rows.rename(columns={"windows": "matched_pairs"})
    n = rows.matched_pairs
    rows["positive_pct"] = 100 * rows.positive_hits / n
    rows["matched_control_pct"] = 100 * rows.matched_control_hits / n
    rows["difference_pp"] = 100 * (rows.positive_hits - rows.matched_control_hits) / n
    return rows.rename_axis("source_of_positive_site")[
        [
            "matched_pairs",
            "positive_hits",
            "positive_pct",
            "matched_control_hits",
            "matched_control_pct",
            "difference_pp",
        ]
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("anchors", "atlas", "motifs", "enrichment"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    data = pd.read_table(args.anchors)
    item = selected_motif(args.enrichment)
    mat = dict(read_chipmunk(args.motifs)[0])[item.motif]
    data["hit"] = score_hits(data, mat, item.threshold)
    groups = data.query("split=='test'").set_index("pair").groupby("label")
    pos = groups.get_group("positive").copy().sort_index()
    neg = groups.get_group("candidate_negative").sort_index()
    assert pos.index.is_unique and pos.index.equals(neg.index) and len(pos) == 2227
    assert pos.hit.sum() == round(item.positive * len(pos)) and neg.hit.sum() == round(
        item.control * len(neg)
    )
    keys = [site_key(r) for r in pos.itertuples()]
    calls, genes = source_calls(args.atlas, set(keys))
    lookup = [
        (key, r.seq[r.anchor - 22 : r.anchor + 23])
        for key, r in zip(keys, pos.itertuples(), strict=False)
    ]
    pos["source"] = ["+".join(sorted(calls[k])) or "Unassigned" for k in lookup]
    pos["genes"] = [";".join(sorted(genes[k])) for k in lookup]
    pos["control_hit"] = neg.hit
    pos["paired_excess"] = pos.hit - neg.hit
    pos["cluster"] = cluster_ids(pos, neg)
    pos[["source", "genes", "header", "hit", "control_hit", "cluster"]].to_csv(
        "linked_windows.tsv", sep="\t"
    )
    summary = pos.groupby("source").agg(
        windows=("hit", "size"),
        positive_hits=("hit", "sum"),
        matched_control_hits=("control_hit", "sum"),
        clusters=("cluster", "nunique"),
    )
    summary.to_csv("source_counts.tsv", sep="\t")
    exclusive = pos[pos.source.isin(GROUPS)]
    if (
        set(exclusive.source) == set(GROUPS)
        and exclusive.groupby("source").cluster.nunique().min() >= 10
    ):
        source_enrichment(summary).to_csv(
            "source_enrichment.tsv", sep="\t", float_format="%.2f"
        )
        source_tests(exclusive).to_csv("source_tests.tsv", sep="\t", index=False)
    else:
        pd.DataFrame([{"comparison": "insufficient source-linked groups"}]).to_csv(
            "source_tests.tsv", sep="\t", index=False
        )
    print(summary.to_string())


if __name__ == "__main__":
    main()
