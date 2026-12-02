"""Compare held-out motif occurrence across the four prespecified flank bands."""

import argparse
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from scripts.analyze_motif_followup import holm, similarity


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summaries", nargs=2, type=Path)
    parser.add_argument("--occurrences", nargs=2, required=True, type=Path)
    parser.add_argument("--matrices", nargs=2, required=True, type=Path)
    args = parser.parse_args()
    summary = pd.concat([pd.read_csv(p, sep="\t") for p in args.summaries], ignore_index=True)
    occurrences = pd.concat([pd.read_csv(p, sep="\t") for p in args.occurrences], ignore_index=True)
    matrices = pd.concat([pd.read_csv(p, sep="\t") for p in args.matrices], ignore_index=True)
    keys = ["view", "fold", "motif"]
    p_values = []
    all_pair_indices = {}
    for (view, fold, motif), frame in occurrences.groupby(keys, sort=True):
        paired = frame.pivot(index=["gene_id", "pair_id"], columns="label", values="hit").sort_index()
        if paired.isna().any().any():
            raise ValueError("A held-out pair is incomplete.")
        if fold not in all_pair_indices:
            all_pair_indices[fold] = paired.index
        elif not paired.index.equals(all_pair_indices[fold]):
            raise ValueError(f"Held-out pairs differ for {view}, fold {fold}, {motif}.")
        differences = paired.positive.astype(int) - paired.candidate_negative.astype(int)
        gene_delta = differences.groupby(level="gene_id").sum().to_numpy()
        rng = np.random.default_rng(42 + fold)
        # Swapping labels together in a gene preserves the matched structure.
        signs = rng.integers(0, 2, size=(9999, len(gene_delta)), dtype=np.int8)
        null = (2 * signs - 1).astype(np.float32) @ gene_delta.astype(np.float32)
        observed = abs(gene_delta.sum())
        p = (1 + np.count_nonzero(np.abs(null) >= observed)) / 10000
        p_values.append({"view": view, "fold": fold, "motif": motif, "p_value": p})
    tests = pd.DataFrame(p_values)
    tests["holm_p"] = holm(tests.p_value.to_numpy())
    result = summary.merge(tests, on=keys, validate="one_to_one")
    if len(result) != len(summary) or len(result) != len(tests):
        raise ValueError("Mismatch between motifs and occurrence tests.")
    result.sort_values(["holm_p", "p_value", *keys]).to_csv("motif_comparison.tsv", sep="\t", index=False)

    matrix_rows = []
    for band, frame in matrices.groupby("view"):
        items = [(key, data.sort_values("position")[list("ACGU")].to_numpy())
                 for key, data in frame.groupby(["fold", "motif"])]
        for ((fold_a, motif_a), a), ((fold_b, motif_b), b) in combinations(items, 2):
            if fold_a == fold_b:
                continue
            score, shift, overlap = similarity(a, b)
            matrix_rows.append({"view": band, "fold_a": fold_a, "motif_a": motif_a, "fold_b": fold_b,
                                "motif_b": motif_b, "similarity": score, "shift": shift, "overlap": overlap})
    pd.DataFrame(matrix_rows).to_csv("matrix_similarity.tsv", sep="\t", index=False)
    labels = ["inner_upstream", "outer_upstream", "inner_downstream", "outer_downstream"]
    fig, axes = plt.subplots(2, 2, figsize=(9, 6), sharey=True, layout="constrained")
    for ax, label in zip(axes.flat, labels, strict=True):
        data = result[result.view == label]
        significant = data.holm_p < 0.05
        ax.scatter(100 * data.paired_rate_difference, -np.log10(data.p_value),
                   color=np.where(significant, "#b64242", "#147b83"), s=19)
        ax.axvline(0, color="#64748b", lw=1)
        ax.set(title=f"{label.replace('_', ' ').title()} · {significant.sum()}/{len(data)} pass Holm",
               xlabel="Positive minus control hit rate (percentage points)", ylabel="−log₁₀ raw p")
    fig.suptitle("Held-out occurrence across four DRACH flanks")
    fig.savefig("motif_summary.png", dpi=160)
    print(result.groupby("view").agg(tests=("motif", "size"), smallest_raw_p=("p_value", "min"),
                                       smallest_holm_p=("holm_p", "min")).to_string())


if __name__ == "__main__":
    main()
