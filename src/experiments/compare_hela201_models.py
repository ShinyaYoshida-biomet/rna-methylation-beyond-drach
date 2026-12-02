"""Compare saved model predictions for the HeLa window experiment."""

import argparse
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score, log_loss, brier_score_loss


METRICS = {
    "average_precision": average_precision_score, "auroc": roc_auc_score,
    "log_loss": log_loss, "brier_score": brier_score_loss,
}
COMPARISONS = [
    ("Extra sequence (logistic)", ("seq201", "logistic"), ("seq101", "logistic")),
    ("Extra sequence (CNN)", ("seq201", "cnn"), ("seq101", "cnn")),
    ("Pairing at 101 nt", ("joint101", "cnn"), ("seq101", "cnn")),
    ("Wider folding context", ("jointcrop", "cnn"), ("joint101", "cnn")),
    ("Full map versus crop", ("jointfull", "cnn"), ("jointcrop", "cnn")),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("predictions", type=Path, nargs=5)
    parser.add_argument("--fold-metrics", type=Path, nargs=5, required=True)
    args = parser.parse_args()
    predictions = pd.concat([pd.read_csv(path, sep="\t") for path in args.predictions], ignore_index=True)
    fold_metrics = pd.concat([pd.read_csv(path, sep="\t").assign(arm=arm) for path, arm in zip(
        args.fold_metrics, ("seq101", "seq201", "joint101", "jointcrop", "jointfull"), strict=True
    )], ignore_index=True)
    keys = ["sample_key", "pair_id", "gene_id", "label", "fold", "y"]
    inputs = {}
    reference = None
    for identity, frame in predictions.groupby(["arm", "model"]):
        frame = frame.sort_values("sample_key").reset_index(drop=True)
        if frame.sample_key.duplicated().any():
            raise ValueError(f"Duplicate OOF predictions for {identity}.")
        if reference is None:
            reference = frame[keys]
        if not frame[keys].equals(reference):
            raise ValueError(f"OOF rows do not align for {identity}.")
        inputs[identity] = frame.probability.to_numpy()
    y = reference.y.to_numpy()
    genes = reference.groupby("gene_id", sort=True).indices
    groups = list(genes.values())
    point = {key: {metric: fn(y, values) for metric, fn in METRICS.items()} for key, values in inputs.items()}
    differences = defaultdict(list)
    rng = np.random.default_rng(42)
    for _ in range(1000):
        sample = np.concatenate([groups[i] for i in rng.integers(len(groups), size=len(groups))])
        observed = y[sample]
        boot = {key: {metric: fn(observed, values[sample]) for metric, fn in METRICS.items()}
                for key, values in inputs.items()}
        for title, a, b in COMPARISONS:
            for metric in METRICS:
                differences[title, metric].append(boot[a][metric] - boot[b][metric])
    rows = []
    for title, a, b in COMPARISONS:
        for metric in METRICS:
            low, high = np.quantile(differences[title, metric], [0.025, 0.975])
            rows.append({"comparison": title, "metric": metric, "delta": point[a][metric] - point[b][metric],
                         "ci_low": low, "ci_high": high})
    summary = pd.DataFrame([{"arm": key[0], "model": key[1], **scores} for key, scores in point.items()])
    diagnostics = fold_metrics.groupby(["arm", "model"], as_index=False)[
        ["train_average_precision", "average_precision", "train_log_loss", "log_loss"]
    ].mean().rename(columns={"average_precision": "mean_fold_ap", "log_loss": "mean_fold_log_loss"})
    summary.merge(diagnostics, on=["arm", "model"], validate="one_to_one").to_csv(
        "performance_comparison.tsv", sep="\t", index=False)
    table = pd.DataFrame(rows)
    table.to_csv("paired_intervals.tsv", sep="\t", index=False)
    ap = table[table.metric == "average_precision"]
    fig, ax = plt.subplots(figsize=(8.8, 3.6), layout="constrained")
    ypos = np.arange(len(ap))
    ax.hlines(ypos, ap.ci_low, ap.ci_high, color="#147b83", lw=2)
    ax.scatter(ap.delta, ypos, color="#147b83", zorder=3)
    ax.axvline(0, color="#475569", ls="--", lw=1)
    ax.set(yticks=ypos, yticklabels=ap.comparison, xlabel="Change in pooled out-of-fold average precision",
           title="HeLa window comparisons · gene-bootstrap 95% intervals")
    ax.invert_yaxis()
    fig.savefig("model_comparison.png", dpi=160)
    print(summary.to_string(index=False))
    print(ap.to_string(index=False))


if __name__ == "__main__":
    main()
