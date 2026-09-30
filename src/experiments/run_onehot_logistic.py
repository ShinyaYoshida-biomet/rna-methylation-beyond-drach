from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import joblib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    f1_score,
    log_loss,
    precision_score,
    recall_score,
    roc_auc_score,
)

from .common import load_config, load_table, print_block, sample_keys, write_json
from .validate_dataset import validate_dataset


BASES = "ACGT"


def one_hot_encode(sequences: pd.Series, expected_length: int) -> np.ndarray:
    lookup = np.full(256, -1, dtype=np.int8)
    for index, base in enumerate(BASES):
        lookup[ord(base)] = index
    byte_matrix = np.frombuffer("".join(sequences).encode("ascii"), dtype=np.uint8)
    byte_matrix = byte_matrix.reshape(len(sequences), expected_length)
    base_indices = lookup[byte_matrix]
    if (base_indices < 0).any():
        raise ValueError("One-hot encoding received a base outside A/C/G/T")
    encoded = np.eye(len(BASES), dtype=np.float64)[base_indices]
    return encoded.reshape(len(sequences), expected_length * len(BASES))


def metric_values(y_true: np.ndarray, probability: np.ndarray) -> dict[str, float]:
    predicted = (probability >= 0.5).astype(int)
    return {
        "auroc": roc_auc_score(y_true, probability),
        "average_precision": average_precision_score(y_true, probability),
        "accuracy": accuracy_score(y_true, predicted),
        "balanced_accuracy": balanced_accuracy_score(y_true, predicted),
        "precision": precision_score(y_true, predicted, zero_division=0),
        "recall": recall_score(y_true, predicted, zero_division=0),
        "f1": f1_score(y_true, predicted, zero_division=0),
        "log_loss": log_loss(y_true, probability, labels=[0, 1]),
        "brier_score": brier_score_loss(y_true, probability),
    }


def train_and_evaluate(
    frame: pd.DataFrame,
    folds: pd.DataFrame,
    config: dict[str, Any],
    output_dir: Path,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any], pd.DataFrame]:
    data_config = config["data"]
    model_config = config["model"]
    experiment = config["experiment"]
    sequence_column = str(data_config["sequence_column"])
    label_column = str(data_config["label_column"])
    positive_label = str(data_config["positive_label"])
    sequence_length = int(data_config["sequence_length"])
    seed = int(experiment["seed"])
    mask_positions = [int(value) for value in config.get("encoding", {}).get("mask_positions", [])]

    modelling = frame.copy()
    modelling["sample_key"] = sample_keys(modelling)
    modelling = modelling.merge(
        folds[["sample_key", "fold"]], on="sample_key", how="left", validate="one_to_one"
    ).sort_values("sample_key").reset_index(drop=True)
    if modelling["fold"].isna().any():
        raise ValueError("Fold assignments are missing for one or more samples")

    features = one_hot_encode(modelling[sequence_column], sequence_length)
    center = sequence_length // 2
    for position in mask_positions:
        sequence_index = center + position
        if not 0 <= sequence_index < sequence_length:
            raise ValueError(f"Mask position outside sequence window: {position}")
        features[:, sequence_index * 4 : (sequence_index + 1) * 4] = 0.0
    if features.shape != (len(modelling), sequence_length * 4):
        raise RuntimeError(f"Unexpected feature shape: {features.shape}")
    if not np.isfinite(features).all():
        raise ValueError("Feature matrix contains non-finite values")
    labels = (modelling[label_column] == positive_label).astype(int).to_numpy()
    probabilities = np.full(len(modelling), np.nan)
    fold_metrics: list[dict[str, Any]] = []
    coefficients: list[np.ndarray] = []
    models_dir = output_dir / "models"
    models_dir.mkdir(parents=True, exist_ok=True)

    for fold in sorted(modelling["fold"].unique()):
        validation_mask = modelling["fold"].eq(fold).to_numpy()
        train_mask = ~validation_mask
        model = LogisticRegression(
            C=float(model_config["C"]),
            solver=str(model_config["solver"]),
            l1_ratio=0.0 if model_config["penalty"] == "l2" else None,
            max_iter=int(model_config["max_iter"]),
            random_state=seed,
        )
        model.fit(features[train_mask], labels[train_mask])
        fold_probability = model.predict_proba(features[validation_mask])[:, 1]
        probabilities[validation_mask] = fold_probability
        metrics = metric_values(labels[validation_mask], fold_probability)
        fold_metrics.append({"fold": int(fold), **metrics})
        coefficients.append(model.coef_[0].copy())
        joblib.dump(model, models_dir / f"fold_{int(fold)}.joblib")

    if not np.isfinite(probabilities).all():
        raise RuntimeError("Out-of-fold predictions do not cover every sample")
    if ((probabilities < 0) | (probabilities > 1)).any():
        raise RuntimeError("Predicted probabilities must lie between zero and one")

    prediction_columns = [
        "sample_key", "pair_id", label_column, "gene_id", "chrom", "position",
        "strand", "region_class", "drach_5mer", "fold",
    ]
    predictions = modelling[prediction_columns].copy()
    predictions["target"] = labels
    predictions["probability_positive"] = probabilities
    predictions["predicted_label"] = np.where(
        probabilities >= 0.5, positive_label, data_config["negative_label"]
    )

    metrics_frame = pd.DataFrame(fold_metrics)
    aggregate: dict[str, Any] = {
        "out_of_fold": metric_values(labels, probabilities),
        "fold_mean": {},
        "fold_std": {},
    }
    for column in metrics_frame.columns.drop("fold"):
        aggregate["fold_mean"][column] = float(metrics_frame[column].mean())
        aggregate["fold_std"][column] = float(metrics_frame[column].std(ddof=1))

    positions = np.arange(sequence_length) - sequence_length // 2
    coefficient_rows: list[dict[str, Any]] = []
    coefficient_matrix = np.vstack(coefficients).reshape(len(coefficients), sequence_length, 4)
    for fold_index, fold in enumerate(sorted(modelling["fold"].unique())):
        for position_index, position in enumerate(positions):
            for base_index, base in enumerate(BASES):
                coefficient_rows.append(
                    {
                        "fold": int(fold),
                        "position": int(position),
                        "base": base,
                        "coefficient": coefficient_matrix[fold_index, position_index, base_index],
                    }
                )
    coefficient_frame = pd.DataFrame(coefficient_rows)

    figures_dir = output_dir / "figures"
    figures_dir.mkdir(parents=True, exist_ok=True)
    figure, axis = plt.subplots(figsize=(14, 5), constrained_layout=True)
    colors = {"A": "#2ca02c", "C": "#1f77b4", "G": "#ff7f0e", "T": "#d62728"}
    mean_coefficients = coefficient_frame.groupby(["position", "base"])["coefficient"].mean()
    for base in BASES:
        values = mean_coefficients.xs(base, level="base").reindex(positions)
        axis.plot(positions, values, label=base, color=colors[base], linewidth=1.5)
    axis.axhline(0, color="black", linewidth=0.8)
    axis.axvspan(-2, 2, color="#eeeeee", alpha=0.7, label="central DRACH")
    axis.set(
        xlabel="Position relative to central adenosine",
        ylabel="Mean logistic-regression coefficient",
        title="One-hot positional coefficients across validation folds",
    )
    axis.spines[["top", "right"]].set_visible(False)
    axis.legend(ncol=5, frameon=False)
    figure.savefig(figures_dir / "positional_coefficients.png", dpi=160)
    plt.close(figure)

    print_block(
        "Model",
        [
            ("encoding", "one-hot A/C/G/T"),
            ("masked positions", mask_positions or "none"),
            ("feature matrix", f"{features.shape[0]:,} × {features.shape[1]:,}"),
            ("classifier", "logistic regression"),
            ("penalty / C", f"{model_config['penalty']} / {model_config['C']}"),
            ("solver", model_config["solver"]),
        ],
    )
    print_block(
        "Out-of-fold results",
        [
            ("AUROC", f"{aggregate['out_of_fold']['auroc']:.4f}"),
            ("average precision", f"{aggregate['out_of_fold']['average_precision']:.4f}"),
            ("balanced accuracy", f"{aggregate['out_of_fold']['balanced_accuracy']:.4f}"),
            ("F1", f"{aggregate['out_of_fold']['f1']:.4f}"),
            ("log loss", f"{aggregate['out_of_fold']['log_loss']:.4f}"),
        ],
    )
    return predictions, metrics_frame, aggregate, coefficient_frame


def main() -> None:
    parser = argparse.ArgumentParser(description="Run one-hot logistic-regression CV")
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--folds", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    config = load_config(args.config)
    frame, data_path = load_table(config)
    validate_dataset(frame, config, data_path)
    folds = pd.read_csv(args.folds, sep="\t")
    outputs = train_and_evaluate(frame, folds, config, args.output_dir)
    predictions, metrics, aggregate, coefficients = outputs
    args.output_dir.mkdir(parents=True, exist_ok=True)
    predictions.to_csv(args.output_dir / "predictions.tsv", sep="\t", index=False)
    metrics.to_csv(args.output_dir / "fold_metrics.tsv", sep="\t", index=False)
    write_json(args.output_dir / "aggregate_metrics.json", aggregate)
    coefficients.to_csv(args.output_dir / "coefficients.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
