from __future__ import annotations

from pathlib import Path
from typing import Any

import joblib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier

from .common import print_block, sample_keys
from .run_onehot_logistic import BASES, metric_values, one_hot_encode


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

    modelling = frame.copy()
    modelling["sample_key"] = sample_keys(modelling)
    modelling = modelling.merge(
        folds[["sample_key", "fold"]], on="sample_key", how="left", validate="one_to_one"
    ).sort_values("sample_key").reset_index(drop=True)
    if modelling["fold"].isna().any():
        raise ValueError("Fold assignments are missing for one or more samples")

    features = one_hot_encode(modelling[sequence_column], sequence_length)
    labels = (modelling[label_column] == positive_label).astype(int).to_numpy()
    probabilities = np.full(len(modelling), np.nan)
    fold_metrics: list[dict[str, Any]] = []
    importances: list[np.ndarray] = []
    models_dir = output_dir / "models"
    models_dir.mkdir(parents=True, exist_ok=True)

    for fold in sorted(modelling["fold"].unique()):
        validation_mask = modelling["fold"].eq(fold).to_numpy()
        train_mask = ~validation_mask
        model = RandomForestClassifier(
            n_estimators=int(model_config["n_estimators"]),
            max_depth=model_config.get("max_depth"),
            min_samples_leaf=int(model_config["min_samples_leaf"]),
            max_features=model_config["max_features"],
            class_weight=model_config.get("class_weight"),
            random_state=seed,
            n_jobs=int(model_config["n_jobs"]),
        )
        model.fit(features[train_mask], labels[train_mask])
        fold_probability = model.predict_proba(features[validation_mask])[:, 1]
        probabilities[validation_mask] = fold_probability
        fold_metrics.append(
            {"fold": int(fold), **metric_values(labels[validation_mask], fold_probability)}
        )
        importances.append(model.feature_importances_.copy())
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
    importance_rows: list[dict[str, Any]] = []
    importance_matrix = np.vstack(importances).reshape(len(importances), sequence_length, 4)
    for fold_index, fold in enumerate(sorted(modelling["fold"].unique())):
        for position_index, position in enumerate(positions):
            for base_index, base in enumerate(BASES):
                importance_rows.append(
                    {
                        "fold": int(fold),
                        "position": int(position),
                        "base": base,
                        "importance": importance_matrix[fold_index, position_index, base_index],
                    }
                )
    importance_frame = pd.DataFrame(importance_rows)

    figures_dir = output_dir / "figures"
    figures_dir.mkdir(parents=True, exist_ok=True)
    positional = importance_frame.groupby("position")["importance"].sum()
    figure, axis = plt.subplots(figsize=(14, 5), constrained_layout=True)
    axis.plot(positions, positional.reindex(positions), color="#6f42c1", linewidth=1.5)
    axis.axvspan(-2, 2, color="#eeeeee", alpha=0.7, label="central DRACH")
    axis.set(
        xlabel="Position relative to central adenosine",
        ylabel="Mean summed impurity importance",
        title="Random Forest positional feature importance across validation folds",
    )
    axis.spines[["top", "right"]].set_visible(False)
    axis.legend(frameon=False)
    figure.savefig(figures_dir / "positional_feature_importance.png", dpi=160)
    plt.close(figure)

    print_block(
        "Model",
        [
            ("encoding", "one-hot A/C/G/T"),
            ("feature matrix", f"{features.shape[0]:,} × {features.shape[1]:,}"),
            ("classifier", "random forest"),
            ("trees", model_config["n_estimators"]),
            ("minimum leaf size", model_config["min_samples_leaf"]),
            ("maximum features", model_config["max_features"]),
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
    return predictions, metrics_frame, aggregate, importance_frame
