from __future__ import annotations

from pathlib import Path
from typing import Any

import joblib
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from .common import print_block, resolve_from_root, sample_keys
from .run_onehot_logistic import metric_values


def train_and_evaluate(
    frame: pd.DataFrame,
    folds: pd.DataFrame,
    config: dict[str, Any],
    output_dir: Path,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any], pd.DataFrame]:
    data_config = config["data"]
    model_config = config["model"]
    experiment = config["experiment"]
    label_column = str(data_config["label_column"])
    positive_label = str(data_config["positive_label"])
    seed = int(experiment["seed"])

    embedding_path = resolve_from_root(config["embedding"]["path"])
    with np.load(embedding_path, allow_pickle=False) as archive:
        embedding_keys = archive["sample_keys"].astype(str)
        embedding_matrix = archive["embeddings"].astype(np.float64)
    if len(set(embedding_keys)) != len(embedding_keys):
        raise ValueError("Embedding sample keys are not unique")
    embedding_frame = pd.DataFrame({"sample_key": embedding_keys, "embedding_row": range(len(embedding_keys))})

    modelling = frame.copy()
    modelling["sample_key"] = sample_keys(modelling)
    modelling = modelling.merge(
        folds[["sample_key", "fold"]], on="sample_key", how="left", validate="one_to_one"
    ).merge(embedding_frame, on="sample_key", how="left", validate="one_to_one")
    modelling = modelling.sort_values("sample_key").reset_index(drop=True)
    if modelling[["fold", "embedding_row"]].isna().any().any():
        raise ValueError("Fold assignments or embeddings are missing for one or more samples")
    if set(modelling["sample_key"]) != set(embedding_keys):
        raise ValueError("Embedding sample keys do not exactly match the modelling table")
    features = embedding_matrix[modelling["embedding_row"].astype(int).to_numpy()]
    labels = (modelling[label_column] == positive_label).astype(int).to_numpy()
    probabilities = np.full(len(modelling), np.nan)
    fold_metrics: list[dict[str, Any]] = []
    coefficients: list[np.ndarray] = []
    models_dir = output_dir / "models"
    models_dir.mkdir(parents=True, exist_ok=True)

    for fold in sorted(modelling["fold"].unique()):
        validation_mask = modelling["fold"].eq(fold).to_numpy()
        train_mask = ~validation_mask
        model = Pipeline(
            [
                ("scale", StandardScaler()),
                (
                    "classifier",
                    LogisticRegression(
                        C=float(model_config["C"]),
                        solver=str(model_config["solver"]),
                        max_iter=int(model_config["max_iter"]),
                        random_state=seed,
                    ),
                ),
            ]
        )
        model.fit(features[train_mask], labels[train_mask])
        fold_probability = model.predict_proba(features[validation_mask])[:, 1]
        probabilities[validation_mask] = fold_probability
        fold_metrics.append(
            {"fold": int(fold), **metric_values(labels[validation_mask], fold_probability)}
        )
        coefficients.append(model.named_steps["classifier"].coef_[0].copy())
        joblib.dump(model, models_dir / f"fold_{int(fold)}.joblib")

    if not np.isfinite(probabilities).all():
        raise RuntimeError("Out-of-fold predictions do not cover every sample")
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
    coefficient_frame = pd.DataFrame(
        [
            {"fold": int(fold), "feature": feature, "coefficient": value}
            for fold, values in zip(sorted(modelling["fold"].unique()), coefficients, strict=True)
            for feature, value in enumerate(values)
        ]
    )
    print_block(
        "Model",
        [
            ("embedding", config["embedding"]["model_id"]),
            ("matrix", f"{features.shape[0]:,} × {features.shape[1]:,}"),
            ("preprocessing", "fold-fitted standardization"),
            ("classifier", "logistic regression"),
            ("C / solver", f"{model_config['C']} / {model_config['solver']}"),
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
