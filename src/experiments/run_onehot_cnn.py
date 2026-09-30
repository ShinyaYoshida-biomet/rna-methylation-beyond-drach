from __future__ import annotations

import copy
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from torch import nn
from torch.utils.data import DataLoader, TensorDataset

from .common import print_block, sample_keys
from .run_onehot_logistic import metric_values, one_hot_encode


class SequenceCNN(nn.Module):
    def __init__(self, channels: int, kernel_size: int, dropout: float) -> None:
        super().__init__()
        self.encoder = nn.Sequential(
            nn.Conv1d(4, channels, kernel_size, padding=kernel_size // 2),
            nn.ReLU(),
            nn.MaxPool1d(2),
            nn.Conv1d(channels, channels * 2, 5, padding=2),
            nn.ReLU(),
            nn.AdaptiveMaxPool1d(1),
        )
        self.classifier = nn.Sequential(nn.Flatten(), nn.Dropout(dropout), nn.Linear(channels * 2, 1))

    def forward(self, sequence: torch.Tensor) -> torch.Tensor:
        return self.classifier(self.encoder(sequence)).squeeze(1)


def _probabilities(model: nn.Module, features: torch.Tensor, batch_size: int) -> np.ndarray:
    model.eval()
    values: list[np.ndarray] = []
    with torch.no_grad():
        for start in range(0, len(features), batch_size):
            logits = model(features[start : start + batch_size])
            values.append(torch.sigmoid(logits).cpu().numpy())
    return np.concatenate(values)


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
    batch_size = int(model_config["batch_size"])

    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    modelling = frame.copy()
    modelling["sample_key"] = sample_keys(modelling)
    modelling = modelling.merge(
        folds[["sample_key", "fold"]], on="sample_key", how="left", validate="one_to_one"
    ).sort_values("sample_key").reset_index(drop=True)
    if modelling["fold"].isna().any():
        raise ValueError("Fold assignments are missing for one or more samples")

    encoded = one_hot_encode(modelling[sequence_column], sequence_length)
    encoded = encoded.reshape(len(modelling), sequence_length, 4).transpose(0, 2, 1)
    features = torch.from_numpy(encoded.astype(np.float32, copy=False))
    labels = (modelling[label_column] == positive_label).astype(np.float32).to_numpy()
    label_tensor = torch.from_numpy(labels)
    probabilities = np.full(len(modelling), np.nan)
    fold_metrics: list[dict[str, Any]] = []
    history_rows: list[dict[str, Any]] = []
    models_dir = output_dir / "models"
    models_dir.mkdir(parents=True, exist_ok=True)

    for fold in sorted(modelling["fold"].unique()):
        outer_validation = modelling["fold"].eq(fold).to_numpy()
        outer_train_indices = np.flatnonzero(~outer_validation)
        inner_splitter = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed + int(fold))
        inner_train_relative, inner_validation_relative = next(
            inner_splitter.split(
                outer_train_indices,
                labels[outer_train_indices],
                groups=modelling.iloc[outer_train_indices]["gene_id"],
            )
        )
        inner_train = outer_train_indices[inner_train_relative]
        inner_validation = outer_train_indices[inner_validation_relative]

        fold_seed = seed + int(fold)
        torch.manual_seed(fold_seed)
        model = SequenceCNN(
            channels=int(model_config["channels"]),
            kernel_size=int(model_config["kernel_size"]),
            dropout=float(model_config["dropout"]),
        )
        optimizer = torch.optim.AdamW(
            model.parameters(),
            lr=float(model_config["learning_rate"]),
            weight_decay=float(model_config["weight_decay"]),
        )
        loss_function = nn.BCEWithLogitsLoss()
        generator = torch.Generator().manual_seed(fold_seed)
        loader = DataLoader(
            TensorDataset(features[inner_train], label_tensor[inner_train]),
            batch_size=batch_size,
            shuffle=True,
            generator=generator,
            num_workers=0,
        )
        best_auc = -np.inf
        best_epoch = 0
        best_state: dict[str, torch.Tensor] | None = None
        epochs_without_improvement = 0

        for epoch in range(1, int(model_config["max_epochs"]) + 1):
            model.train()
            total_loss = 0.0
            seen = 0
            for batch_features, batch_labels in loader:
                optimizer.zero_grad(set_to_none=True)
                logits = model(batch_features)
                loss = loss_function(logits, batch_labels)
                loss.backward()
                optimizer.step()
                total_loss += float(loss.item()) * len(batch_features)
                seen += len(batch_features)
            inner_probability = _probabilities(model, features[inner_validation], batch_size)
            inner_auc = roc_auc_score(labels[inner_validation], inner_probability)
            history_rows.append(
                {
                    "fold": int(fold),
                    "epoch": epoch,
                    "training_loss": total_loss / seen,
                    "inner_validation_auroc": inner_auc,
                }
            )
            if inner_auc > best_auc + float(model_config["minimum_delta"]):
                best_auc = inner_auc
                best_epoch = epoch
                best_state = copy.deepcopy(model.state_dict())
                epochs_without_improvement = 0
            else:
                epochs_without_improvement += 1
            if epochs_without_improvement >= int(model_config["patience"]):
                break

        if best_state is None:
            raise RuntimeError("CNN training did not produce a checkpoint")
        model.load_state_dict(best_state)
        validation_indices = np.flatnonzero(outer_validation)
        fold_probability = _probabilities(model, features[validation_indices], batch_size)
        probabilities[validation_indices] = fold_probability
        metrics = metric_values(labels[validation_indices].astype(int), fold_probability)
        fold_metrics.append(
            {"fold": int(fold), "best_epoch": best_epoch, "inner_validation_auroc": best_auc, **metrics}
        )
        torch.save(
            {"state_dict": model.state_dict(), "model_config": dict(model_config)},
            models_dir / f"fold_{int(fold)}.pt",
        )

    if not np.isfinite(probabilities).all():
        raise RuntimeError("Out-of-fold predictions do not cover every sample")

    prediction_columns = [
        "sample_key", "pair_id", label_column, "gene_id", "chrom", "position",
        "strand", "region_class", "drach_5mer", "fold",
    ]
    predictions = modelling[prediction_columns].copy()
    predictions["target"] = labels.astype(int)
    predictions["probability_positive"] = probabilities
    predictions["predicted_label"] = np.where(
        probabilities >= 0.5, positive_label, data_config["negative_label"]
    )

    metrics_frame = pd.DataFrame(fold_metrics)
    aggregate: dict[str, Any] = {
        "out_of_fold": metric_values(labels.astype(int), probabilities),
        "fold_mean": {},
        "fold_std": {},
    }
    metric_columns = [column for column in metrics_frame if column not in {"fold", "best_epoch"}]
    for column in metric_columns:
        aggregate["fold_mean"][column] = float(metrics_frame[column].mean())
        aggregate["fold_std"][column] = float(metrics_frame[column].std(ddof=1))
    history = pd.DataFrame(history_rows)

    figures_dir = output_dir / "figures"
    figures_dir.mkdir(parents=True, exist_ok=True)
    figure, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    for fold, fold_history in history.groupby("fold"):
        axes[0].plot(fold_history["epoch"], fold_history["training_loss"], label=f"fold {fold}")
        axes[1].plot(
            fold_history["epoch"], fold_history["inner_validation_auroc"], label=f"fold {fold}"
        )
    axes[0].set(xlabel="Epoch", ylabel="Binary cross-entropy", title="Inner-training loss")
    axes[1].axhline(0.5, color="gray", linestyle="--", linewidth=1)
    axes[1].set(xlabel="Epoch", ylabel="AUROC", title="Inner-validation ranking")
    for axis in axes:
        axis.spines[["top", "right"]].set_visible(False)
        axis.legend(frameon=False, fontsize=8)
    figure.savefig(figures_dir / "training_history.png", dpi=160)
    plt.close(figure)

    print_block(
        "Model",
        [
            ("encoding", "one-hot A/C/G/T"),
            ("input tensor", f"{features.shape[0]:,} × {features.shape[1]} × {features.shape[2]}"),
            ("classifier", "1D CNN"),
            ("channels / kernel", f"{model_config['channels']} / {model_config['kernel_size']}"),
            ("early stopping", f"patience {model_config['patience']}, inner gene-grouped split"),
            ("best epochs", ", ".join(str(value) for value in metrics_frame["best_epoch"])),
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
    return predictions, metrics_frame, aggregate, history
