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

from .common import print_block, resolve_from_root, sample_keys
from .run_onehot_logistic import metric_values


class TokenAttentionMLP(nn.Module):
    def __init__(
        self, dimensions: int, token_count: int, hidden_size: int, dropout: float
    ) -> None:
        super().__init__()
        self.normalization = nn.LayerNorm(dimensions)
        self.position = nn.Parameter(torch.zeros(1, token_count, dimensions))
        self.token_projection = nn.Sequential(
            nn.Linear(dimensions, hidden_size), nn.GELU(), nn.Dropout(dropout)
        )
        self.attention = nn.Linear(hidden_size, 1)
        self.classifier = nn.Sequential(
            nn.LayerNorm(hidden_size),
            nn.Linear(hidden_size, hidden_size // 2),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_size // 2, 1),
        )

    def forward(self, tokens: torch.Tensor, mask: torch.Tensor) -> torch.Tensor:
        encoded = self.token_projection(self.normalization(tokens + self.position))
        scores = self.attention(encoded).squeeze(-1).masked_fill(~mask, -torch.inf)
        pooled = (encoded * torch.softmax(scores, dim=1).unsqueeze(-1)).sum(dim=1)
        return self.classifier(pooled).squeeze(1)


def _probabilities(
    model: nn.Module, features: torch.Tensor, masks: torch.Tensor, batch_size: int
) -> np.ndarray:
    model.eval()
    values = []
    with torch.no_grad():
        for start in range(0, len(features), batch_size):
            logits = model(features[start : start + batch_size], masks[start : start + batch_size])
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
    label_column = str(data_config["label_column"])
    positive_label = str(data_config["positive_label"])
    seed = int(experiment["seed"])
    batch_size = int(model_config["batch_size"])

    embedding_path = resolve_from_root(config["embedding"]["path"])
    with np.load(embedding_path, allow_pickle=False) as archive:
        embedding_keys = archive["sample_keys"].astype(str)
        embedding_matrix = archive["embeddings"].astype(np.float32)
        attention_mask = archive["attention_mask"].astype(bool)
    if embedding_matrix.ndim != 3 or attention_mask.shape != embedding_matrix.shape[:2]:
        raise ValueError("Expected token embeddings [samples, tokens, dimensions] and matching mask")
    if len(set(embedding_keys)) != len(embedding_keys):
        raise ValueError("Embedding sample keys are not unique")

    embedding_frame = pd.DataFrame(
        {"sample_key": embedding_keys, "embedding_row": range(len(embedding_keys))}
    )
    modelling = frame.copy()
    modelling["sample_key"] = sample_keys(modelling)
    modelling = modelling.merge(
        folds[["sample_key", "fold"]], on="sample_key", validate="one_to_one"
    ).merge(embedding_frame, on="sample_key", validate="one_to_one")
    modelling = modelling.sort_values("sample_key").reset_index(drop=True)
    if len(modelling) != len(embedding_keys) or set(modelling["sample_key"]) != set(embedding_keys):
        raise ValueError("Token embedding keys do not exactly match the modelling table")
    rows = modelling["embedding_row"].astype(int).to_numpy()
    features = torch.from_numpy(embedding_matrix[rows])
    masks = torch.from_numpy(attention_mask[rows])
    labels = (modelling[label_column] == positive_label).astype(np.float32).to_numpy()
    label_tensor = torch.from_numpy(labels)

    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    probabilities = np.full(len(modelling), np.nan)
    fold_metrics = []
    history_rows = []
    models_dir = output_dir / "models"
    models_dir.mkdir(parents=True, exist_ok=True)

    for fold in sorted(modelling["fold"].unique()):
        outer_validation = modelling["fold"].eq(fold).to_numpy()
        outer_train_indices = np.flatnonzero(~outer_validation)
        inner_splitter = StratifiedGroupKFold(
            n_splits=5, shuffle=True, random_state=seed + int(fold)
        )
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
        model = TokenAttentionMLP(
            dimensions=features.shape[2],
            token_count=features.shape[1],
            hidden_size=int(model_config["hidden_size"]),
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
            TensorDataset(features[inner_train], masks[inner_train], label_tensor[inner_train]),
            batch_size=batch_size,
            shuffle=True,
            generator=generator,
            num_workers=0,
        )
        best_auc = -np.inf
        best_epoch = 0
        best_state = None
        epochs_without_improvement = 0
        for epoch in range(1, int(model_config["max_epochs"]) + 1):
            model.train()
            total_loss = 0.0
            seen = 0
            for batch_features, batch_masks, batch_labels in loader:
                optimizer.zero_grad(set_to_none=True)
                loss = loss_function(model(batch_features, batch_masks), batch_labels)
                loss.backward()
                optimizer.step()
                total_loss += float(loss.item()) * len(batch_features)
                seen += len(batch_features)
            inner_probability = _probabilities(
                model, features[inner_validation], masks[inner_validation], batch_size
            )
            inner_auc = roc_auc_score(labels[inner_validation], inner_probability)
            history_rows.append({
                "fold": int(fold), "epoch": epoch,
                "training_loss": total_loss / seen,
                "inner_validation_auroc": inner_auc,
            })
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
            raise RuntimeError("Token attention training did not produce a checkpoint")
        model.load_state_dict(best_state)
        validation_indices = np.flatnonzero(outer_validation)
        fold_probability = _probabilities(
            model, features[validation_indices], masks[validation_indices], batch_size
        )
        probabilities[validation_indices] = fold_probability
        metrics = metric_values(labels[validation_indices].astype(int), fold_probability)
        fold_metrics.append({
            "fold": int(fold), "best_epoch": best_epoch,
            "inner_validation_auroc": best_auc, **metrics,
        })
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
        "fold_mean": {}, "fold_std": {},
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
        axes[1].plot(fold_history["epoch"], fold_history["inner_validation_auroc"], label=f"fold {fold}")
    axes[0].set(xlabel="Epoch", ylabel="Binary cross-entropy", title="Inner-training loss")
    axes[1].axhline(0.5, color="gray", linestyle="--", linewidth=1)
    axes[1].set(xlabel="Epoch", ylabel="AUROC", title="Inner-validation ranking")
    for axis in axes:
        axis.spines[["top", "right"]].set_visible(False)
        axis.legend(frameon=False, fontsize=8)
    figure.savefig(figures_dir / "training_history.png", dpi=160)
    plt.close(figure)

    print_block("Model", [
        ("embedding", config["embedding"]["model_id"]),
        ("input tensor", f"{features.shape[0]:,} × {features.shape[1]} × {features.shape[2]}"),
        ("classifier", "position-aware token attention + MLP"),
        ("hidden size", model_config["hidden_size"]),
        ("early stopping", f"patience {model_config['patience']}, inner gene-grouped split"),
        ("best epochs", ", ".join(str(value) for value in metrics_frame["best_epoch"])),
    ])
    print_block("Out-of-fold results", [
        ("AUROC", f"{aggregate['out_of_fold']['auroc']:.4f}"),
        ("average precision", f"{aggregate['out_of_fold']['average_precision']:.4f}"),
        ("balanced accuracy", f"{aggregate['out_of_fold']['balanced_accuracy']:.4f}"),
        ("F1", f"{aggregate['out_of_fold']['f1']:.4f}"),
        ("log loss", f"{aggregate['out_of_fold']['log_loss']:.4f}"),
    ])
    return predictions, metrics_frame, aggregate, history
