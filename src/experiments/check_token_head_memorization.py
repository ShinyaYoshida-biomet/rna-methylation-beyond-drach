from __future__ import annotations

import argparse
import json
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch import nn
from torch.utils.data import DataLoader, TensorDataset

from .common import resolve_from_root, sample_keys, write_json
from .run_embedding_attention_mlp import TokenAttentionMLP, _probabilities
from .run_onehot_logistic import metric_values


def run(config_path: Path) -> dict[str, object]:
    with config_path.open("rb") as handle:
        config = tomllib.load(handle)
    experiment = config["experiment"]
    model_config = config["model"]
    seed = int(experiment["seed"])

    frame = pd.read_csv(resolve_from_root(config["data"]["path"]), sep="\t")
    frame["sample_key"] = sample_keys(frame)
    pair_ids = np.array(sorted(frame["pair_id"].unique()))
    rng = np.random.default_rng(seed)
    selected_pairs = np.sort(
        rng.choice(pair_ids, size=int(experiment["pair_count"]), replace=False)
    )
    subset = frame.loc[frame["pair_id"].isin(selected_pairs)].sort_values("sample_key").reset_index(drop=True)
    if len(subset) != 2 * len(selected_pairs):
        raise ValueError("The memorization subset must contain two rows per matched pair")

    with np.load(resolve_from_root(config["embedding"]["path"]), allow_pickle=False) as archive:
        keys = archive["sample_keys"].astype(str)
        embeddings = archive["embeddings"].astype(np.float32)
        attention_mask = archive["attention_mask"].astype(bool)
    embedding_rows = pd.Series(np.arange(len(keys)), index=keys)
    if not subset["sample_key"].isin(embedding_rows.index).all():
        raise ValueError("At least one selected sample is missing from the embedding cache")
    rows = embedding_rows.loc[subset["sample_key"]].to_numpy()
    features = torch.from_numpy(embeddings[rows])
    masks = torch.from_numpy(attention_mask[rows])
    labels = (subset[config["data"]["label_column"]] == config["data"]["positive_label"]).astype(np.float32).to_numpy()
    label_tensor = torch.from_numpy(labels)

    torch.set_num_threads(1)
    torch.manual_seed(seed)
    torch.use_deterministic_algorithms(True)
    model = TokenAttentionMLP(
        dimensions=features.shape[2], token_count=features.shape[1],
        hidden_size=int(model_config["hidden_size"]), dropout=float(model_config["dropout"]),
    )
    optimizer = torch.optim.AdamW(
        model.parameters(), lr=float(model_config["learning_rate"]),
        weight_decay=float(model_config["weight_decay"]),
    )
    loss_function = nn.BCEWithLogitsLoss()
    loader = DataLoader(
        TensorDataset(features, masks, label_tensor),
        batch_size=int(model_config["batch_size"]), shuffle=True,
        generator=torch.Generator().manual_seed(seed), num_workers=0,
    )
    history = []
    passed = False
    for epoch in range(1, int(experiment["max_epochs"]) + 1):
        model.train()
        total_loss = 0.0
        for batch_features, batch_masks, batch_labels in loader:
            optimizer.zero_grad(set_to_none=True)
            loss = loss_function(model(batch_features, batch_masks), batch_labels)
            loss.backward()
            optimizer.step()
            total_loss += float(loss.item()) * len(batch_features)
        probability = _probabilities(model, features, masks, int(model_config["batch_size"]))
        metrics = metric_values(labels.astype(int), probability)
        history.append({"epoch": epoch, "training_loss": total_loss / len(features), **metrics})
        passed = (
            metrics["auroc"] >= float(experiment["target_auroc"])
            and metrics["accuracy"] >= float(experiment["target_accuracy"])
        )
        if passed:
            break

    output_dir = resolve_from_root(config["output"]["directory"])
    output_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(history).to_csv(output_dir / "history.tsv", sep="\t", index=False)
    result = {
        "passed": passed,
        "interpretation": (
            "The head can fit this subset; gross architecture or optimization underfitting is unlikely."
            if passed else
            "The head did not fit this subset; architecture or optimization remains a plausible limitation."
        ),
        "seed": seed,
        "pairs": len(selected_pairs),
        "rows": len(subset),
        "epochs_run": len(history),
        "targets": {
            "auroc": float(experiment["target_auroc"]),
            "accuracy": float(experiment["target_accuracy"]),
        },
        "final_metrics": history[-1],
        "selected_pair_ids": selected_pairs.tolist(),
    }
    write_json(output_dir / "result.json", result)
    print(json.dumps({key: result[key] for key in ("passed", "rows", "epochs_run", "final_metrics", "interpretation")}, indent=2))
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description="Check whether the frozen-token neural head can memorize a small subset")
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.config)
    if not result["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
