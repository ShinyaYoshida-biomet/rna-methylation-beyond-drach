from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import pandas as pd

from .common import load_config


def build_report(
    output_dir: Path,
    run_id: str,
    config: dict[str, Any],
    dataset_summary: dict[str, Any],
    diagnostics: pd.DataFrame,
    aggregate: dict[str, Any],
    config_path: str,
) -> str:
    metrics = aggregate["out_of_fold"]
    mask_positions = config.get("encoding", {}).get("mask_positions", [])
    split_note = (
        "Gene-grouped stratification keeps every gene and matched pair within one fold."
        if config["experiment"]["splitter"] == "stratified_group_kfold_gene"
        else "Ordinary stratification is the exploratory baseline; pair and gene overlap must accompany its performance estimates."
    )
    classifier = str(config["model"]["classifier"])
    if classifier == "logistic_regression":
        model_lines = f"""- Classifier: logistic regression
- Penalty: `{config['model']['penalty']}`
- C: {config['model']['C']}
- Solver: `{config['model']['solver']}`"""
        interpretation = """![Mean positional coefficients](figures/positional_coefficients.png)

Positive coefficients increase the model's positive-class log odds; negative coefficients decrease them. Coefficients are averaged across the five fitted folds. The central five positions are shaded because positive and candidate-negative sites were matched on the exact DRACH 5-mer."""
    elif classifier == "random_forest":
        model_lines = f"""- Classifier: random forest
- Trees: {config['model']['n_estimators']}
- Minimum samples per leaf: {config['model']['min_samples_leaf']}
- Maximum features per split: `{config['model']['max_features']}`
- Class weighting: `{config['model'].get('class_weight', 'none')}`"""
        interpretation = """![Mean positional feature importance](figures/positional_feature_importance.png)

The plotted impurity-based importance is descriptive, not a causal or directional effect. Importances are averaged across the five fitted folds and summed over A/C/G/T at each position."""
    elif classifier == "cnn_1d":
        model_lines = f"""- Classifier: 1D convolutional neural network
- Channels: {config['model']['channels']} then {2 * int(config['model']['channels'])}
- Convolution kernels: {config['model']['kernel_size']} and 5
- Dropout: {config['model']['dropout']}
- Optimizer: AdamW, learning rate {config['model']['learning_rate']}
- Maximum epochs / patience: {config['model']['max_epochs']} / {config['model']['patience']}
- Checkpoint selection: AUROC on an inner gene-grouped split of each outer-training fold"""
        interpretation = """![CNN training history](figures/training_history.png)

Training curves show optimization and checkpoint selection inside each outer-training fold. The outer validation fold is never used for early stopping. These curves diagnose fitting behavior; they do not explain individual sequence predictions."""
    elif classifier == "embedding_logistic":
        embedding = config["embedding"]
        model_lines = f"""- Frozen embedding: `{embedding['model_id']}`
- Checkpoint revision: `{embedding['revision']}`
- Pooling: `{embedding['pooling']}`
- Preprocessing: standardization fitted separately inside each training fold
- Classifier: logistic regression
- Penalty / C: `{config['model']['penalty']}` / {config['model']['C']}
- Solver: `{config['model']['solver']}`"""
        interpretation = """No transformer attribution is claimed in this baseline. The classifier coefficients act on pooled latent dimensions, which do not map directly to individual nucleotide positions or motifs."""
    elif classifier == "embedding_attention_mlp":
        embedding = config["embedding"]
        model_lines = f"""- Frozen token embedding: `{embedding['model_id']}`
- Checkpoint revision: `{embedding['revision']}`
- Pooling: learned position-aware token attention
- Classifier: two-layer MLP
- Hidden size / dropout: {config['model']['hidden_size']} / {config['model']['dropout']}
- Optimizer: AdamW, learning rate {config['model']['learning_rate']}
- Maximum epochs / patience: {config['model']['max_epochs']} / {config['model']['patience']}
- Checkpoint selection: AUROC on an inner gene-grouped split of each outer-training fold"""
        interpretation = """![Token-head training history](figures/training_history.png)

Training curves show checkpoint selection inside each outer-training fold. The outer validation fold is never used for early stopping. Token attention weights are not treated as biological attribution."""
    else:
        raise ValueError(f"Unsupported classifier: {classifier}")
    report = f"""# Experiment report: `{run_id}`

## Dataset

- Rows: {dataset_summary['rows']:,}
- Matched pairs: {dataset_summary['pairs']:,}
- Unique genes: {dataset_summary['unique_genes']:,}
- Sequence length: {dataset_summary['sequence_length']} nt
- Dataset SHA256: `{dataset_summary['data_sha256']}`

## Validation

- Strategy: `{config['experiment']['splitter']}`
- Folds: {config['experiment']['n_splits']}
- Random seed: {config['experiment']['seed']}
- Separated pairs per fold: {diagnostics['pairs_separated_across_boundary'].min():,}–{diagnostics['pairs_separated_across_boundary'].max():,}
- Shared genes per fold: {diagnostics['genes_shared_across_boundary'].min():,}–{diagnostics['genes_shared_across_boundary'].max():,}
- Exact sequences shared across boundaries: {diagnostics['exact_sequences_shared_across_boundary'].sum():,} total across folds

{split_note}

## Model

- Encoding: {('frozen transformer token embeddings' if classifier.startswith('embedding_') else 'one-hot A/C/G/T over 101 positions (404 features)')}
- Masked relative positions: {mask_positions or 'none'}
{model_lines}

## Pooled out-of-fold performance

| Metric | Value |
|---|---:|
| AUROC | {metrics['auroc']:.4f} |
| Average precision | {metrics['average_precision']:.4f} |
| Accuracy | {metrics['accuracy']:.4f} |
| Balanced accuracy | {metrics['balanced_accuracy']:.4f} |
| Precision | {metrics['precision']:.4f} |
| Recall | {metrics['recall']:.4f} |
| F1 | {metrics['f1']:.4f} |
| Log loss | {metrics['log_loss']:.4f} |
| Brier score | {metrics['brier_score']:.4f} |

## Fold-level ranking performance

| Metric | Mean | Standard deviation |
|---|---:|---:|
| AUROC | {aggregate['fold_mean']['auroc']:.4f} | {aggregate['fold_std']['auroc']:.4f} |
| Average precision | {aggregate['fold_mean']['average_precision']:.4f} | {aggregate['fold_std']['average_precision']:.4f} |

## Interpretation artifact

{interpretation}

## Reproduction

```bash
uv run python -m src.experiments.run \\
  --config {config_path}
```
"""
    (output_dir / "report.md").write_text(report, encoding="utf-8")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description="Build a readable experiment report")
    parser.add_argument("--run-dir", type=Path, required=True)
    args = parser.parse_args()
    manifest_path = args.run_dir / "manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Missing run manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    config = load_config(args.run_dir / "config.toml")
    diagnostics = pd.read_csv(args.run_dir / "fold_diagnostics.tsv", sep="\t")
    aggregate = json.loads(
        (args.run_dir / "aggregate_metrics.json").read_text(encoding="utf-8")
    )
    build_report(
        args.run_dir,
        manifest["run_id"],
        config,
        manifest["dataset"],
        diagnostics,
        aggregate,
        manifest["command"].split("--config ", 1)[1],
    )
    print(args.run_dir / "report.md")


if __name__ == "__main__":
    main()
