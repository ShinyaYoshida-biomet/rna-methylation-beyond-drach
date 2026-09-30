from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold

from .common import load_config, load_table, print_block, sample_keys
from .validate_dataset import validate_dataset


CATEGORY_COLUMNS = ["chrom", "strand", "region_class", "drach_5mer"]


def create_folds(
    frame: pd.DataFrame, config: dict[str, Any]
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    experiment = config["experiment"]
    data_config = config["data"]
    splitter_name = str(experiment["splitter"])
    n_splits = int(experiment["n_splits"])
    seed = int(experiment["seed"])
    label_column = str(data_config["label_column"])
    keys = sample_keys(frame)
    ordered = frame.assign(sample_key=keys).sort_values("sample_key").reset_index(drop=True)
    labels = ordered[label_column]

    if splitter_name == "stratified_kfold":
        splitter = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
        split_iterator = splitter.split(ordered, labels)
    elif splitter_name == "stratified_group_kfold_gene":
        splitter = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
        split_iterator = splitter.split(ordered, labels, groups=ordered["gene_id"])
    else:
        raise ValueError(f"Unsupported splitter: {splitter_name}")
    assignments = np.full(len(ordered), -1, dtype=int)
    diagnostics: list[dict[str, Any]] = []
    category_rows: list[dict[str, Any]] = []

    for fold, (train_index, validation_index) in enumerate(split_iterator):
        assignments[validation_index] = fold
        train = ordered.iloc[train_index]
        validation = ordered.iloc[validation_index]
        train_pairs = set(train["pair_id"])
        validation_pairs = set(validation["pair_id"])
        shared_pairs = train_pairs.intersection(validation_pairs)
        shared_genes = set(train["gene_id"]).intersection(validation["gene_id"])
        shared_sequences = set(train[data_config["sequence_column"]]).intersection(
            validation[data_config["sequence_column"]]
        )
        counts = validation[label_column].value_counts()
        diagnostics.append(
            {
                "fold": fold,
                "train_rows": len(train),
                "validation_rows": len(validation),
                "validation_positive": int(counts.get(data_config["positive_label"], 0)),
                "validation_candidate_negative": int(counts.get(data_config["negative_label"], 0)),
                "pairs_separated_across_boundary": len(shared_pairs),
                "genes_shared_across_boundary": len(shared_genes),
                "exact_sequences_shared_across_boundary": len(shared_sequences),
            }
        )
        for column in CATEGORY_COLUMNS:
            for value, count in validation[column].value_counts(dropna=False).items():
                category_rows.append(
                    {"fold": fold, "variable": column, "value": value, "validation_rows": count}
                )

    if (assignments < 0).any():
        raise RuntimeError("At least one row was not assigned to a validation fold")
    fold_table = ordered[
        ["sample_key", "pair_id", label_column, "gene_id", "chrom", "strand", "region_class", "drach_5mer"]
    ].copy()
    fold_table["fold"] = assignments
    if fold_table["sample_key"].duplicated().any() or len(fold_table) != len(frame):
        raise RuntimeError("Fold assignments do not cover every sample exactly once")

    diagnostics_frame = pd.DataFrame(diagnostics)
    category_frame = pd.DataFrame(category_rows)
    print_block(
        "Split",
        [
            ("strategy", splitter_name),
            ("folds", n_splits),
            ("random seed", seed),
            ("validation coverage", f"{len(fold_table):,} / {len(frame):,}"),
            ("separated pairs / fold", f"{diagnostics_frame['pairs_separated_across_boundary'].min():,}–{diagnostics_frame['pairs_separated_across_boundary'].max():,}"),
            ("shared genes / fold", f"{diagnostics_frame['genes_shared_across_boundary'].min():,}–{diagnostics_frame['genes_shared_across_boundary'].max():,}"),
            ("exact shared sequences", f"{diagnostics_frame['exact_sequences_shared_across_boundary'].sum():,} total across folds"),
        ],
    )
    return fold_table, diagnostics_frame, category_frame


def main() -> None:
    parser = argparse.ArgumentParser(description="Create deterministic validation folds")
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    config = load_config(args.config)
    frame, data_path = load_table(config)
    validate_dataset(frame, config, data_path)
    folds, diagnostics, categories = create_folds(frame, config)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    folds.to_csv(args.output_dir / "fold_assignments.tsv", sep="\t", index=False)
    diagnostics.to_csv(args.output_dir / "fold_diagnostics.tsv", sep="\t", index=False)
    categories.to_csv(args.output_dir / "fold_category_counts.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
