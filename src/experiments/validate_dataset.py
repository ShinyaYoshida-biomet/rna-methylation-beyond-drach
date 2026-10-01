from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

import pandas as pd

from .common import (
    REQUIRED_COLUMNS,
    load_config,
    load_table,
    print_block,
    sample_keys,
    sha256_file,
)


def validate_dataset(
    frame: pd.DataFrame, config: dict[str, Any], data_path: Path
) -> dict[str, Any]:
    data_config = config["data"]
    missing = sorted(REQUIRED_COLUMNS.difference(frame.columns))
    if missing:
        raise ValueError(f"Matched table is missing columns: {missing}")

    expected_rows = int(data_config["expected_rows"])
    expected_pairs = int(data_config["expected_pairs"])
    sequence_length = int(data_config["sequence_length"])
    positive_label = str(data_config["positive_label"])
    negative_label = str(data_config["negative_label"])
    sequence_column = str(data_config["sequence_column"])
    label_column = str(data_config["label_column"])

    if len(frame) != expected_rows:
        raise ValueError(f"Expected {expected_rows:,} rows, found {len(frame):,}")
    if frame["pair_id"].nunique() != expected_pairs:
        raise ValueError(
            f"Expected {expected_pairs:,} pairs, found {frame['pair_id'].nunique():,}"
        )
    if frame[list(REQUIRED_COLUMNS)].isna().any().any():
        missing_counts = frame[list(REQUIRED_COLUMNS)].isna().sum()
        raise ValueError(f"Missing required values:\n{missing_counts[missing_counts > 0]}")

    observed_labels = set(frame[label_column])
    expected_labels = {positive_label, negative_label}
    if observed_labels != expected_labels:
        raise ValueError(
            f"Expected labels {sorted(expected_labels)}, found {sorted(observed_labels)}"
        )

    pair_label_counts = (
        frame.groupby(["pair_id", label_column]).size().unstack(fill_value=0)
    )
    if not (pair_label_counts.reindex(columns=sorted(expected_labels), fill_value=0) == 1).all().all():
        raise ValueError("Every pair must contain exactly one row of each label")

    sequences = frame[sequence_column].astype(str)
    lengths = sequences.str.len()
    if not lengths.eq(sequence_length).all():
        raise ValueError(
            f"Every sequence must be {sequence_length} nt; observed lengths: "
            f"{sorted(lengths.unique())}"
        )
    valid_bases = sequences.str.fullmatch(r"[ACGT]+")
    if not valid_bases.all():
        raise ValueError(f"Found {(~valid_bases).sum():,} sequences outside A/C/G/T")
    center = sequence_length // 2
    central_motifs = sequences.str.slice(center - 2, center + 3)
    if not central_motifs.eq(frame["drach_5mer"]).all():
        raise ValueError("At least one sequence disagrees with its central DRACH 5-mer")

    if frame[["chrom", "position", "strand"]].duplicated().any():
        raise ValueError("Genomic locations must be unique across modelling rows")

    keys = sample_keys(frame)
    if keys.duplicated().any():
        raise ValueError("pair_id + label must uniquely identify every row")

    matched_fields = ["gene_id", "chrom", "strand", "region_class", "drach_5mer"]
    pair_integrity = frame.groupby("pair_id")[matched_fields].nunique(dropna=False)
    if not pair_integrity.le(1).all().all():
        raise ValueError("At least one pair disagrees on a required matching field")

    paired_positions = frame.pivot(index="pair_id", columns=label_column, values="position")
    expected_distances = (
        paired_positions[negative_label] - paired_positions[positive_label]
    ).abs()
    positive_distances = frame.loc[frame[label_column] == positive_label, "distance_to_paired_positive"]
    negative_distances = frame.loc[
        frame[label_column] == negative_label, ["pair_id", "distance_to_paired_positive"]
    ].set_index("pair_id")["distance_to_paired_positive"].reindex(expected_distances.index)
    if not positive_distances.eq(0).all() or not negative_distances.eq(expected_distances).all():
        raise ValueError("Recorded pair distances disagree with genomic coordinates")

    label_counts = frame[label_column].value_counts().sort_index().to_dict()
    summary = {
        "data_path": str(data_path),
        "data_sha256": sha256_file(data_path),
        "rows": int(len(frame)),
        "pairs": int(frame["pair_id"].nunique()),
        "sequence_length": sequence_length,
        "alphabet": "ACGT",
        "label_counts": {str(key): int(value) for key, value in label_counts.items()},
        "unique_genes": int(frame["gene_id"].nunique()),
        "checks": {
            "required_columns": "passed",
            "required_values": "passed",
            "pair_integrity": "passed",
            "sequence_integrity": "passed",
            "sample_key_uniqueness": "passed",
        },
    }
    print_block(
        "Dataset",
        [
            ("path", data_path.relative_to(Path.cwd()) if data_path.is_relative_to(Path.cwd()) else data_path),
            ("rows", f"{summary['rows']:,}"),
            ("matched pairs", f"{summary['pairs']:,}"),
            ("sequence length", summary["sequence_length"]),
            ("positive / candidate", f"{label_counts[positive_label]:,} / {label_counts[negative_label]:,}"),
            ("unique genes", f"{summary['unique_genes']:,}"),
            ("validation", "all checks passed"),
        ],
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate the matched modelling table")
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    config = load_config(args.config)
    frame, data_path = load_table(config)
    validate_dataset(frame, config, data_path)


if __name__ == "__main__":
    main()
