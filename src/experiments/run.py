from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Any

from .build_report import build_report
from .common import (
    git_state,
    load_config,
    load_table,
    print_block,
    repository_root,
    resolve_from_root,
    sha256_file,
    stable_json,
    write_json,
)
from .create_folds import create_folds
from .run_onehot_logistic import train_and_evaluate as train_logistic
from .run_onehot_cnn import train_and_evaluate as train_cnn
from .run_embedding_logistic import train_and_evaluate as train_embedding_logistic
from .run_embedding_attention_mlp import train_and_evaluate as train_embedding_attention_mlp
from .run_onehot_random_forest import train_and_evaluate as train_random_forest
from .validate_dataset import validate_dataset


PIPELINE_FILES = [
    "src/experiments/common.py",
    "src/experiments/validate_dataset.py",
    "src/experiments/create_folds.py",
    "src/experiments/run_onehot_logistic.py",
    "src/experiments/run_onehot_cnn.py",
    "src/experiments/run_embedding_logistic.py",
    "src/experiments/run_embedding_attention_mlp.py",
    "src/experiments/run_onehot_random_forest.py",
    "src/experiments/build_report.py",
    "src/experiments/run.py",
]
COMMON_CORE_OUTPUTS = [
    "fold_assignments.tsv",
    "fold_diagnostics.tsv",
    "fold_category_counts.tsv",
    "predictions.tsv",
    "fold_metrics.tsv",
    "aggregate_metrics.json",
]


def core_outputs(config: dict[str, Any]) -> list[str]:
    classifier = str(config["model"]["classifier"])
    interpretation = {
        "logistic_regression": "coefficients.tsv",
        "random_forest": "feature_importances.tsv",
        "cnn_1d": "training_history.tsv",
        "embedding_logistic": "coefficients.tsv",
        "embedding_attention_mlp": "training_history.tsv",
    }
    if classifier not in interpretation:
        raise ValueError(f"Unsupported classifier: {classifier}")
    return [*COMMON_CORE_OUTPUTS, interpretation[classifier]]


def make_run_id(
    config: dict[str, Any], data_sha256: str, input_hashes: dict[str, str]
) -> tuple[str, dict[str, str]]:
    root = repository_root()
    source_hashes = {name: sha256_file(root / name) for name in PIPELINE_FILES}
    identity = {
        "config": config,
        "data_sha256": data_sha256,
        "input_hashes": input_hashes,
        "source_hashes": source_hashes,
    }
    suffix = hashlib.sha256(stable_json(identity).encode("utf-8")).hexdigest()[:8]
    experiment = config["experiment"]
    splitter_short = {
        "stratified_kfold": "skf",
        "stratified_group_kfold_gene": "sgkf_gene",
    }.get(str(experiment["splitter"]), str(experiment["splitter"]))
    run_id = (
        f"{experiment['name']}__{splitter_short}{experiment['n_splits']}"
        f"_seed{experiment['seed']}__{suffix}"
    )
    return run_id, source_hashes


def existing_hashes(run_dir: Path, output_names: list[str]) -> dict[str, str] | None:
    paths = [run_dir / name for name in output_names]
    if not run_dir.exists() or not all(path.is_file() for path in paths):
        return None
    return {path.name: sha256_file(path) for path in paths}


def package_versions() -> dict[str, str]:
    packages = ["numpy", "pandas", "scikit-learn", "matplotlib", "joblib"]
    versions = {}
    for package in packages:
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            versions[package] = "not installed"
    return versions


def execute(config_path: Path, output_root: Path | None = None) -> Path:
    config = load_config(config_path)
    output_names = core_outputs(config)
    try:
        config_display = str(config_path.resolve().relative_to(repository_root()))
    except ValueError:
        config_display = str(config_path.resolve())
    frame, data_path = load_table(config)
    dataset_summary = validate_dataset(frame, config, data_path)
    input_hashes: dict[str, str] = {}
    if "embedding" in config:
        for key in ("path", "manifest_path"):
            path = resolve_from_root(config["embedding"][key])
            if not path.is_file():
                raise FileNotFoundError(f"Missing embedding input: {path}")
            input_hashes[str(config["embedding"][key])] = sha256_file(path)
    run_id, source_hashes = make_run_id(config, dataset_summary["data_sha256"], input_hashes)
    root = output_root or resolve_from_root(config["output"]["root"])
    root.mkdir(parents=True, exist_ok=True)
    run_dir = root / run_id
    previous = existing_hashes(run_dir, output_names)
    if run_dir.exists() and previous is None:
        raise RuntimeError(
            f"Run directory exists but is incomplete: {run_dir}\n"
            "Move it aside or inspect it before running this experiment again."
        )
    staging_dir = Path(tempfile.mkdtemp(prefix=f".{run_id}.staging-", dir=root))

    try:
        folds, diagnostics, category_counts = create_folds(frame, config)
        folds.to_csv(staging_dir / "fold_assignments.tsv", sep="\t", index=False)
        diagnostics.to_csv(staging_dir / "fold_diagnostics.tsv", sep="\t", index=False)
        category_counts.to_csv(staging_dir / "fold_category_counts.tsv", sep="\t", index=False)

        classifier = str(config["model"]["classifier"])
        trainers = {
            "logistic_regression": (train_logistic, "coefficients.tsv"),
            "random_forest": (train_random_forest, "feature_importances.tsv"),
            "cnn_1d": (train_cnn, "training_history.tsv"),
            "embedding_logistic": (train_embedding_logistic, "coefficients.tsv"),
            "embedding_attention_mlp": (train_embedding_attention_mlp, "training_history.tsv"),
        }
        trainer, interpretation_name = trainers[classifier]
        predictions, metrics, aggregate, interpretation = trainer(frame, folds, config, staging_dir)
        predictions.to_csv(staging_dir / "predictions.tsv", sep="\t", index=False)
        metrics.to_csv(staging_dir / "fold_metrics.tsv", sep="\t", index=False)
        write_json(staging_dir / "aggregate_metrics.json", aggregate)
        interpretation.to_csv(staging_dir / interpretation_name, sep="\t", index=False)
        build_report(
            staging_dir, run_id, config, dataset_summary, diagnostics, aggregate, config_display
        )

        shutil.copyfile(config_path, staging_dir / "config.toml")
        current = {name: sha256_file(staging_dir / name) for name in output_names}
        reproducibility = {
            "core_output_sha256": current,
            "matched_previous_run": previous == current if previous is not None else None,
            "scope": "Same dataset, configuration, pipeline source, and software environment",
        }
        if previous is not None and previous != current:
            mismatches = sorted(name for name in current if current[name] != previous[name])
            raise RuntimeError(
                "A repeated run produced different deterministic outputs; the original run "
                "was preserved. Mismatches: " + ", ".join(mismatches)
            )
        write_json(staging_dir / "reproducibility.json", reproducibility)

        manifest = {
            "run_id": run_id,
            "command": f"python -m src.experiments.run --config {config_display}",
            "dataset": dataset_summary,
            "input_sha256": input_hashes,
            "config": config,
            "source_sha256": source_hashes,
            "git": git_state(),
            "runtime": {
                "python": sys.version.split()[0],
                "packages": package_versions(),
            },
            "outputs": current,
        }
        write_json(staging_dir / "manifest.json", manifest)

        if previous is None:
            staging_dir.rename(run_dir)
        # A successful verification preserves the original run byte-for-byte.
    finally:
        if staging_dir.exists():
            shutil.rmtree(staging_dir)

    print_block(
        "Artifacts",
        [
            ("run ID", run_id),
            ("directory", run_dir),
            ("report", run_dir / "report.md"),
            (
                "reproducibility",
                "matched previous run" if previous is not None else "reference hashes recorded",
            ),
        ],
    )
    return run_dir


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the reproducible baseline experiment")
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument(
        "--output-root",
        type=Path,
        help="Override the configured artifact root (useful for isolated checks)",
    )
    args = parser.parse_args()
    execute(args.config, args.output_root)


if __name__ == "__main__":
    main()
