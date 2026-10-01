from __future__ import annotations

import hashlib
import json
import subprocess
import tomllib
from pathlib import Path
from typing import Any

import pandas as pd


REQUIRED_COLUMNS = {
    "pair_id",
    "label",
    "chrom",
    "position",
    "strand",
    "gene_id",
    "region_class",
    "drach_5mer",
    "sequence_101nt",
    "distance_to_paired_positive",
}


def repository_root() -> Path:
    return Path(__file__).resolve().parents[2]


def load_config(path: Path) -> dict[str, Any]:
    with path.open("rb") as handle:
        config = tomllib.load(handle)
    for section in ("experiment", "data", "model", "output"):
        if section not in config:
            raise ValueError(f"Configuration is missing [{section}]")
    return config


def resolve_from_root(value: str | Path) -> Path:
    path = Path(value)
    return path if path.is_absolute() else repository_root() / path


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def stable_json(data: Any) -> str:
    return json.dumps(data, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def git_state() -> dict[str, Any]:
    root = repository_root()
    try:
        commit = subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=root, check=True,
            capture_output=True, text=True,
        ).stdout.strip()
        status = subprocess.run(
            ["git", "status", "--porcelain", "--untracked-files=no"], cwd=root, check=True,
            capture_output=True, text=True,
        ).stdout.splitlines()
        return {"commit": commit, "dirty": bool(status)}
    except (OSError, subprocess.CalledProcessError):
        return {"commit": None, "dirty": None}


def load_table(config: dict[str, Any]) -> tuple[pd.DataFrame, Path]:
    data_config = config["data"]
    path = resolve_from_root(data_config["path"])
    if not path.is_file():
        raise FileNotFoundError(
            f"Matched table not found: {path}\n"
            "Run src/extract_candidate_negatives.py first."
        )
    frame = pd.read_csv(path, sep="\t", dtype={"chrom": str, "strand": str})
    return frame, path


def sample_keys(frame: pd.DataFrame) -> pd.Series:
    return frame["pair_id"].astype(str) + "|" + frame["label"].astype(str)


def print_block(title: str, rows: list[tuple[str, object]]) -> None:
    print(title)
    width = max(len(label) for label, _ in rows) + 2
    for label, value in rows:
        print(f"  {label + ':':<{width}} {value}")
