from __future__ import annotations

import argparse
import importlib.metadata
import tomllib
from pathlib import Path

import numpy as np
import torch
from transformers import AutoModelForMaskedLM, AutoTokenizer

from src.experiments.common import (
    load_table,
    print_block,
    resolve_from_root,
    sample_keys,
    sha256_file,
    write_json,
)
from src.experiments.validate_dataset import validate_dataset


def load_embedding_config(path: Path) -> dict:
    with path.open("rb") as handle:
        config = tomllib.load(handle)
    for section in ("experiment", "data", "model", "output"):
        if section not in config:
            raise ValueError(f"Configuration is missing [{section}]")
    return config


def create_embeddings(config_path: Path) -> Path:
    config = load_embedding_config(config_path)
    frame, data_path = load_table(config)
    dataset_summary = validate_dataset(frame, config, data_path)
    model_config = config["model"]
    model_id = str(model_config["model_id"])
    revision = str(model_config["revision"])
    if len(revision) != 40:
        raise ValueError("Model revision must be a full immutable 40-character commit SHA")
    if model_config["device"] != "cpu":
        raise ValueError("The canonical embedding build currently requires device='cpu'")

    ordered = frame.assign(sample_key=sample_keys(frame)).sort_values("sample_key").reset_index(drop=True)
    sequences = ordered[str(config["data"]["sequence_column"])].tolist()
    torch.set_num_threads(1)
    torch.manual_seed(int(config["experiment"]["seed"]))
    torch.use_deterministic_algorithms(True)
    tokenizer = AutoTokenizer.from_pretrained(
        model_id, revision=revision, trust_remote_code=True
    )
    model = AutoModelForMaskedLM.from_pretrained(
        model_id,
        revision=revision,
        trust_remote_code=True,
        use_safetensors=True,
    ).to("cpu")
    model.eval()

    batch_size = int(model_config["batch_size"])
    max_length = int(model_config["max_token_length"])
    embedding_batches: list[np.ndarray] = []
    attention_batches: list[np.ndarray] = []
    token_lengths: list[int] = []
    with torch.inference_mode():
        for start in range(0, len(sequences), batch_size):
            batch = sequences[start : start + batch_size]
            tokens = tokenizer(
                batch,
                return_tensors="pt",
                padding=True,
                truncation=True,
                max_length=max_length,
            )
            attention_mask = tokens["attention_mask"].bool()
            token_lengths.extend(attention_mask.sum(dim=1).tolist())
            outputs = model(
                input_ids=tokens["input_ids"],
                attention_mask=attention_mask,
                encoder_attention_mask=attention_mask,
                output_hidden_states=True,
            )
            hidden = outputs.hidden_states[-1]
            if model_config["pooling"] == "attention_mask_mean":
                mask = attention_mask.unsqueeze(-1)
                hidden = (hidden * mask).sum(dim=1) / mask.sum(dim=1)
            elif model_config["pooling"] == "token_level":
                attention_batches.append(attention_mask.cpu().numpy())
            else:
                raise ValueError(f"Unsupported pooling mode: {model_config['pooling']}")
            embedding_batches.append(hidden.cpu().numpy().astype(np.float32, copy=False))

    embeddings = np.concatenate(embedding_batches, axis=0)
    expected_dimensions = 3 if model_config["pooling"] == "token_level" else 2
    if embeddings.shape[0] != len(ordered) or embeddings.ndim != expected_dimensions:
        raise RuntimeError(f"Unexpected embedding shape: {embeddings.shape}")
    if not np.isfinite(embeddings).all():
        raise ValueError("Embedding matrix contains non-finite values")
    if max(token_lengths) >= max_length:
        raise ValueError("At least one sequence reached the token truncation limit")

    output_path = resolve_from_root(config["output"]["path"])
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_arrays = {
        "sample_keys": ordered["sample_key"].to_numpy(dtype=str),
        "embeddings": embeddings,
    }
    if attention_batches:
        output_arrays["attention_mask"] = np.concatenate(attention_batches, axis=0)
    np.savez_compressed(output_path, **output_arrays)
    manifest = {
        "dataset": dataset_summary,
        "embedding_sha256": sha256_file(output_path),
        "model_id": model_id,
        "model_revision": revision,
        "model_license": "cc-by-nc-sa-4.0",
        "pooling": str(model_config["pooling"]),
        "includes_special_tokens_in_mean": True,
        "rows": len(ordered),
        "dimensions": list(embeddings.shape[1:]),
        "token_length_min": min(token_lengths),
        "token_length_max": max(token_lengths),
        "dtype": str(embeddings.dtype),
        "label_independent": True,
        "config": str(config_path),
        "generator_sha256": sha256_file(Path(__file__)),
        "runtime": {
            "torch": importlib.metadata.version("torch"),
            "transformers": importlib.metadata.version("transformers"),
            "tokenizers": importlib.metadata.version("tokenizers"),
        },
    }
    manifest_path = output_path.with_suffix(".manifest.json")
    write_json(manifest_path, manifest)
    print_block(
        "Frozen embeddings",
        [
            ("model", model_id),
            ("revision", revision),
            ("pooling", model_config["pooling"]),
            ("matrix", " × ".join(f"{value:,}" for value in embeddings.shape)),
            ("token length", f"{min(token_lengths)}–{max(token_lengths)}"),
            ("output", output_path),
            ("manifest", manifest_path),
        ],
    )
    return output_path


def main() -> None:
    parser = argparse.ArgumentParser(description="Create frozen Nucleotide Transformer embeddings")
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    create_embeddings(args.config)


if __name__ == "__main__":
    main()
