#!/usr/bin/env python3
"""Download and inspect the m6A-Atlas v2 human high-resolution dataset.

This is the shared starting point for the Beyond DRACH project. It deliberately
does not select HeLa, choose an assay, or create positive/negative samples.
Those filtering decisions should be made separately after the raw data and its
metadata have been inspected by the team.

Only the Python standard library is required (Python 3.9+).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import sys
import tempfile
import urllib.error
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path


DATA_URL = "https://rnamd.org/m6a/download/high/hg38/hg38_CL_Tech.txt.gz"
DEFAULT_OUTPUT_DIR = Path("raw_data/m6a_atlas")
RAW_FILENAME = "hg38_CL_Tech.txt.gz"
MANIFEST_FILENAME = "hg38_CL_Tech.manifest.json"
SUMMARY_FILENAME = "hg38_CL_Tech.inspection.json"
USER_AGENT = "Beyond-DRACH-data-setup/1.0"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Download the unmodified m6A-Atlas v2 human high-resolution "
            "cell-line dataset and summarize its metadata."
        )
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help=f"Directory for local data and metadata (default: {DEFAULT_OUTPUT_DIR})",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Replace an existing raw download after fetching a complete new copy.",
    )
    return parser.parse_args()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download_raw(url: str, destination: Path, force: bool) -> dict[str, object]:
    """Download to a temporary file, validate gzip, then atomically install it."""
    if destination.exists() and not force:
        print(f"Raw download already exists; leaving it unchanged: {destination}")
        return {
            "downloaded_now": False,
            "downloaded_at_utc": None,
            "http_status": None,
            "content_type": None,
            "etag": None,
            "last_modified": None,
        }

    destination.parent.mkdir(parents=True, exist_ok=True)
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    temporary_path: Path | None = None

    try:
        with urllib.request.urlopen(request, timeout=120) as response:
            status = response.getcode()
            headers = response.headers
            with tempfile.NamedTemporaryFile(
                mode="wb",
                prefix=f".{destination.name}.",
                suffix=".part",
                dir=destination.parent,
                delete=False,
            ) as temporary:
                temporary_path = Path(temporary.name)
                while chunk := response.read(1024 * 1024):
                    temporary.write(chunk)

        if not temporary_path or temporary_path.stat().st_size == 0:
            raise RuntimeError("The server returned an empty file.")

        with gzip.open(temporary_path, "rb") as compressed:
            compressed.read(1)

        os.replace(temporary_path, destination)
        temporary_path = None
        return {
            "downloaded_now": True,
            "downloaded_at_utc": datetime.now(timezone.utc).isoformat(),
            "http_status": status,
            "content_type": headers.get("Content-Type"),
            "etag": headers.get("ETag"),
            "last_modified": headers.get("Last-Modified"),
        }
    finally:
        if temporary_path and temporary_path.exists():
            temporary_path.unlink()


def inspect_raw(path: Path) -> dict[str, object]:
    """Describe the downloaded table without producing a filtered derivative."""
    row_count = 0
    malformed_row_count = 0
    cell_lines: Counter[str] = Counter()
    techniques: Counter[str] = Counter()
    cell_line_techniques: Counter[str] = Counter()

    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration as error:
            raise ValueError("The downloaded gzip contains an empty table.") from error

        required_columns = ("Cell_Line", "Technique")
        missing = [column for column in required_columns if column not in header]
        if missing:
            raise ValueError(f"Missing expected column(s): {', '.join(missing)}")

        cell_index = header.index("Cell_Line")
        technique_index = header.index("Technique")

        for row in reader:
            row_count += 1
            if len(row) != len(header):
                malformed_row_count += 1
                continue
            cell_line = row[cell_index].strip() or "<empty>"
            technique = row[technique_index].strip() or "<empty>"
            cell_lines[cell_line] += 1
            techniques[technique] += 1
            cell_line_techniques[f"{cell_line} | {technique}"] += 1

    return {
        "inspected_at_utc": datetime.now(timezone.utc).isoformat(),
        "header": header,
        "column_count": len(header),
        "data_row_count": row_count,
        "malformed_row_count": malformed_row_count,
        "counts_by_cell_line": dict(sorted(cell_lines.items())),
        "counts_by_technique": dict(sorted(techniques.items())),
        "counts_by_cell_line_and_technique": dict(
            sorted(cell_line_techniques.items())
        ),
    }


def write_json(path: Path, payload: dict[str, object]) -> None:
    temporary = path.with_name(f".{path.name}.tmp")
    try:
        with temporary.open("w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, sort_keys=True)
            handle.write("\n")
        os.replace(temporary, path)
    finally:
        if temporary.exists():
            temporary.unlink()


def main() -> int:
    args = parse_args()
    output_dir = args.output_dir.expanduser().resolve()
    raw_path = output_dir / RAW_FILENAME
    manifest_path = output_dir / MANIFEST_FILENAME
    summary_path = output_dir / SUMMARY_FILENAME

    try:
        download_metadata = download_raw(DATA_URL, raw_path, args.force)
        checksum = sha256_file(raw_path)
        inspection = inspect_raw(raw_path)
    except (OSError, ValueError, RuntimeError, urllib.error.URLError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1

    manifest = {
        "source": "m6A-Atlas v2.0",
        "source_url": DATA_URL,
        "genome_assembly_as_published": "hg38",
        "local_filename": RAW_FILENAME,
        "file_size_bytes": raw_path.stat().st_size,
        "sha256": checksum,
        **download_metadata,
    }
    write_json(manifest_path, manifest)
    write_json(summary_path, inspection)

    print(f"Raw data:   {raw_path}")
    print(f"SHA-256:    {checksum}")
    print(f"Rows:       {inspection['data_row_count']:,}")
    print(f"Manifest:   {manifest_path}")
    print(f"Inspection: {summary_path}")
    print("No filtering or positive/negative labeling was performed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
