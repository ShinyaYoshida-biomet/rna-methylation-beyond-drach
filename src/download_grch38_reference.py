#!/usr/bin/env python3
"""Download the matched GENCODE v50 GRCh38 reference files.

The script downloads the GRCh38 primary-assembly genome FASTA and the GENCODE
v50 basic annotation restricted to that same primary assembly. Files remain
gzip-compressed because src/extract_candidate_negatives.py streams gzip directly.

Only the Python standard library is required (Python 3.9+).
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import sys
import tempfile
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path


RELEASE = "50"
BASE_URL = f"https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_{RELEASE}"
FILES = {
    "genome": {
        "filename": "GRCh38.primary_assembly.genome.fa.gz",
        "url": f"{BASE_URL}/GRCh38.primary_assembly.genome.fa.gz",
    },
    "annotation": {
        "filename": "gencode.v50.primary_assembly.basic.annotation.gtf.gz",
        "url": f"{BASE_URL}/gencode.v50.primary_assembly.basic.annotation.gtf.gz",
    },
}
DEFAULT_OUTPUT_DIR = Path("raw_data/reference/gencode_v50")
MANIFEST_FILENAME = "gencode_v50_grch38_reference.manifest.json"
USER_AGENT = "Beyond-DRACH-reference-setup/1.0"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Download the GENCODE v50 GRCh38 primary-assembly FASTA and "
            "matching basic GTF annotation."
        )
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help=f"Destination directory (default: {DEFAULT_OUTPUT_DIR})",
    )
    parser.add_argument(
        "--only",
        choices=("genome", "annotation"),
        help="Download only one component; the default downloads both.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Replace existing files after complete replacement copies are fetched.",
    )
    return parser.parse_args()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def validate_gzip(path: Path) -> None:
    with gzip.open(path, "rb") as handle:
        handle.read(1)


def download(url: str, destination: Path, force: bool) -> dict[str, object]:
    if destination.exists() and not force:
        validate_gzip(destination)
        print(f"Existing file retained: {destination}")
        return {
            "downloaded_now": False,
            "downloaded_at_utc": None,
            "http_status": None,
            "content_type": None,
            "content_length_header": None,
            "etag": None,
            "last_modified": None,
        }

    destination.parent.mkdir(parents=True, exist_ok=True)
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    temporary_path: Path | None = None

    try:
        with urllib.request.urlopen(request, timeout=180) as response:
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
                downloaded = 0
                while chunk := response.read(8 * 1024 * 1024):
                    temporary.write(chunk)
                    downloaded += len(chunk)
                    print(
                        f"\r{destination.name}: {downloaded / (1024 * 1024):,.1f} MiB",
                        end="",
                        flush=True,
                    )
                print()

        if not temporary_path or temporary_path.stat().st_size == 0:
            raise RuntimeError(f"The server returned an empty file for {url}")
        validate_gzip(temporary_path)
        os.replace(temporary_path, destination)
        temporary_path = None
        return {
            "downloaded_now": True,
            "downloaded_at_utc": datetime.now(timezone.utc).isoformat(),
            "http_status": status,
            "content_type": headers.get("Content-Type"),
            "content_length_header": headers.get("Content-Length"),
            "etag": headers.get("ETag"),
            "last_modified": headers.get("Last-Modified"),
        }
    finally:
        if temporary_path and temporary_path.exists():
            temporary_path.unlink()


def main() -> int:
    args = parse_args()
    output_dir = args.output_dir.expanduser().resolve()
    selected = (args.only,) if args.only else tuple(FILES)
    manifest_path = output_dir / MANIFEST_FILENAME

    if manifest_path.exists():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            manifest = {}
    else:
        manifest = {}

    manifest.update(
        {
            "source": "GENCODE",
            "release": RELEASE,
            "assembly": "GRCh38 primary assembly",
            "release_page": "https://www.gencodegenes.org/human/",
            "files": manifest.get("files", {}),
        }
    )

    try:
        for component in selected:
            specification = FILES[component]
            destination = output_dir / str(specification["filename"])
            print(f"Source: {specification['url']}")
            response_metadata = download(
                str(specification["url"]), destination, args.force
            )
            checksum = sha256_file(destination)
            manifest["files"][component] = {
                "source_url": specification["url"],
                "local_filename": destination.name,
                "file_size_bytes": destination.stat().st_size,
                "sha256": checksum,
                **response_metadata,
            }
            print(f"SHA-256: {checksum}")
    except (OSError, RuntimeError, urllib.error.URLError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1

    output_dir.mkdir(parents=True, exist_ok=True)
    temporary_manifest = manifest_path.with_name(f".{manifest_path.name}.tmp")
    try:
        temporary_manifest.write_text(
            json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        os.replace(temporary_manifest, manifest_path)
    finally:
        if temporary_manifest.exists():
            temporary_manifest.unlink()

    print(f"Manifest: {manifest_path}")
    print("Reference files remain local and are excluded from Git.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
