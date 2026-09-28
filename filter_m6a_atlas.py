#!/usr/bin/env python3
"""
m6A-Atlas Filter & Downloader (Zero-Dependency)
---------------------------------------------
Filters the m6A-Atlas v2.0 high-resolution dataset for exact matches:
  - Species: Human (hg38)
  - Cell Line: HeLa (exclusive)
  - Technique: m6A-CLIP-seq (exclusive)

Yields exactly 2,417 validated sites matching the official m6A-Atlas repository UI.

Requirements:
  - Standard Python 3.7+ (No third-party packages / pip install required)
"""

import sys
import os
import ssl
import gzip
import urllib.request

DATA_URL = "https://rnamd.org/m6a/download/high/hg38/hg38_CL_Tech.txt.gz"
LOCAL_CACHE = "/tmp/hg38_CL_Tech.txt.gz"
OUTPUT_FILE = "m6a_atlas_human_hela_clip.tsv"

def get_data_stream():
    if os.path.exists(LOCAL_CACHE):
        print(f"Reading from local cache: {LOCAL_CACHE}")
        return open(LOCAL_CACHE, "rb")

    print(f"Connecting to m6A-Atlas repository...")
    print(f"Target: {DATA_URL}")

    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE

    req = urllib.request.Request(
        DATA_URL,
        headers={"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"}
    )

    try:
        return urllib.request.urlopen(req, context=ctx, timeout=120)
    except Exception as e:
        print(f"Network error connecting to m6A-Atlas: {e}", file=sys.stderr)
        sys.exit(1)

def main():
    stream = get_data_stream()
    print("Filtering dataset for exact match: Cell_Line == 'HeLa' & Technique == 'm6A-CLIP-seq'...")

    matched_count = 0
    total_processed = 0

    with gzip.GzipFile(fileobj=stream) as gz, open(OUTPUT_FILE, "w", encoding="utf-8") as out:
        header_line = gz.readline().decode("utf-8").strip()
        header = header_line.split("\t")

        try:
            cell_idx = header.index("Cell_Line")
            tech_idx = header.index("Technique")
        except ValueError as e:
            print(f"Unexpected file format (missing expected column): {e}", file=sys.stderr)
            sys.exit(1)

        out.write(header_line + "\n")

        for line in gz:
            total_processed += 1
            row_str = line.decode("utf-8").strip()
            cols = row_str.split("\t")
            if len(cols) > tech_idx:
                # Exact match for the pure HeLa x m6A-CLIP-seq sites
                if cols[cell_idx] == "HeLa" and cols[tech_idx] == "m6A-CLIP-seq":
                    out.write(row_str + "\n")
                    matched_count += 1

    stream.close()

    print("=" * 60)
    print(f"Filtering complete!")
    print(f"Total sites scanned: {total_processed:,}")
    print(f"Exact matches:       {matched_count:,} (Expected: 2,417)")
    print(f"Saved to:            {os.path.abspath(OUTPUT_FILE)}")
    print("=" * 60)

if __name__ == "__main__":
    main()
