"""Extract 201-nt windows for the existing matched HeLa sites."""

import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from extract_candidate_negatives import fasta_records, reverse_complement


def read_tsv(path):
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames, list(reader)


def write_tsv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def extract(matched, reference, manifest):
    genome = json.loads(manifest.read_text())["files"]["genome"]
    with reference.open("rb") as handle:
        actual_sha = hashlib.file_digest(handle, "sha256").hexdigest()
    if actual_sha != genome["sha256"]:
        raise ValueError("Reference FASTA checksum differs from the GENCODE manifest.")

    fields, rows = read_tsv(matched)
    by_chromosome = defaultdict(list)
    keys = set()
    for row in rows:
        key = f"{row['pair_id']}|{row['label']}"
        if key in keys:
            raise ValueError(f"Duplicate sample key: {key}")
        keys.add(key)
        if row["strand"] not in {"+", "-"} or int(row["position"]) < 1:
            raise ValueError(f"Invalid coordinate or strand: {key}")
        row.update(sample_key=key, sequence_201nt="", extraction_status="")
        by_chromosome[row["chrom"]].append(row)
    if not rows:
        raise ValueError("The matched table is empty.")

    # Saigen preserves inputs by hash. Give the FASTA reader its gzip suffix.
    with TemporaryDirectory() as scratch:
        fasta = Path(scratch) / "reference.fa.gz"
        fasta.symlink_to(reference.resolve())
        for chromosome, sequence in fasta_records(fasta):
            chromosome_rows = by_chromosome.pop(chromosome, [])
            for row in chromosome_rows:
                center = int(row["position"]) - 1
                start, end = center - 100, center + 101
                if start < 0 or end > len(sequence):
                    row["extraction_status"] = "out_of_bounds"
                    continue
                window = sequence[start:end]
                if row["strand"] == "-":
                    window = reverse_complement(window)
                row["sequence_201nt"] = window
                if window[50:151] != row["sequence_101nt"]:
                    row["extraction_status"] = "center_mismatch"
                elif set(window) - set("ACGT"):
                    row["extraction_status"] = "ambiguous_bases"
                else:
                    row["extraction_status"] = "ok"
            if not by_chromosome:
                break
    if by_chromosome:
        raise ValueError(f"Reference lacks chromosomes in the matched table: {sorted(by_chromosome)}")

    extended_fields = [*fields, "sample_key", "sequence_201nt", "extraction_status"]
    write_tsv(Path("extended_windows.tsv"), extended_fields, rows)
    issue_fields = ["sample_key", "pair_id", "label", "chrom", "position", "strand", "extraction_status"]
    issues = [{col: row[col] for col in issue_fields} for row in rows if row["extraction_status"] != "ok"]
    write_tsv(Path("extraction_issues.tsv"), issue_fields, issues)
    print(f"Extracted {len(rows)} sites. Flagged {len(issues)} for QC.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matched", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("manifest", type=Path)
    args = parser.parse_args()
    extract(args.matched, args.reference, args.manifest)
