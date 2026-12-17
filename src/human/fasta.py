"""Combine four DeepM6ASeq FASTA files into a HeLa-style sample table."""

import argparse
import csv
import re
from pathlib import Path
from tempfile import TemporaryDirectory

COLUMNS = [
    "pair_id",
    "label",
    "label_definition",
    "atlas_id",
    "chrom",
    "position",
    "strand",
    "gene_id",
    "gene_name",
    "atlas_annotation",
    "region_class",
    "drach_5mer",
    "sequence_101nt",
    "distance_to_paired_positive",
    "split",
    "transcript_id",
    "fasta_header",
]
LOCUS = re.compile(r"(.+):(\d+)-(\d+)\(([+-])\)")
DRACH = re.compile(r"[AGT][AG]AC[ACT]")


def records(path):
    header = None
    sequence = []
    with path.open(encoding="utf-8-sig") as stream:
        for line_number, line in enumerate(stream, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(sequence)
                header = line[1:]
                sequence = []
            elif header is None:
                raise ValueError(f"{path}:{line_number}: sequence before first header")
            else:
                sequence.append(line)
    if header is not None:
        yield header, "".join(sequence)


def parse_record(header, sequence):
    prefix, _, location = header.rpartition("::")
    fields = prefix.split(";")
    match = LOCUS.fullmatch(location)
    if not match or len(fields) < 2 or not fields[1]:
        raise ValueError(f"Invalid DeepM6ASeq header: {header}")
    chrom, start, end, strand = match.groups()
    if int(end) - int(start) != 101 or len(sequence) != 101:
        raise ValueError(f"Expected a 101-nt sequence and interval: {header}")
    motif = sequence[48:53].upper().replace("U", "T")
    return {
        "pair_id": fields[1],
        "chrom": chrom,
        "position": int(start) + 51,
        "strand": strand,
        "sequence_101nt": sequence,
        "drach_5mer": motif if DRACH.fullmatch(motif) else "",
        "transcript_id": fields[2] if len(fields) > 2 else "",
        "fasta_header": header,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for split in ("train", "test"):
        for group in ("pos", "neg"):
            parser.add_argument(f"--{split}-{group}", required=True, type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    files = [
        ("train", args.train_pos, args.train_neg),
        ("test", args.test_pos, args.test_neg),
    ]
    if any(
        args.out.resolve() in (pos.resolve(), neg.resolve()) for _, pos, neg in files
    ):
        parser.error("Output path must differ from the input paths.")
    count = 0
    with TemporaryDirectory(dir=args.out.parent) as tmp:
        staged = Path(tmp) / "samples.tsv"
        with staged.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=COLUMNS, delimiter="\t")
            writer.writeheader()
            for split, pos, neg in files:
                positives = {}
                for label, path in (("positive", pos), ("negative", neg)):
                    for header, sequence in records(path):
                        row = parse_record(header, sequence)
                        pair = row["pair_id"]
                        chrom, position = row["chrom"], row["position"]
                        if label == "positive":
                            if pair in positives:
                                raise ValueError(
                                    f"{path}: duplicate positive pair ID {pair}"
                                )
                            positives[pair] = (chrom, position)
                            distance = 0
                        else:
                            partner = positives.get(pair)
                            distance = (
                                abs(position - partner[1])
                                if partner and partner[0] == chrom
                                else ""
                            )
                        writer.writerow(
                            dict(
                                row,
                                split=split,
                                label="positive"
                                if label == "positive"
                                else "candidate_negative",
                                label_definition=f"DeepM6ASeq {label} FASTA record",
                                distance_to_paired_positive=distance,
                            )
                        )
                        count += 1
        staged.replace(args.out)
    print(f"Wrote {count:,} records to {args.out}")


if __name__ == "__main__":
    main()
