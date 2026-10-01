#!/usr/bin/env python3
"""Build matched candidate-negative DRACH sites for the Beyond DRACH project.

"Candidate negative" means that a genomic DRACH site is absent from the
downloaded m6A-Atlas high-resolution table. It does *not* prove that the site is
unmethylated or assay-callable. The output is suitable for initial exploratory
visualization, with that limitation kept explicit.

Matching is deliberately strict and one-to-one:
  * same Ensembl gene
  * same strand
  * same region class (5' UTR, 3' UTR, exon, or intron)
  * same exact DRACH 5-mer
  * nearest genomic candidate, without candidate reuse

Intergenic and ambiguous multi-UTR positives are reported as unmatched in this
first version because they cannot be assigned the same-gene control required by
the agreed design.

Inputs:
  * m6A-Atlas hg38_CL_Tech.txt.gz (from src/download_m6a_atlas.py)
  * GRCh38 primary-assembly FASTA, plain or gzip-compressed
  * GENCODE GTF for the same GRCh38 assembly, plain or gzip-compressed

Only the Python standard library is required (Python 3.9+).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Iterator, TextIO


DRACH_RE = re.compile(r"(?=([AGT][AG]AC[ACT]))")
DRACH_FULL_RE = re.compile(r"[AGT][AG]AC[ACT]")
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
SUPPORTED_ATLAS_REGIONS = {
    "5'UTR/Exon": "five_prime_utr",
    "3'UTR/Exon": "three_prime_utr",
    "Exon": "exon",
    "Intron": "intron",
}


@dataclass(frozen=True)
class Positive:
    atlas_id: str
    chrom: str
    position: int
    strand: str
    gene_id: str
    gene_name: str
    atlas_annotation: str
    region_class: str | None
    motif: str | None
    sequence: str


@dataclass(frozen=True)
class Candidate:
    chrom: str
    position: int
    strand: str
    gene_id: str
    region_class: str
    motif: str
    sequence: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--atlas",
        type=Path,
        default=Path("raw_data/m6a_atlas/hg38_CL_Tech.txt.gz"),
        help="Downloaded m6A-Atlas table.",
    )
    parser.add_argument("--genome", type=Path, required=True, help="GRCh38 FASTA[.gz].")
    parser.add_argument("--gtf", type=Path, required=True, help="GENCODE GTF[.gz].")
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("derived_data/m6a_atlas/hela_clip_matched_samples.tsv"),
        help="Matched positive/candidate-negative TSV.",
    )
    parser.add_argument(
        "--unmatched-output",
        type=Path,
        default=Path("derived_data/m6a_atlas/hela_clip_unmatched_positives.tsv"),
        help="Positive sites for which no strict candidate was selected.",
    )
    return parser.parse_args()


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open("r", encoding="utf-8", newline="")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def central_drach(sequence: str) -> str | None:
    sequence = sequence.upper().replace("U", "T")
    if len(sequence) < 5:
        return None
    center = len(sequence) // 2
    motif = sequence[center - 2 : center + 3]
    return motif if DRACH_FULL_RE.fullmatch(motif) else None


def clean_gene_id(value: str) -> str:
    return value.strip().split(".", 1)[0]


def load_atlas(path: Path) -> tuple[list[Positive], set[tuple[str, int, str]]]:
    positives: list[Positive] = []
    all_known_sites: set[tuple[str, int, str]] = set()

    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "seqnames", "start", "strand", "SeqCont", "annotation",
            "Gene_Name", "Ensembl_ID", "ID", "Cell_Line", "Technique",
        }
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Atlas table is missing columns: {sorted(missing)}")

        for row in reader:
            chrom = row["seqnames"].strip()
            strand = row["strand"].strip()
            position = int(row["start"])
            all_known_sites.add((chrom, position, strand))

            if row["Cell_Line"] != "HeLa" or row["Technique"] != "m6A-CLIP-seq":
                continue

            annotation = row["annotation"].strip()
            sequence = row["SeqCont"].strip().upper().replace("U", "T")
            positives.append(
                Positive(
                    atlas_id=row["ID"].strip(),
                    chrom=chrom,
                    position=position,
                    strand=strand,
                    gene_id=clean_gene_id(row["Ensembl_ID"]),
                    gene_name=row["Gene_Name"].strip(),
                    atlas_annotation=annotation,
                    region_class=SUPPORTED_ATLAS_REGIONS.get(annotation),
                    motif=central_drach(sequence),
                    sequence=sequence,
                )
            )

    return positives, all_known_sites


def parse_gtf_attributes(text: str) -> dict[str, str]:
    return dict(re.findall(r'(\S+) "([^"]*)"', text))


def merge_intervals(intervals: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[list[int]] = []
    for start, end in sorted(intervals):
        if not merged or start > merged[-1][1] + 1:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return [(start, end) for start, end in merged]


def subtract_intervals(
    sources: Iterable[tuple[int, int]], masks: Iterable[tuple[int, int]]
) -> list[tuple[int, int]]:
    result: list[tuple[int, int]] = []
    merged_masks = merge_intervals(masks)
    for source_start, source_end in merge_intervals(sources):
        pieces = [(source_start, source_end)]
        for mask_start, mask_end in merged_masks:
            next_pieces = []
            for start, end in pieces:
                if mask_end < start or mask_start > end:
                    next_pieces.append((start, end))
                else:
                    if start < mask_start:
                        next_pieces.append((start, mask_start - 1))
                    if mask_end < end:
                        next_pieces.append((mask_end + 1, end))
            pieces = next_pieces
        result.extend(pieces)
    return result


def load_gene_regions(
    path: Path, wanted_gene_ids: set[str]
) -> dict[tuple[str, str], dict[str, object]]:
    genes: dict[tuple[str, str], dict[str, object]] = {}
    transcripts: dict[tuple[str, str, str], dict[str, list[tuple[int, int]]]] = {}
    with open_text(path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue
            chrom, _, feature, start, end, _, strand, _, attributes_text = fields
            attributes = parse_gtf_attributes(attributes_text)
            gene_id = clean_gene_id(attributes.get("gene_id", ""))
            if gene_id not in wanted_gene_ids:
                continue
            key = (gene_id, strand)
            record = genes.setdefault(
                key,
                {
                    "chrom": chrom,
                    "gene": [],
                    "exon": [],
                    "five_prime_utr": [],
                    "three_prime_utr": [],
                },
            )
            normalized_feature = feature.lower()
            if normalized_feature in {"gene", "exon"}:
                record[normalized_feature].append((int(start), int(end)))
            elif normalized_feature in {"utr", "cds"}:
                transcript_id = attributes.get("transcript_id", "")
                if transcript_id:
                    transcript = transcripts.setdefault(
                        (gene_id, strand, transcript_id), {"utr": [], "cds": []}
                    )
                    transcript[normalized_feature].append((int(start), int(end)))

    # GENCODE v50 uses the generic feature name "UTR". Classify each UTR
    # relative to that transcript's CDS boundary, respecting transcript strand.
    for (gene_id, strand, _), transcript in transcripts.items():
        if not transcript["cds"]:
            continue
        cds_start = min(start for start, _ in transcript["cds"])
        cds_end = max(end for _, end in transcript["cds"])
        record = genes[(gene_id, strand)]
        for start, end in transcript["utr"]:
            if end < cds_start:
                region = "five_prime_utr" if strand == "+" else "three_prime_utr"
            elif start > cds_end:
                region = "three_prime_utr" if strand == "+" else "five_prime_utr"
            else:
                continue
            record[region].append((start, end))

    for record in genes.values():
        exons = merge_intervals(record["exon"])
        utrs = merge_intervals(record["five_prime_utr"] + record["three_prime_utr"])
        record["five_prime_utr"] = merge_intervals(record["five_prime_utr"])
        record["three_prime_utr"] = merge_intervals(record["three_prime_utr"])
        record["exon"] = subtract_intervals(exons, utrs)
        gene_spans = merge_intervals(record["gene"])
        record["intron"] = subtract_intervals(gene_spans, exons)
    return genes


def region_classes_at_position(record: dict[str, object], position: int) -> list[str]:
    """Return GENCODE region classes containing a 1-based genomic position."""
    classes = []
    for region_class in ("five_prime_utr", "three_prime_utr", "exon", "intron"):
        if any(start <= position <= end for start, end in record[region_class]):
            classes.append(region_class)
    return classes


def assign_gencode_regions(
    positives: list[Positive],
    gene_regions: dict[tuple[str, str], dict[str, object]],
) -> list[Positive]:
    """Assign positives using the same GENCODE regions used for candidates."""
    assigned = []
    for positive in positives:
        record = gene_regions.get((positive.gene_id, positive.strand))
        classes = [] if record is None or record["chrom"] != positive.chrom else (
            region_classes_at_position(record, positive.position)
        )
        assigned.append(
            Positive(
                atlas_id=positive.atlas_id,
                chrom=positive.chrom,
                position=positive.position,
                strand=positive.strand,
                gene_id=positive.gene_id,
                gene_name=positive.gene_name,
                atlas_annotation=positive.atlas_annotation,
                region_class=classes[0] if len(classes) == 1 else None,
                motif=positive.motif,
                sequence=positive.sequence,
            )
        )
    return assigned


def fasta_records(path: Path) -> Iterator[tuple[str, str]]:
    with open_text(path) as handle:
        name: str | None = None
        chunks: list[str] = []
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name is not None:
            yield name, "".join(chunks).upper()


def sequence_window(chrom_sequence: str, position: int, strand: str) -> str | None:
    start = position - 51
    end = position + 50
    if start < 0 or end > len(chrom_sequence):
        return None
    window = chrom_sequence[start:end]
    return window if strand == "+" else reverse_complement(window)


def enumerate_candidates(
    genome_path: Path,
    gene_regions: dict[tuple[str, str], dict[str, object]],
    all_known_sites: set[tuple[str, int, str]],
) -> dict[tuple[str, str, str], list[Candidate]]:
    by_chrom: dict[str, list[tuple[str, str, dict[str, object]]]] = defaultdict(list)
    for (gene_id, strand), record in gene_regions.items():
        by_chrom[str(record["chrom"])].append((gene_id, strand, record))

    candidates: dict[tuple[str, str, str], list[Candidate]] = defaultdict(list)
    for chrom, chrom_sequence in fasta_records(genome_path):
        for gene_id, strand, record in by_chrom.get(chrom, []):
            seen: set[int] = set()
            for region_class in ("five_prime_utr", "three_prime_utr", "exon", "intron"):
                for start, end in record[region_class]:
                    genomic = chrom_sequence[start - 1 : end]
                    transcript = genomic if strand == "+" else reverse_complement(genomic)
                    for match in DRACH_RE.finditer(transcript):
                        offset = match.start()
                        position = start + offset + 2 if strand == "+" else end - offset - 2
                        site_key = (chrom, position, strand)
                        classes = region_classes_at_position(record, position)
                        if (
                            site_key in all_known_sites
                            or position in seen
                            or classes != [region_class]
                        ):
                            continue
                        window = sequence_window(chrom_sequence, position, strand)
                        if window is None:
                            continue
                        motif = central_drach(window)
                        if motif is None:
                            continue
                        seen.add(position)
                        candidate = Candidate(
                            chrom=chrom,
                            position=position,
                            strand=strand,
                            gene_id=gene_id,
                            region_class=region_class,
                            motif=motif,
                            sequence=window,
                        )
                        candidates[(gene_id, region_class, motif)].append(candidate)
    return candidates


def match_candidates(
    positives: list[Positive],
    candidates: dict[tuple[str, str, str], list[Candidate]],
) -> tuple[list[tuple[Positive, Candidate]], list[tuple[Positive, str]]]:
    matched: list[tuple[Positive, Candidate]] = []
    unmatched: list[tuple[Positive, str]] = []
    used: set[tuple[str, int, str]] = set()

    for positive in sorted(positives, key=lambda item: (item.gene_id, item.position)):
        if positive.region_class is None:
            unmatched.append((positive, "no_unique_gencode_region"))
            continue
        if positive.motif is None:
            unmatched.append((positive, "central_sequence_is_not_DRACH"))
            continue
        key = (positive.gene_id, positive.region_class, positive.motif)
        available = [
            candidate
            for candidate in candidates.get(key, [])
            if (candidate.chrom, candidate.position, candidate.strand) not in used
            and candidate.strand == positive.strand
        ]
        if not available:
            unmatched.append((positive, "no_strict_matched_candidate"))
            continue
        selected = min(
            available,
            key=lambda candidate: (abs(candidate.position - positive.position), candidate.position),
        )
        used.add((selected.chrom, selected.position, selected.strand))
        matched.append((positive, selected))
    return matched, unmatched


def write_outputs(
    output_path: Path,
    unmatched_path: Path,
    matched: list[tuple[Positive, Candidate]],
    unmatched: list[tuple[Positive, str]],
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    unmatched_path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "pair_id", "label", "label_definition", "atlas_id", "chrom", "position",
        "strand", "gene_id", "gene_name", "atlas_annotation", "region_class",
        "drach_5mer", "sequence_101nt", "distance_to_paired_positive",
    ]
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for index, (positive, candidate) in enumerate(matched, start=1):
            pair_id = f"pair_{index:06d}"
            common = {
                "pair_id": pair_id,
                "gene_name": positive.gene_name,
                "atlas_annotation": positive.atlas_annotation,
            }
            writer.writerow(
                {
                    **common,
                    "label": "positive",
                    "label_definition": "exclusive HeLa m6A-CLIP-seq record in m6A-Atlas",
                    "atlas_id": positive.atlas_id,
                    "chrom": positive.chrom,
                    "position": positive.position,
                    "strand": positive.strand,
                    "gene_id": positive.gene_id,
                    "region_class": positive.region_class,
                    "drach_5mer": positive.motif,
                    "sequence_101nt": positive.sequence,
                    "distance_to_paired_positive": 0,
                }
            )
            writer.writerow(
                {
                    **common,
                    "label": "candidate_negative",
                    "label_definition": "DRACH absent from downloaded m6A-Atlas table; not assay-confirmed negative",
                    "atlas_id": "",
                    "chrom": candidate.chrom,
                    "position": candidate.position,
                    "strand": candidate.strand,
                    "gene_id": candidate.gene_id,
                    "region_class": candidate.region_class,
                    "drach_5mer": candidate.motif,
                    "sequence_101nt": candidate.sequence,
                    "distance_to_paired_positive": abs(candidate.position - positive.position),
                }
            )

    unmatched_fields = [
        "atlas_id", "chrom", "position", "strand", "gene_id", "gene_name",
        "atlas_annotation", "region_class", "drach_5mer", "reason",
    ]
    with unmatched_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=unmatched_fields, delimiter="\t")
        writer.writeheader()
        for positive, reason in unmatched:
            writer.writerow(
                {
                    "atlas_id": positive.atlas_id,
                    "chrom": positive.chrom,
                    "position": positive.position,
                    "strand": positive.strand,
                    "gene_id": positive.gene_id,
                    "gene_name": positive.gene_name,
                    "atlas_annotation": positive.atlas_annotation,
                    "region_class": positive.region_class or "",
                    "drach_5mer": positive.motif or "",
                    "reason": reason,
                }
            )


def main() -> int:
    args = parse_args()
    try:
        for path in (args.atlas, args.genome, args.gtf):
            if not path.is_file():
                raise FileNotFoundError(path)
        positives, all_known_sites = load_atlas(args.atlas)
        wanted_genes = {positive.gene_id for positive in positives if positive.gene_id}
        gene_regions = load_gene_regions(args.gtf, wanted_genes)
        positives = assign_gencode_regions(positives, gene_regions)
        candidates = enumerate_candidates(args.genome, gene_regions, all_known_sites)
        matched, unmatched = match_candidates(positives, candidates)
        write_outputs(args.output, args.unmatched_output, matched, unmatched)
    except (OSError, ValueError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1

    print(f"Exclusive HeLa m6A-CLIP positives: {len(positives):,}")
    print(f"Strict one-to-one matched pairs:    {len(matched):,}")
    print(f"Unmatched positives:                {len(unmatched):,}")
    print(f"Matched output:   {args.output.resolve()}")
    print(f"Unmatched report: {args.unmatched_output.resolve()}")
    print("All negative labels are candidate negatives, not confirmed unmethylated sites.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
