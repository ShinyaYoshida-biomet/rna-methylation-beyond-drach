"""Select complete matched pairs and check leakage for both window lengths."""

import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

from extend_hela_windows import read_tsv, write_tsv


def cross_fold_diagnostics(rows, length):
    by_sequence = defaultdict(set)
    by_chromosome = defaultdict(list)
    for row in rows:
        by_sequence[row[f"sequence_{length}nt"]].add(row["fold"])
        by_chromosome[row["chrom"]].append(row)

    overlap_pairs = 0
    same_strand_pairs = 0
    participating_sites = set()
    for chromosome_rows in by_chromosome.values():
        active = []
        for row in sorted(chromosome_rows, key=lambda r: int(r["position"])):
            center = int(row["position"])
            # Equal-length closed intervals overlap when centers are < length apart.
            active = [other for other in active if center - int(other["position"]) < length]
            for other in active:
                if row["fold"] != other["fold"]:
                    overlap_pairs += 1
                    same_strand_pairs += row["strand"] == other["strand"]
                    participating_sites.update((row["sample_key"], other["sample_key"]))
            active.append(row)
    return {
        "exact_oriented_sequence_groups_shared_across_folds": sum(len(folds) > 1 for folds in by_sequence.values()),
        "genomic_interval_overlap_pairs_across_folds": overlap_pairs,
        "same_strand_overlap_pairs_across_folds": same_strand_pairs,
        "sites_in_cross_fold_overlaps": len(participating_sites),
    }


def qc(extended, fold_path):
    fields, rows = read_tsv(extended)
    fold_fields, folds = read_tsv(fold_path)
    fold_by_key = {row["sample_key"]: row for row in folds}
    if len(fold_by_key) != len(folds) or set(fold_by_key) != {row["sample_key"] for row in rows}:
        raise ValueError("Saved folds do not cover exactly the extracted samples.")
    if len({row["sample_key"] for row in rows}) != len(rows):
        raise ValueError("Duplicate extracted sample keys.")
    if {row["fold"] for row in folds} != set(map(str, range(5))):
        raise ValueError("Expected the original five folds numbered 0–4.")

    pairs = defaultdict(list)
    gene_folds = defaultdict(set)
    metadata = ("pair_id", "label", "gene_id", "chrom", "strand", "region_class", "drach_5mer")
    for row in rows:
        fold = fold_by_key[row["sample_key"]]
        if any(row[col] != fold[col] for col in metadata):
            raise ValueError(f"Fold metadata differs for {row['sample_key']}.")
        row["fold"] = fold["fold"]
        gene_folds[row["gene_id"]].add(row["fold"])
        pairs[row["pair_id"]].append(row)
        window = row["sequence_201nt"]
        status = row["extraction_status"]
        if status == "center_mismatch":
            raise ValueError(f"Central 101 bases differ from the original at {row['sample_key']}.")
        if status in {"ok", "ambiguous_bases"} and (
            len(window) != 201 or window[50:151] != row["sequence_101nt"]
            or window[98:103] != row["drach_5mer"] or window[100] != "A"
        ):
            raise ValueError(f"Invalid window alignment for {row['sample_key']}.")
        ambiguous = bool(set(window) - set("ACGT"))
        if (
            status not in {"ok", "ambiguous_bases", "out_of_bounds"}
            or (status == "out_of_bounds" and window)
            or (status == "ambiguous_bases" and not ambiguous)
            or (status == "ok" and ambiguous)
        ):
            raise ValueError(f"Invalid extraction status for {row['sample_key']}.")
    if any(len(values) != 1 for values in gene_folds.values()):
        raise ValueError("A gene appears in more than one saved fold.")

    eligible = []
    excluded_reasons = Counter()
    for pair_id, pair in pairs.items():
        if len(pair) != 2 or {row["label"] for row in pair} != {"positive", "candidate_negative"}:
            raise ValueError(f"Invalid matched pair: {pair_id}")
        for column in ("gene_id", "fold", "chrom", "strand", "region_class", "drach_5mer"):
            if pair[0][column] != pair[1][column]:
                raise ValueError(f"Pair mismatch in {column}: {pair_id}")
        issues = {row["extraction_status"] for row in pair} - {"ok"}
        if issues:
            excluded_reasons.update(issues)
        else:
            eligible.extend(pair)

    fold_counts = Counter(row["fold"] for row in eligible)
    if set(fold_counts) != set(map(str, range(5))):
        raise ValueError("Cohort filtering removed all pairs from at least one fold.")
    summary = {
        "original_sites": len(rows),
        "original_pairs": len(pairs),
        "retained_sites": len(eligible),
        "retained_pairs": len(eligible) // 2,
        "retained_genes": len({row["gene_id"] for row in eligible}),
        "excluded_pairs": len(pairs) - len(eligible) // 2,
        "excluded_pairs_by_reason": dict(excluded_reasons),
        "extraction_status_counts": dict(Counter(row["extraction_status"] for row in rows)),
        "retained_pairs_by_fold": {fold: count // 2 for fold, count in sorted(fold_counts.items())},
        "original_fold_ids_preserved": True,
        "cross_fold": {str(length): cross_fold_diagnostics(eligible, length) for length in (101, 201)},
    }
    write_tsv(Path("eligible_pairs.tsv"), [*fields, "fold"], eligible)
    write_tsv(Path("retained_folds.tsv"), fold_fields, [fold_by_key[row["sample_key"]] for row in eligible])
    Path("window_qc.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("extended", type=Path)
    parser.add_argument("folds", type=Path)
    args = parser.parse_args()
    qc(args.extended, args.folds)
