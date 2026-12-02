"""Discover and score motifs in the original and added HeLa flank bands."""

import argparse
from pathlib import Path
import shutil
import tomllib

import pandas as pd

from .discover import discover
from .evaluate import evaluate, read_motifs


BANDS = {
    "inner": {"inner_upstream": (50, 98), "inner_downstream": (103, 151)},
    "outer": {"outer_upstream": (0, 50), "outer_downstream": (151, 201)},
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("band", choices=BANDS)
    parser.add_argument("samples", type=Path)
    parser.add_argument("config", type=Path)
    args = parser.parse_args()
    config = tomllib.loads(args.config.read_text())
    sites = pd.read_csv(args.samples, sep="\t").sort_values("sample_key")
    if not sites.sample_key.is_unique or set(sites.fold) != set(range(5)):
        raise ValueError("Expected unique samples from five preserved folds.")
    if sites.groupby("gene_id").fold.nunique().max() != 1:
        raise ValueError("Genes cross folds.")
    if not sites.sequence_201nt.str.fullmatch("[ACGT]{201}").all():
        raise ValueError("Malformed 201-nt windows.")
    summaries, occurrences, matrices = [], [], []
    for band, (a, b) in BANDS[args.band].items():
        for fold in range(5):
            work = Path("streme_results") / band / f"fold_{fold}"
            work.mkdir(parents=True)
            train = sites[sites.fold != fold]
            for label in ("positive", "candidate_negative"):
                subset = train[train.label == label]
                fasta = "".join(
                    f">{row.sample_key}\n{row.sequence_201nt[a:b].replace('T', 'U')}\n"
                    for row in subset.itertuples()
                )
                (work / f"train_{label}.fa").write_text(fasta)
            discover(work, work / "output", config["discovery"], fold)
            found = read_motifs(work / "output" / "streme.txt")
            result = evaluate(sites, fold, (a, b), found, config["evaluation"],
                              config["discovery"]["seed"] + fold, band,
                              sequence_column="sequence_201nt", center=100)
            for destination, records in zip((summaries, occurrences, matrices), result, strict=True):
                destination.extend(records)
            print(f"{band}, fold {fold}: {len(found)} motifs", flush=True)
    if not summaries:
        raise ValueError("STREME produced no candidate motifs.")
    for path, records in [("motifs.tsv", summaries), ("heldout_occurrences.tsv", occurrences), ("matrices.tsv", matrices)]:
        pd.DataFrame(records).to_csv(path, sep="\t", index=False)
    shutil.make_archive("streme_results", "zip", root_dir=".", base_dir="streme_results")


if __name__ == "__main__":
    main()
