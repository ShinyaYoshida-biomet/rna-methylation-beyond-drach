"""Keep the published human split and match controls within each split."""

import re
import subprocess
import sys
import tarfile
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd


def convert(archive):
    with tarfile.open(archive) as tar, TemporaryDirectory() as temp:
        args = []
        for split in ("train", "test"):
            for group in ("pos", "neg"):
                name = f"{split}_{group}.fa"
                path = Path(temp) / name
                path.write_bytes(tar.extractfile(f"data/hs/{name}").read())
                args.extend([f"--{split}-{group}", str(path)])
        subprocess.run(
            [sys.executable, "-m", "src.human.fasta", *args, "--out", "hs.tsv"],
            check=True,
        )


def match():
    d = pd.read_csv("hs.tsv", sep="\t", keep_default_na=False)
    pattern = re.compile(r"(?=([AGT][AG]AC[ACT]))")
    rows = []
    qc = []
    checks = []
    for split, g in d.groupby("split"):
        positives = []
        pool = defaultdict(list)
        for i, r in g.iterrows():
            s = r.sequence_101nt
            hits = [m.start() + 2 for m in pattern.finditer(s)]
            valid = [k for k in hits if 22 <= k <= 78 and "N" not in s[k - 22 : k + 23]]
            qc.append((split, r.label, min(2, len(hits)), bool(valid)))
            if r.label == "positive":
                k = int(r.fasta_header.split("::")[0].split(";")[-1])
                checks.append(
                    (
                        split,
                        r.strand,
                        0 <= k < 101 and s[k] == "A",
                        k in hits,
                        k in valid,
                    )
                )
                if k in valid:
                    positives.append((i, k, s[k - 2 : k + 3]))
            else:
                for k in valid:
                    pool[s[k - 2 : k + 3], k].append(i)
        used = set()
        selected = set()
        # Prefer exact offsets, then increasing distance. Retain original FASTA
        # order and pop the last available control for reproducible tie-breaking.
        for distance in range(6):
            for i, k, m in positives:
                if i in selected:
                    continue
                for j in sorted({k - distance, k + distance}):
                    choices = pool[m, j]
                    while choices and choices[-1] in used:
                        choices.pop()
                    if choices:
                        n = choices.pop()
                        used.add(n)
                        selected.add(i)
                        for idx, center in [(i, k), (n, j)]:
                            r = d.loc[idx]
                            rows.append(
                                {
                                    "split": split,
                                    "label": r.label,
                                    "pair": i,
                                    "anchor": center,
                                    "motif": m,
                                    "source_pair": r.pair_id,
                                    "header": r.fasta_header,
                                    "seq": r.sequence_101nt,
                                }
                            )
                        break
    a = pd.DataFrame(rows)
    assert a.groupby("pair").size().eq(2).all()
    a.to_csv("anchors.tsv", sep="\t", index=False)
    pd.DataFrame(
        qc, columns=["split", "label", "motifs_0_1_or_2plus", "has_20nt_flanks"]
    ).value_counts().rename("windows").reset_index().to_csv(
        "anchor_qc.tsv", sep="\t", index=False
    )
    pd.DataFrame(
        checks,
        columns=["split", "strand", "offset_is_A", "offset_is_DRACH", "eligible"],
    ).groupby(["split", "strand"]).agg(["size", "sum"]).to_csv(
        "offset_checks.tsv", sep="\t"
    )
    print(a.groupby(["split", "label"]).size())

    if a.groupby(["split", "label"]).size().tolist() != [2227, 2227, 8989, 8989]:
        raise ValueError("Unexpected matched cohort")
    present = d.sequence_101nt.str.contains(r"[AGT][AG]AC[ACT]")
    counts = (
        d.assign(present=present)
        .groupby(["split", "label", "present"])
        .size()
        .unstack()
    )
    counts.columns = ["no_exact_DRACH", "DRACH_present"]
    counts["total"] = counts.sum(axis=1)
    counts.to_csv("published_split.tsv", sep="\t")


if __name__ == "__main__":
    convert(sys.argv[1])
    match()
