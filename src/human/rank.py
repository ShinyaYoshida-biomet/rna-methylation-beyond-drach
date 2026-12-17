"""Rank exact six-base words and equally ambiguous patterns by human window frequency."""

import csv
import sys
from itertools import combinations, product
from pathlib import Path

import numpy as np


def read_rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def save(path, names, counts):
    order = sorted(
        zip(names, counts.tolist(), strict=False), key=lambda row: (-row[1], row[0])
    )
    rows = []
    for index, (name, count) in enumerate(order):
        if index == 0 or order[index - 1][1] != count:
            rank = index + 1
        rows.append((rank, name, count))
    with Path(path).open("w") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["rank", "pattern", "windows"])
        writer.writerows(rows)
    return rows


def main(anchors, cohort, summary):
    profiles = [r for r in read_rows(summary) if r["fit"] == "first"]
    pattern = "".join(r["iupac"] for r in profiles)
    assert pattern == "DDGMMH"
    groups = ["".join(r["bases"]) for r in profiles]
    letters = "ACGU"
    codes = dict(
        zip(
            [
                "A",
                "C",
                "G",
                "U",
                "AG",
                "CU",
                "CG",
                "AU",
                "GU",
                "AC",
                "CGU",
                "AGU",
                "ACU",
                "ACG",
                "ACGU",
            ],
            "ACGURYSWKMBDHVN",
            strict=False,
        )
    )
    exact = ["".join(w) for w in product(letters, repeat=len(groups))]
    choices = [list(combinations(letters, len(g))) for g in groups]
    patterns = list(product(*choices))
    names = ["".join(codes["".join(g)] for g in p) for p in patterns]
    indices = {w: i for i, w in enumerate(exact)}
    # Each entry lists the exact six-mers accepted by one degenerate pattern.
    pattern_words = np.array(
        [[indices["".join(w)] for w in product(*p)] for p in patterns]
    )
    positive = {
        r["pair"]: r["seq"].replace("T", "U")
        for r in read_rows(anchors)
        if r["split"] == "test" and r["label"] == "positive"
    }
    peak = read_rows(cohort)
    assert len(peak) == len({r["pair"] for r in peak}) == 190
    ec = np.zeros(len(exact), dtype=int)
    pc = np.zeros(len(names), dtype=int)
    for r in peak:
        seq = positive[r["pair"]]
        assert len(seq) == 101 and set(seq) <= set(letters)
        hits = np.zeros(len(exact), dtype=bool)
        hits[[indices[seq[i : i + 6]] for i in range(len(seq) - 5)]] = True
        ec += hits
        pc += hits[pattern_words].any(axis=1)
    ranked_words = save("exact_words.tsv", exact, ec)
    ranked_patterns = save("ambiguity_patterns.tsv", names, pc)
    for row in (
        ranked_words[:4]
        + [r for r in ranked_words if r[1] == "UGGCCA"]
        + [r for r in ranked_patterns if r[1] == pattern]
    ):
        print(row)
    matches = [
        row
        for row in ranked_words
        if all(b in group for b, group in zip(row[1], groups, strict=False))
    ]
    with open("matching_words.tsv", "w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["rank", "pattern", "windows"])
        writer.writerows(matches)
    print(
        "Comparable patterns:",
        len(names),
        "Second DRACH:",
        sum(r["other_in_101"] == "True" for r in peak),
    )


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
