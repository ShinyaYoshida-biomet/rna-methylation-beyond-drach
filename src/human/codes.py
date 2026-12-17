"""Summarize every matrix in one human ChIPMunk fit at 90% coverage per column."""

import csv
import sys
from pathlib import Path

from src.motifs.chipmunk import read_chipmunk

IUPAC = dict(
    zip(
        (
            "A",
            "C",
            "G",
            "U",
            "AC",
            "AG",
            "AU",
            "CG",
            "CU",
            "GU",
            "ACG",
            "ACU",
            "AGU",
            "CGU",
            "ACGU",
        ),
        "ACGUMRWSYKVHDBN",
        strict=False,
    )
)


def summarize(matrix):
    modal, codes = [], []
    for column in matrix:
        ordered = sorted(zip("ACGU", column, strict=False), key=lambda item: -item[1])
        modal.append(ordered[0][0])
        retained = []
        mass = 0.0
        for base, probability in ordered:
            retained.append(base)
            mass += probability
            if mass >= 0.90:
                break
        codes.append(IUPAC["".join(sorted(retained))])
    return "".join(modal), "".join(codes)


def main(five, three, results):
    with results.open() as f:
        tests = {
            (r["side"], r["motif"]): r
            for r in csv.DictReader(f, delimiter="\t")
            if r["analysis"] == "original"
        }
    with open("candidate_codes.tsv", "w") as f:
        out = csv.writer(f, delimiter="\t")
        out.writerow(["flank", "modal_word", "code_90", "holm_p"])
        for side, path in [("five", five), ("three", three)]:
            for motif, matrix in read_chipmunk(path)[0]:
                modal, code = summarize(matrix)
                test = tests[side, motif]
                assert modal == test["consensus"]
                out.writerow(
                    [
                        "5′" if side == "five" else "3′",
                        modal,
                        code,
                        format(float(test["holm"]), ".4g"),
                    ]
                )


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
