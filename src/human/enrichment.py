"""Run fresh ChIPMunk discovery or test archived matrices on the published split."""

import argparse
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from scripts.analyze_motif_followup import holm
from src.motifs.chipmunk import JAR_SHA256, read_chipmunk, sha256


def selected_motif(results):
    rows = pd.read_table(results).query(
        "analysis == 'original' and holm < .05 and positive > control"
    )
    (selected,) = rows.itertuples()
    assert selected.side == "three" and selected.consensus == "UGGCCA"
    return selected


def log_odds(matrix, counts):
    probabilities = (matrix + 1e-6) / (matrix + 1e-6).sum(axis=1, keepdims=True)
    return np.log2(probabilities / (counts / counts.sum()))


def discover(s, side, jar, raw):
    if sha256(jar) != JAR_SHA256:
        raise ValueError("Unexpected ChIPMunk JAR")
    raw.parent.mkdir(exist_ok=True, parents=True)
    f = raw.with_suffix(".fa")
    seqs = s.query("split=='train' and label=='positive'").flank.str.replace("T", "U")
    f.write_text("".join(f">{i}\n{x}\n" for i, x in enumerate(seqs)))
    cmd = [
        "java",
        "-Xmx768m",
        "-cp",
        str(jar),
        "ru.autosome.ChIPHorde",
        ",".join(["4:12"] * 5),
        "mask",
        "no",
        "0.0",
        "r:" + str(f),
        "24",
        "10",
        "1",
        "1",
        "random",
        "auto",
    ]
    with raw.open("w") as out:
        subprocess.run(cmd, stdout=out, check=True)


def test_flank(side, a, seen, matrices, jar):
    s = a.copy()
    s["flank"] = [
        r.seq[r.anchor - 22 : r.anchor - 2]
        if side == "five"
        else r.seq[r.anchor + 3 : r.anchor + 23]
        for r in s.itertuples()
    ]
    raw = matrices / (side + ".txt")
    if jar:
        discover(s, side, jar, raw)
    motifs, _, used = read_chipmunk(raw)
    assert used == len(s.query("split=='train' and label=='positive'"))
    encoded = np.array([[("ACGT".index(b)) for b in x] for x in s.flank])
    controls = (s.split == "train") & (s.label != "positive")
    counts = np.bincount(encoded[controls].ravel(), minlength=4) + 1
    results = []
    for name, pwm in motifs:
        w = log_odds(pwm, counts)
        scores = (
            w[
                np.arange(len(w)),
                np.lib.stride_tricks.sliding_window_view(encoded, len(w), axis=1),
            ]
            .sum(axis=2)
            .max(axis=1)
        )
        cutoff = np.quantile(scores[controls], 0.95, method="higher")
        test = s.assign(hit=scores >= cutoff).query("split=='test'")
        for mode in ("original", "exclude_train_duplicates"):
            frame = (
                test
                if mode == "original"
                else test[~test.pair.isin(test.loc[test.seq.isin(seen), "pair"])]
            )
            pairs = frame.pivot(index="pair", columns="label", values="hit").astype(
                float
            )
            # Pairs with a shared sequence or original sample ID move together.
            parent = {k: k for k in pairs.index}

            def root(k, parent=parent):
                while parent[k] != k:
                    parent[k] = parent[parent[k]]
                    k = parent[k]
                return k

            for key in ("seq", "source_pair"):
                for ids in frame.groupby(key).pair:
                    vals = ids[1].tolist()
                    for k in vals[1:]:
                        parent[root(k)] = root(vals[0])
            delta = (
                (pairs.positive - pairs.candidate_negative)
                .groupby([root(k) for k in pairs.index])
                .sum()
                .values
            )
            rng = np.random.default_rng(42)
            null = (
                2 * rng.integers(0, 2, (9999, len(delta)), dtype=np.int8) - 1
            ) @ delta
            p = (1 + sum(abs(null) >= abs(delta.sum()))) / 10000
            results.append(
                {
                    "side": side,
                    "motif": name,
                    "consensus": "".join("ACGU"[i] for i in pwm.argmax(1)),
                    "analysis": mode,
                    "pairs": len(pairs),
                    "clusters": len(delta),
                    "threshold": cutoff,
                    "positive": pairs.positive.mean(),
                    "control": pairs.candidate_negative.mean(),
                    "p": p,
                }
            )
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrices", type=Path)
    parser.add_argument(
        "--jar", type=Path, help="Discover new matrices in the output directory"
    )
    args = parser.parse_args()
    anchors = pd.read_table("anchors.tsv")
    samples = pd.read_table("hs.tsv")
    seen = set(samples.query("split=='train'").sequence_101nt)
    directory = Path("discovered") if args.jar else args.matrices
    rows = []
    for side in ("five", "three"):
        rows.extend(test_flank(side, anchors, seen, directory, args.jar))
    result = pd.DataFrame(rows)
    result["holm"] = result.groupby("analysis").p.transform(
        lambda x: holm(x.to_numpy())
    )
    result.to_csv("flank_enrichment.tsv", sep="\t", index=False)
