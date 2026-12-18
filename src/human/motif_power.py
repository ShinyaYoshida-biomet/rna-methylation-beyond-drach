"""Reproduce the retrospective power analysis after make reproduce-human."""

import argparse
import csv
import math
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import root as solve
from scipy.special import softmax

from src.human.enrichment import log_odds, read_chipmunk, selected_motif
from src.human.motif_power_comparison import compare

FAMILIES = (10, 20, 40, 100)
N, R, B, SEED = 2227, 10000, 9999, 20261218


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def reconstruct(afile, raw, result):
    """Recover cluster sizes and hit counts from the original downstream PWM."""
    a = read(afile)
    ref = selected_motif(result)
    matrices, _, _ = read_chipmunk(raw)
    f = dict(matrices)[ref.motif]
    x = np.array(
        [
            [
                "ACGT".index(c)
                for c in r["seq"][int(r["anchor"]) + 3 : int(r["anchor"]) + 23]
            ]
            for r in a
        ]
    )
    train = np.array(
        [r["split"] == "train" and r["label"] == "candidate_negative" for r in a]
    )
    assert train.sum() == 8989
    bg = np.bincount(x[train].ravel(), minlength=4) + 1
    w = log_odds(f, bg)
    score = (
        w[np.arange(6), np.lib.stride_tricks.sliding_window_view(x, 6, axis=1)]
        .sum(axis=2)
        .max(axis=1)
    )
    cutoff = np.quantile(score[train], 0.95, method="higher")
    assert abs(cutoff - ref.threshold) < 1e-10
    rows = [(r, int(s >= cutoff)) for r, s in zip(a, score) if r["split"] == "test"]
    parent = {int(r["pair"]): int(r["pair"]) for r, h in rows}

    def root(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for key in ("seq", "source_pair"):
        groups = defaultdict(list)
        for r, h in rows:
            groups[r[key]].append(int(r["pair"]))
        for tag in sorted(groups):
            ids = groups[tag]
            for i in ids[1:]:
                parent[root(i)] = root(ids[0])
    clusters = defaultdict(lambda: np.zeros(3, int))
    for r, h in rows:
        v = clusters[root(int(r["pair"]))]
        v[0] += r["label"] == "positive"
        v[1 if r["label"] == "positive" else 2] += h
    v = np.array([clusters[k] for k in sorted(clusters)])
    assert len(v) == 1461 and tuple(v.sum(0)) == (N, 176, 115)
    d = v[:, 1] - v[:, 2]
    flips = 2 * np.random.default_rng(42).integers(0, 2, (B, len(v)), dtype=np.int8) - 1
    observed = (1 + np.count_nonzero(abs(flips @ d) >= abs(d.sum()))) / (B + 1)
    assert observed == ref.p
    print(
        "Original PWM reproduced",
        v.sum(0),
        "clusters",
        len(v),
        "p",
        observed,
        flush=True,
    )
    return v


@lru_cache(None)
def pmf(n):
    return np.array([math.comb(n, k) for k in range(n + 1)], float) * 2.0 ** (-n)


@lru_cache(None)
def null_cdf(hist):
    # Each nonzero cluster contrast of size j contributes +/-j under label swaps.
    # The sum is 2*sum(j*Binomial(n_j,0.5))-sum(j*n_j).
    dist = np.array([1.0])
    for j, n in enumerate(hist, 1):
        if n:
            kernel = np.zeros(j * n + 1)
            kernel[::j] = pmf(n)
            dist = np.convolve(dist, kernel)
    return dist.cumsum()


def tail(hist, d):
    """Two-sided tail given counts of clusters with |difference| = 1, 2, ... ."""
    if d == 0:
        return 1.0
    tot = sum(j * n for j, n in enumerate(hist, 1))
    assert (tot - d) % 2 == 0 and d <= tot
    return min(1.0, 2 * null_cdf(hist)[(tot - d) // 2])


def simulate(v, outdir):
    """Reweight empirical cluster outcomes to reproduce each pair of target rates."""
    strata = []
    for k, n in sorted(Counter(v[:, 0]).items()):
        z = v[v[:, 0] == k, 1:]
        # Pool both orientations to give an exchangeable baseline under the null.
        pairs, counts = np.unique(
            np.vstack((z, z[:, ::-1])), axis=0, return_counts=True
        )
        strata.append((k, n, pairs, np.log(counts)))
    rng = np.random.default_rng(SEED)
    summary = []
    draws = []
    model = []
    for rate in range(5, 11):
        # A common exponential tilt across strata preserves the observed size distribution.
        target = np.array([rate, 5]) / 100.0

        def residual(theta, target=target):
            return (
                sum(
                    n * (softmax(logw + pairs @ theta) @ pairs)
                    for k, n, pairs, logw in strata
                )
                / N
                - target
            )

        fit = solve(residual, [0.0, 0.0])
        assert np.max(abs(residual(fit.x))) < 1e-10
        totals = np.zeros((R, 2), int)
        hist = np.zeros((R, int(v[:, 0].max())), int)
        for k, n, pairs, logw in strata:
            prob = softmax(logw + pairs @ fit.x)
            freq = rng.multinomial(n, prob, size=R)
            totals += freq @ pairs
            for i, (p, c) in enumerate(pairs):
                if p != c:
                    hist[:, abs(p - c) - 1] += freq[:, i]
                model.append(
                    {
                        "positive_pct": rate,
                        "cluster_size": k,
                        "clusters": n,
                        "positive_hits": p,
                        "control_hits": c,
                        "probability": prob[i],
                    }
                )
        # Same marginal distribution as rerunning 9,999 independent random label swaps per trial.
        q = np.array(
            [
                tail(tuple(map(int, h)), abs(int(d)))
                for h, d in zip(hist, totals[:, 0] - totals[:, 1])
            ]
        )
        raw = (1 + rng.binomial(B, q)) / (B + 1)
        draws.append(raw)
        summary.append(
            {
                "positive_pct": rate,
                "control_pct": 5,
                "simulated_positive_pct": totals[:, 0].mean() * 100 / N,
                "simulated_control_pct": totals[:, 1].mean() * 100 / N,
                "sd_difference_pp": np.std(totals[:, 0] - totals[:, 1]) * 100 / N,
                "raw_rejection_rate": np.mean(raw <= 0.05),
                "trials": R,
            }
        )
        print(summary[-1], flush=True)

    write(outdir / "calibration.tsv", summary)
    write(outdir / "cluster_model.tsv", model)
    return np.array(draws)


def holm_rejections(a):
    """Return per-trial rejection masks in original candidate order."""
    m = a.shape[1]
    order = a.argsort(axis=1, kind="stable")
    sp = np.take_along_axis(a, order, axis=1)
    passed = np.logical_and.accumulate(sp <= 0.05 / np.arange(m, 0, -1), axis=1)
    mask = np.empty_like(passed)
    np.put_along_axis(mask, order, passed, axis=1)
    return mask


def test_family(m, draws):
    """Keep the same target draws across family sizes and add null candidates."""
    out = []
    for rate, p in enumerate(draws, start=5):
        # Null p-values are independent discrete uniforms on the same 1/10000 grid.
        # The identical stream for each rate nests smaller families in larger families.
        rng = np.random.default_rng(SEED + int(rate))
        null = rng.integers(1, B + 2, size=(m - 1, R)).T / (B + 1)
        family = np.column_stack([p, null])
        rejected = holm_rejections(family)
        win = rejected[:, 0]
        first = p <= 0.05 / m
        assert np.all(win >= first)
        nulls = rejected if rate == 5 else rejected[:, 1:]
        fwer = nulls.any(axis=1).mean()
        # Wilson interval for Monte Carlo uncertainty in the target detection rate.
        z = 1.95996398454
        a = win.mean()
        center = (a + z * z / (2 * R)) / (1 + z * z / R)
        w = z * np.sqrt(a * (1 - a) / R + z * z / (4 * R**2)) / (1 + z * z / R)
        out.append(
            {
                "candidates": m,
                "positive_pct": rate,
                "control_pct": 5,
                "trials": R,
                "target_rejections": int(win.sum()),
                "holm_rate": a,
                "mc95_low": center - w,
                "mc95_high": center + w,
                "first_step_rate": first.mean(),
                "first_cutoff": 0.05 / m,
                "any_false_rejection": fwer,
            }
        )
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--anchors", type=Path, default=Path("artifacts/human_deepm6aseq/anchors.tsv")
    )
    parser.add_argument(
        "--out", type=Path, default=Path("artifacts/human_deepm6aseq/power")
    )
    args = parser.parse_args()
    ref = Path(__file__).resolve().parents[2] / "results/human_deepm6aseq"
    if args.out.resolve() == ref.resolve():
        parser.error("Choose a separate output folder to preserve the archived table.")
    if not args.anchors.is_file():
        parser.error("Missing anchors.tsv. Run make reproduce-human or pass --anchors.")
    args.out.mkdir(exist_ok=True, parents=True)
    v = reconstruct(args.anchors, ref / "matrices/first/three.txt", ref / "first.tsv")
    draws = simulate(v, args.out)
    tables = []
    for m in FAMILIES:
        table = args.out / f"power_{m}.tsv"
        write(table, test_family(m, draws))
        tables.append(table)
    compare(tables, args.out)
    print("Saved", args.out / "power_summary.tsv")


if __name__ == "__main__":
    main()
