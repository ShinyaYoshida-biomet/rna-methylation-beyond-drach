"""Test the contribution of additional DRACHs to a human window classifier."""

import gzip
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.special import expit

from src.experiments.run_onehot_cnn import SequenceCNN

DRACH = re.compile(r"(?=([AGT][AG]AC[ACT]))")
BANDS = [(5, 10), (11, 20), (21, 35), (36, 50), (51, 100)]
LABELS = ["positive", "candidate_negative"]


def centers(seq):
    return {m.start() + 2 for m in DRACH.finditer(seq)}


def substitute(seq, pos, base):
    return seq[:pos] + base + seq[pos + 1 :]


def dependence_clusters(frame, gtf):
    genes = {}
    with gzip.open(gtf, "rt") as stream:
        for line in stream:
            if "\ttranscript\t" in line:
                tx = re.search(r'transcript_id "(ENST\d+)', line)
                gene = re.search(r'gene_id "(ENSG\d+)', line)
                if tx and gene:
                    genes[tx[1]] = gene[1]
    pairs = pd.factorize(frame.pair)[0]
    tx = frame.header.str.extract(r"(ENST\d+)", expand=False)
    links = []
    for key in [tx, tx.map(genes), frame.seq, frame.source_pair]:
        for members in frame.groupby(key).indices.values():
            links.extend((pairs[members[0]], pairs[i]) for i in members)
    coord = frame.header.str.extract(r"::([^:]+):(\d+)-(\d+)\(")
    assert coord.notna().all().all()
    coord.columns = ["chrom", "start", "end"]
    coord = coord.astype({"start": int, "end": int}).assign(pair=pairs)
    for _, intervals in coord.groupby("chrom"):
        owner = None
        stop = -1
        for row in intervals.sort_values("start").itertuples():
            if owner is not None and row.start < stop:
                links.append((owner, row.pair))
            else:
                owner = row.pair
            stop = max(stop, row.end)
    n = max(pairs) + 1
    src, dst = np.array(links).T
    _, groups = connected_components(
        coo_matrix((np.ones(len(src)), (src, dst)), shape=(n, n)), directed=False
    )
    return groups[pairs]


@torch.inference_mode()
def scores(net, sequences):
    seqs = list(dict.fromkeys(sequences))
    alphabet = np.frombuffer(b"ACGT", dtype="S1")
    logits = []
    for i in range(0, len(seqs), 256):
        seq = np.frombuffer("".join(seqs[i : i + 256]).encode(), dtype="S1").reshape(
            -1, 101
        )
        x = torch.from_numpy(
            (seq[:, None, :] == alphabet[None, :, None]).astype("float32")
        )
        logits.extend(net(x).tolist())
    return dict(zip(seqs, logits, strict=False))


def design(row):
    seq, anchor = row.seq, row.anchor
    motifs = centers(seq)
    assert (
        len(seq) == 101
        and anchor in motifs
        and seq[anchor - 2 : anchor + 3] == row.motif
    )
    outside = [
        i for i, b in enumerate(seq) if b == "A" and all(abs(i - c) > 2 for c in motifs)
    ]
    sites, edits = [], []
    for target in sorted(c for c in motifs if abs(c - anchor) >= 5):
        nearby = [
            i
            for i in outside
            if (i - anchor) * (target - anchor) > 0 and abs(i - target) <= 10
        ]
        count = 0
        for base in "CGT":
            changed = substitute(seq, target, base)
            if centers(changed) != motifs - {target}:
                continue
            eligible = [
                i for i in nearby if centers(substitute(seq, i, base)) == motifs
            ]
            if not eligible:
                continue
            gap = min(abs(i - target) for i in eligible)
            for i in eligible:
                if abs(i - target) == gap:
                    edits.append(
                        (row.Index, target, base, i, changed, substitute(seq, i, base))
                    )
            count += 1
        sites.append((row.Index, target, target - anchor, count))
    return sites, edits


def estimates(frame, sites):
    data = sites.dropna(subset=["extra_drop"])
    cluster_count = frame.cluster.nunique()
    rng = np.random.default_rng(42)
    # Reuse the same draws across labels and distances to preserve dependencies.
    draws = rng.multinomial(
        cluster_count, np.full(cluster_count, 1 / cluster_count), size=4000
    )
    results = []
    for label in LABELS:
        group = data[data.label == label]
        selections = [("all", group), ("within20", group[group.distance.abs() <= 20])]
        for sign in [-1, 1]:
            for lo, hi in BANDS:
                name = f"{sign * lo}:{sign * hi}"
                selections.append(
                    (name, group[(group.distance * sign).between(lo, hi)])
                )
        for name, selected in selections:
            if selected.empty:
                continue
            windows = (
                selected.groupby(["window", "cluster"])[
                    ["motif_drop", "control_drop", "extra_drop"]
                ]
                .mean()
                .reset_index()
            )
            counts = np.bincount(windows.cluster, minlength=cluster_count)
            sums = np.bincount(
                windows.cluster, weights=windows.extra_drop, minlength=cluster_count
            )
            denom = draws @ counts
            boot = (draws[denom > 0] @ sums) / denom[denom > 0]
            low, high = np.quantile(boot, [0.025, 0.975])
            results.append(
                {
                    "label": label,
                    "distance_band": name,
                    "sites": len(selected),
                    "windows": len(windows),
                    "clusters": windows.cluster.nunique(),
                    "motif_drop": windows.motif_drop.mean(),
                    "control_drop": windows.control_drop.mean(),
                    "extra_drop": windows.extra_drop.mean(),
                    "low": low,
                    "high": high,
                }
            )
    return pd.DataFrame(results)


def plot(summary):
    names = [f"{-lo}:{-hi}" for lo, hi in reversed(BANDS)] + [
        f"{lo}:{hi}" for lo, hi in BANDS
    ]
    ticks = [
        "−51+",
        "−36–50",
        "−21–35",
        "−11–20",
        "−5–10",
        "+5–10",
        "+11–20",
        "+21–35",
        "+36–50",
        "+51+",
    ]
    fig, ax = plt.subplots(figsize=(10, 4.8), layout="constrained")
    ax.axhline(0, color="#6b7280", lw=1)
    ax.axvline(4.5, color="#b8c2cc", lw=1, linestyle=":")
    for label, color, offset, legend in zip(
        LABELS,
        ["#aa3739", "#23638c"],
        [-0.13, 0.13],
        ["Positive windows", "Control windows"],
        strict=False,
    ):
        g = summary[summary.label == label].set_index("distance_band").reindex(names)
        ax.errorbar(
            np.arange(len(names)) + offset,
            g.extra_drop,
            yerr=[g.extra_drop - g.low, g.high - g.extra_drop],
            fmt="o",
            capsize=3,
            color=color,
            label=legend,
        )
    ax.set_xticks(np.arange(len(names)), ticks, fontsize=9)
    ax.set_xlabel(
        "Distance between the two A bases (nt)     ·     5′ side (−)       3′ side (+)"
    )
    ax.set_ylabel("Extra drop in CNN score (logits)")
    ax.set_title(
        "How much does a second DRACH contribute to the human CNN score?",
        loc="left",
        fontweight="bold",
    )
    ax.spines[["right", "top"]].set_visible(False)
    ax.legend(frameon=False)
    fig.text(
        0,
        -0.06,
        "Above zero: editing the second DRACH lowered the score more than editing a nearby A. Bars show pointwise 95% cluster intervals.",
        fontsize=9,
    )
    fig.savefig("distance.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


def main():
    anchors, weights, predictions, gtf = sys.argv[1:]
    frame = pd.read_table(anchors).query("split == 'test'").reset_index(drop=True)
    assert set(frame.label) == set(LABELS)
    assert (
        frame.groupby("pair").label.nunique().eq(2).all()
        and not frame.duplicated(["pair", "label"]).any()
    )
    frame["cluster"] = dependence_clusters(frame, gtf)
    torch.set_num_threads(2)
    net = SequenceCNN(32, 7, 0.2)
    net.load_state_dict(torch.load(weights, weights_only=True, map_location="cpu"))
    net.eval()
    original = scores(net, frame.seq)
    refs = (
        pd.read_table(predictions)
        .set_index(["fasta_header", "label", "sequence_101nt"])
        .cnn
    )
    np.testing.assert_allclose(
        expit(frame.seq.map(original)),
        refs.loc[list(zip(frame.header, frame.label, frame.seq, strict=False))],
        atol=1e-5,
    )
    site_rows, edit_rows = [], []
    for row in frame.itertuples():
        sites, edits = design(row)
        site_rows.extend(sites)
        edit_rows.extend(edits)
    sites = pd.DataFrame(
        site_rows, columns=["window", "target", "distance", "alternatives"]
    )
    edits = pd.DataFrame(
        edit_rows,
        columns=["window", "target", "base", "control_pos", "changed", "sham"],
    )
    mutated = scores(net, pd.concat([edits.changed, edits.sham]))
    original_logits = edits.window.map(frame.seq).map(original)
    edits["motif_drop"] = original_logits - edits.pop("changed").map(mutated)
    edits["control_drop"] = original_logits - edits.pop("sham").map(mutated)
    edits.to_csv("edits.tsv", sep="\t", index=False)
    # Equal weight per alternate base, including when two control positions tie.
    means = (
        edits.groupby(["window", "target", "base"])[["motif_drop", "control_drop"]]
        .mean()
        .groupby(["window", "target"])
        .mean()
    )
    sites = sites.join(means, on=["window", "target"]).join(
        frame[["pair", "label", "anchor", "cluster"]], on="window"
    )
    sites["extra_drop"] = sites.motif_drop - sites.control_drop
    sites.to_csv("sites.tsv", sep="\t", index=False)
    coverage = []
    for label, group in sites.groupby("label"):
        usable = group.dropna(subset=["extra_drop"])
        coverage.append(
            {
                "label": label,
                "total_windows": (frame.label == label).sum(),
                "multi_drach_windows": group.window.nunique(),
                "eligible_windows": usable.window.nunique(),
                "secondary_sites": len(group),
                "eligible_sites": len(usable),
                "median_abs_spacing": group.distance.abs().median(),
                "median_eligible_abs_spacing": usable.distance.abs().median(),
            }
        )
    pd.DataFrame(coverage).to_csv("coverage.tsv", sep="\t", index=False)
    summary = estimates(frame, sites)
    summary.to_csv("distance_effects.tsv", sep="\t", index=False)
    plot(summary)


if __name__ == "__main__":
    main()
