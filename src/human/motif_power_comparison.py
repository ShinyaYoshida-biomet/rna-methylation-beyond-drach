"""Summarize Holm power estimates and plot the sensitivity analysis."""

import csv
import os


def compare(tables, outdir):
    os.environ.setdefault("MPLCONFIGDIR", str(outdir.resolve() / ".mpl"))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.patches import FancyBboxPatch

    rows = []
    for file in tables:
        with open(file) as f:
            rows.extend(csv.DictReader(f, delimiter="\t"))
    rec = {(int(r["positive_pct"]), int(r["candidates"])): r for r in rows}
    sizes = [10, 20, 40, 100]
    assert len(rows) == len(rec) == 24
    out = []
    for rate in range(5, 11):
        for m in sizes:
            r = rec[rate, m]
            assert int(r["trials"]) == 10000 and int(r["control_pct"]) == 5
            baseline = float(rec[rate, 10]["holm_rate"])
            prob = float(r["holm_rate"])
            assert prob >= float(r["first_step_rate"]) and prob <= baseline
            out.append(
                {
                    "positive_pct": rate,
                    "control_pct": 5,
                    "candidates": m,
                    "per_flank": m // 2,
                    "measure": "target false positive" if rate == 5 else "target power",
                    "estimate_pct": round(100 * prob, 2),
                    "mc95_lower_pct": round(100 * float(r["mc95_low"]), 3),
                    "mc95_upper_pct": round(100 * float(r["mc95_high"]), 3),
                    "loss_from_10_pp": round(100 * (baseline - prob), 2),
                    "first_step_pct": round(100 * float(r["first_step_rate"]), 2),
                    "any_false_rejection_pct": round(
                        100 * float(r["any_false_rejection"]), 2
                    ),
                    "detections": r["target_rejections"],
                    "simulations": r["trials"],
                }
            )
    with open(outdir / "power_summary.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=out[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    ink = "#112a42"
    gray = "#465d70"
    fig = plt.figure(figsize=(10.8, 6.65), facecolor="white")

    def txt(x, y, t, size=12, color=ink, weight="normal", ha="left"):
        fig.text(
            x, y, t, fontsize=size, color=color, fontweight=weight, ha=ha, va="center"
        )

    txt(
        0.05,
        0.927,
        "How often did the test detect an enriched motif?",
        21,
        weight="bold",
    )
    txt(
        0.05,
        0.865,
        "Simulated power after Holm correction at 5%   •   Control hit rate fixed at 5%",
        13,
        gray,
    )
    txt(0.05, 0.752, "Positive hit rate", 12, weight="bold")
    txt(0.05, 0.71, "In simulated windows", 10, gray)
    cmap = LinearSegmentedColormap.from_list(
        "power", ["#edf5f8", "#aeddd9", "#368d90", "#074a56"]
    )
    for j, m in enumerate(sizes):
        x = 0.34 + j * 0.17
        txt(x, 0.752, f"{m} motifs", 13, weight="bold", ha="center")
        txt(x, 0.71, f"{m // 2} per flank", 10, gray, ha="center")
        for i, rate in enumerate(range(6, 11)):
            y = 0.631 - i * 0.084
            if j == 0:
                txt(0.05, y, f"{rate}%", 14, weight="bold" if rate == 8 else "normal")
            prob = float(rec[rate, m]["holm_rate"])
            patch = FancyBboxPatch(
                (x - 0.082, y - 0.038),
                0.164,
                0.076,
                boxstyle="round,pad=0,rounding_size=.006",
                transform=fig.transFigure,
                facecolor=cmap(prob),
                edgecolor="none",
            )
            fig.add_artist(patch)
            txt(
                x,
                y,
                f"{prob * 100:.2f}%",
                14,
                "white" if prob > 0.6 else ink,
                "bold" if rate == 8 else "normal",
                "center",
            )
    loss = next(
        r["loss_from_10_pp"]
        for r in out
        if r["positive_pct"] == 8 and r["candidates"] == 40
    )
    txt(
        0.05,
        0.206,
        f"At 8% versus 5%, power fell by {loss:.2f} percentage points from 10 to 40 motifs.",
        13,
        weight="bold",
    )
    txt(
        0.05,
        0.132,
        "10,000 simulations per scenario using 2,227 matched human pairs in 1,461 groups.",
        11,
        gray,
    )
    txt(
        0.05,
        0.084,
        "Each list included the target and independent null tests. The simulation assumes the target was found.",
        10.5,
        gray,
    )
    for ext in ["png", "pdf"]:
        fig.savefig(outdir / ("motif_power." + ext), dpi=175)
    plt.close(fig)
