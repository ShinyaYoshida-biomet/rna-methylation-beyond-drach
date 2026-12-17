"""Plot each base's frequency in the human training matrix."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import PathPatch
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D

from src.human.enrichment import selected_motif
from src.motifs.chipmunk import read_chipmunk


def logo(matrix):
    fig, ax = plt.subplots(figsize=(6, 3), layout="constrained")
    for position, column in enumerate(matrix, 1):
        bottom = 0
        for frequency, letter, color in sorted(
            zip(
                column,
                "ACGU",
                ["#2ca02c", "#1f77b4", "#ff7f0e", "#d62728"],
                strict=False,
            )
        ):
            if frequency == 0:
                continue
            path = TextPath(
                (0, 0), letter, prop=FontProperties(family="DejaVu Sans", weight="bold")
            )
            box = path.get_extents()
            transform = (
                Affine2D()
                .translate(-box.xmin, -box.ymin)
                .scale(0.92 / box.width, frequency / box.height)
                .translate(position - 0.46, bottom)
            )
            ax.add_patch(
                PathPatch(path, transform=transform + ax.transData, color=color, lw=0)
            )
            bottom += frequency
    ax.set(
        xlim=(0.5, len(matrix) + 0.5),
        ylim=(0, 1),
        ylabel="Base frequency",
        xlabel="Motif position",
    )
    fig.savefig("training_logo.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    hit = selected_motif(sys.argv[2])
    logo(dict(read_chipmunk(Path(sys.argv[1]))[0])[hit.motif])
