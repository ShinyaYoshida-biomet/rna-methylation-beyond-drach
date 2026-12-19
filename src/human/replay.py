"""Run each stage with explicit input locations in a fresh output directory."""

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "raw_data/human"
REF = ROOT / "results/human_deepm6aseq"
CFG = ROOT / "configs/experiments/human_deepm6aseq.toml"


def run(work, module, *args):
    print(f"Running {module}", flush=True)
    subprocess.run(
        [sys.executable, "-m", "src.human." + module, *args], cwd=work, check=True
    )


def reproduce(work, train, discover):
    run(work, "prepare", RAW / "data.tar.gz")
    model = REF / "model.pt"
    if train:
        run(work, "cnn", CFG, "train")
        return
    if discover:
        run(work, "enrichment", REF / "matrices", "--jar", RAW / "chipmunk.jar")
        return
    first = REF / "matrices/first"
    repeat = REF / "matrices/repeat"
    # The later refit is a sensitivity check, separate from the two slide fits.
    for fit in (first, repeat, REF / "matrices/refit"):
        run(work, "enrichment", fit)
        (work / "flank_enrichment.tsv").rename(work / (fit.name + ".tsv"))
    run(
        work,
        "iupac",
        first / "three.txt",
        "first.tsv",
        repeat / "three.txt",
        "repeat.tsv",
    )
    run(work, "codes", first / "five.txt", first / "three.txt", "first.tsv")
    run(work, "logo", first / "three.txt", "first.tsv")
    run(work, "cnn", CFG, model)
    run(work, "gradcam", model)
    run(work, "rank", "anchors.tsv", "strong.tsv", "iupac.tsv")
    run(
        work,
        "evidence",
        "peak",
        "anchors.tsv",
        "strong.tsv",
        first / "three.txt",
        "first.tsv",
    )
    run(
        work,
        "evidence",
        "proteins",
        "first.tsv",
        RAW / "human.meme",
        RAW / "annotation.tsv",
    )
    run(
        work,
        "pwm_words",
        "anchors.tsv",
        "first.tsv",
        first / "three.txt",
        RAW / "human.meme",
        RAW / "annotation.tsv",
        "protein_preferences.tsv",
    )
    run(
        work,
        "sources",
        "anchors.tsv",
        RAW / "hg38_CL_Tech.txt.gz",
        repeat / "three.txt",
        "repeat.tsv",
    )
    run(work, "distance", "anchors.tsv", model, "predictions.tsv", RAW / "basic.gtf.gz")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--train", action="store_true")
    choice.add_argument("--discover", action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    if out == REF or REF in out.parents or out == ROOT or out == RAW:
        parser.error("Use a separate generated output directory")
    out.mkdir(exist_ok=True, parents=True)
    # Each invocation consumes only its own files, including on a retry.
    with tempfile.TemporaryDirectory(dir=out) as temp:
        work = Path(temp)
        reproduce(work, args.train, args.discover)
        for result in work.iterdir():
            if result.is_dir():
                (out / result.name).mkdir(exist_ok=True)
                for item in result.iterdir():
                    item.replace(out / result.name / item.name)
            else:
                result.replace(out / result.name)
