"""Download only the public files needed for the human presentation."""

import argparse
import hashlib
from pathlib import Path
import subprocess
import tempfile

from src.motifs.chipmunk import JAR_SHA256, JAR_URL

RBP = "https://raw.githubusercontent.com/michauhl/RBPBench/ac629bf82fb412466593c44bd695f6c7e780f09c/test/cisbp_rna_human_rbp_motifs"
FILES = {
    "data.tar.gz": (
        "https://raw.githubusercontent.com/rreybeyb/DeepM6ASeq/master/data/data.tar.gz",
        "cba950dfa2abc0e90fa37cf8fb0910f897039db94fc5087bbd11dbe4088877c5",
    ),
    "hg38_CL_Tech.txt.gz": (
        "https://rnamd.org/m6a/download/high/hg38/hg38_CL_Tech.txt.gz",
        "0bf62f1985649e0708f9f5605b7c710844af6e0bef86ac9f85abdca8e83cea93",
    ),
    "basic.gtf.gz": (
        "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.primary_assembly.basic.annotation.gtf.gz",
        "4dd863048df1672bc7c9a6323ea330a7b66a928364d797930d6ff1c7c52dbd8d",
    ),
    "human.meme": (
        RBP + ".meme",
        "34a62945c35d2e778704f2c32e0554ae00014a89fbf47ed2443c971dfba07d36",
    ),
    "annotation.tsv": (
        RBP + ".info.txt",
        "bf1060ee0426460281ed853d12dffcc28760bc43d63da2c6884ca313da3ac635",
    ),
}


def fetch(path, url, digest):
    if path.exists():
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() == digest:
                return
        raise ValueError(
            f"Checksum mismatch in existing {path}. Move it aside before downloading."
        )
    with tempfile.TemporaryDirectory(dir=path.parent) as temp:
        part = Path(temp) / path.name
        subprocess.run(
            [
                "curl",
                "-fsSL",
                "--retry",
                "3",
                "--connect-timeout",
                "25",
                url,
                "-o",
                str(part),
            ],
            check=True,
        )
        with part.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
                raise ValueError(f"Checksum mismatch from {url}")
        part.replace(path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--discovery", action="store_true")
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    if args.discovery:
        FILES["chipmunk.jar"] = (JAR_URL, JAR_SHA256)
    for name, (url, digest) in FILES.items():
        print("Checking", name, flush=True)
        fetch(args.directory / name, url, digest)
