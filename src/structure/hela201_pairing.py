"""Generate and crop the pairing maps used by the HeLa window comparison."""

import argparse
import json
from pathlib import Path
import tomllib

import numpy as np
import pandas as pd

from .validate import validate


def sites_from(path):
    sites = pd.read_csv(path, sep="\t", dtype={"sample_key": str})
    if sites.empty or not sites.sample_key.is_unique:
        raise ValueError("Expected one row per eligible sample.")
    return sites


def diagnostics(matrices, length):
    checks = [
        validate(part, 1 - part.sum(axis=2), length)
        for part in np.array_split(matrices, max(1, (len(matrices) + 63) // 64))
    ]
    return {
        **checks[0],
        "rows": len(matrices),
        "max_pairing_row_sum": max(check["max_pairing_row_sum"] for check in checks),
    }


def fold(samples, config):
    import RNA

    sites = sites_from(samples)
    if not sites.sequence_201nt.str.fullmatch("[ACGT]{201}").all():
        raise ValueError("Expected only complete and unambiguous 201-nt windows.")
    parameters = tomllib.loads(config.read_text())["folding"]
    settings = RNA.md()
    settings.temperature = parameters["temperature"]
    settings.dangles = parameters["dangles"]
    settings.noLP = int(parameters["no_lonely_pairs"])
    matrices = np.empty((len(sites), 201, 201), dtype=np.float32)
    for index, sequence in enumerate(sites.sequence_201nt):
        compound = RNA.fold_compound(sequence.replace("T", "U"), settings)
        _, mfe = compound.mfe()
        compound.exp_params_rescale(mfe)
        compound.pf()
        upper = np.triu(np.asarray(compound.bpp())[1:, 1:], 1)
        matrices[index] = upper + upper.T
        if (index + 1) % 250 == 0:
            print(f"Folded {index + 1}/{len(sites)}", flush=True)
    qc = {**diagnostics(matrices, 201), "ViennaRNA": RNA.__version__, "folding": parameters}
    np.savez_compressed("pairing_201nt.npz", values=matrices, sample_keys=sites.sample_key.to_numpy(dtype=str))
    Path("structure_qc.json").write_text(json.dumps(qc, indent=2) + "\n")
    print(qc, flush=True)


def crop(archive):
    with np.load(archive, allow_pickle=False) as data:
        keys, full = data["sample_keys"], data["values"]
        if full.shape != (len(keys), 201, 201) or len(np.unique(keys)) != len(keys):
            raise ValueError("Unexpected full map shape or duplicate sample keys.")
        central = full[:, 50:151, 50:151].copy()
    del full
    qc = {**diagnostics(central, 101), "source_length": 201, "slice": [50, 151]}
    np.savez_compressed("pairing_201nt_center101.npz", values=central, sample_keys=keys)
    Path("crop_qc.json").write_text(json.dumps(qc, indent=2) + "\n")
    print(qc, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="operation", required=True)
    fold_parser = sub.add_parser("fold")
    fold_parser.add_argument("samples", type=Path)
    fold_parser.add_argument("config", type=Path)
    crop_parser = sub.add_parser("crop")
    crop_parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    if args.operation == "fold":
        fold(args.samples, args.config)
    else:
        crop(args.archive)


if __name__ == "__main__":
    main()
