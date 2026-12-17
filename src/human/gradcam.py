"""Find high-scoring four-base Grad-CAM intervals outside all DRACH motifs."""

import re
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch

from src.experiments.run_onehot_cnn import SequenceCNN


def plot_heatmap(maps, strong):
    # Calibrate colors on all positive test windows, then display the selected rows.
    ceiling = np.nanquantile(np.stack(list(maps.values())), 0.995)
    ordered = strong.sort_values(["peak_offset", "pair"])
    panel = np.stack([maps[pair] for pair in ordered.pair])
    palette = plt.get_cmap("YlOrRd").copy()
    palette.set_bad("#c4c7ca")
    plt.imsave(
        "strong_peaks.png",
        np.repeat(panel, 8, axis=1),
        cmap=palette,
        vmin=0,
        vmax=ceiling,
    )


def main():
    data = pd.read_table("anchors.tsv").sort_values(["split", "pair", "label"])
    assert data.groupby(["split", "label"]).size().tolist() == [2227, 2227, 8989, 8989]
    assert not data.duplicated(["split", "pair", "label"]).any()
    pred = (
        pd.read_table("predictions.tsv")
        .set_index(["fasta_header", "label", "sequence_101nt"])
        .cnn
    )
    net = SequenceCNN(32, 7, 0.2)
    net.load_state_dict(torch.load(sys.argv[1], weights_only=True, map_location="cpu"))
    net.eval()
    torch.set_num_threads(2)
    rng = np.random.default_rng(42)
    offsets = np.r_[np.arange(-22, -5), np.arange(3, 20)]
    motif = re.compile(r"(?=([AGT][AG]AC[ACT]))")
    records = []
    maps = {}
    for i in range(0, len(data), 128):
        batch = data.iloc[i : i + 128]
        seq = np.array([list(s) for s in batch.seq])
        x = torch.tensor(
            seq[:, None, :] == np.array(list("ACGT"))[None, :, None],
            dtype=torch.float32,
        )
        act = net.encoder[:5](x)
        logits = net.classifier(net.encoder[5](act)).flatten()
        ix = batch.split.to_numpy() == "test"
        if ix.any():
            keys = [(r.header, r.label, r.seq) for r in batch[ix].itertuples()]
            np.testing.assert_allclose(
                logits.sigmoid().detach().numpy()[ix], pred.loc[keys], atol=1e-5
            )
        grads = torch.autograd.grad(logits.sum(), act)[0]
        raw = (act * grads.mean(-1, keepdim=True)).sum(1).relu().detach().numpy()
        for r, cam in zip(batch.itertuples(), raw, strict=False):
            assert motif.match(r.seq, r.anchor - 2)
            starts = r.anchor + offsets
            mask = np.zeros(len(r.seq), bool)
            for match in motif.finditer(r.seq):
                mask[match.start() : match.start() + 5] = True
            if r.split == "test" and r.label == "positive":
                positions = r.anchor + np.arange(-22, 23)
                signal = np.interp(positions, 0.5 + 2 * np.arange(len(cam)), cam)
                signal[mask[positions]] = np.nan
                maps[r.pair] = signal
            available = np.array([not mask[j : j + 4].any() for j in starts])
            entry = {
                "split": r.split,
                "label": r.label,
                "pair": r.pair,
                "eligible_intervals": int(available.sum()),
            }
            if available.any():
                values = np.interp(
                    starts[:, None] + np.arange(4), 0.5 + 2 * np.arange(len(cam)), cam
                ).mean(1)
                maximum = values[available].max()
                tied = np.flatnonzero(available & (values == maximum))
                peak = rng.choice(tied)
                entry.update(
                    maximum=maximum,
                    peak_offset=offsets[peak],
                    other_in_101=len(list(motif.finditer(r.seq))) > 1,
                )
            records.append(entry)
    df = pd.DataFrame(records)
    train = df.query("split=='train'").maximum.dropna()
    cut = train.quantile(0.95)
    df["strong"] = df.maximum.gt(cut)
    pd.DataFrame(
        [[len(train), cut]], columns=["eligible_training_windows", "training_p95"]
    ).to_csv("cutoff.tsv", sep="\t", index=False)
    strong = df.query("split=='test' and label=='positive' and strong").copy()
    strong["peak_offset"] = strong.peak_offset.astype(int)
    strong.to_csv("strong.tsv", sep="\t", index=False)
    plot_heatmap(maps, strong)
    strong[["pair", "peak_offset"]].sort_values("pair").to_csv(
        "peak_positions.tsv", sep="\t", index=False
    )
    print(len(strong), "strong peaks")


if __name__ == "__main__":
    main()
