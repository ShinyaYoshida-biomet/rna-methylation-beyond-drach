"""Evaluate a frozen checkpoint or refit with a grouped inner split."""

import copy
import json
import sys
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from torch.utils.data import DataLoader, TensorDataset

from src.experiments.run_onehot_cnn import SequenceCNN, _probabilities
from src.experiments.run_onehot_logistic import metric_values


def features(series):
    seq = np.array([list(s) for s in series])
    assert seq.shape[1] == 101 and np.isin(seq, list("ACGTN")).all()
    return torch.from_numpy(
        np.stack([seq == b for b in "ACGT"], axis=1).astype("float32")
    )


def fit(train, net, cfg):
    y = torch.tensor(train.label.eq("positive").to_numpy(dtype="float32"))
    x = features(train.sequence_101nt)
    a, b = next(
        StratifiedGroupKFold(5, shuffle=True, random_state=42).split(
            train, y, train.pair_id
        )
    )
    assert not set(train.pair_id[a]) & set(train.pair_id[b])
    opt = torch.optim.AdamW(
        net.parameters(), lr=cfg["learning_rate"], weight_decay=cfg["weight_decay"]
    )
    loader = DataLoader(
        TensorDataset(x[a], y[a]),
        batch_size=cfg["batch_size"],
        shuffle=True,
        generator=torch.Generator().manual_seed(42),
    )
    best = -1
    history = []
    for epoch in range(1, cfg["max_epochs"] + 1):
        net.train()
        for xx, yy in loader:
            opt.zero_grad()
            torch.nn.functional.binary_cross_entropy_with_logits(net(xx), yy).backward()
            opt.step()
        auc = roc_auc_score(y[b], _probabilities(net, x[b], 64))
        history.append((epoch, auc))
        if auc > best + cfg["minimum_delta"]:
            best, chosen, weights = auc, epoch, copy.deepcopy(net.state_dict())
        if epoch - chosen >= cfg["patience"]:
            break
    net.load_state_dict(weights)
    torch.save(weights, "model.pt")
    pd.DataFrame(history, columns=["epoch", "validation_auroc"]).to_csv(
        "epochs.tsv", sep="\t", index=False
    )
    print("Best epoch", chosen, "inner AUROC", best)


def main(config, checkpoint):
    import matplotlib.pyplot as plt
    from sklearn.metrics import RocCurveDisplay

    cfg = tomllib.loads(Path(config).read_text())["model"]
    data = pd.read_table("hs.tsv", keep_default_na=False)
    train = data.query("split=='train'").reset_index(drop=True)
    test = data.query("split=='test'").reset_index(drop=True)
    torch.manual_seed(42)
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    net = SequenceCNN(cfg["channels"], cfg["kernel_size"], cfg["dropout"])
    if checkpoint == "train":
        fit(train, net, cfg)
    else:
        net.load_state_dict(
            torch.load(checkpoint, weights_only=True, map_location="cpu")
        )
    p = _probabilities(net, features(test.sequence_101nt), 64)
    target = test.label.eq("positive")
    scores = metric_values(target, p)
    Path("cnn_metrics.json").write_text(
        json.dumps({"test": len(test), "scores": scores}, indent=2) + "\n"
    )
    test.assign(cnn=p).to_csv("predictions.tsv", sep="\t", index=False)
    RocCurveDisplay.from_predictions(target, p, name="Human 1D CNN")
    plt.plot([0, 1], [0, 1], ls="--", color="gray")
    plt.title("Human DeepM6ASeq · Published test split")
    plt.savefig("roc.png", dpi=180, bbox_inches="tight")
    plt.close()


if __name__ == "__main__":
    main(*sys.argv[1:])
