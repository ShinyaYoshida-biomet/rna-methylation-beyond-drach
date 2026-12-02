"""Fit one planned model arm on the shared HeLa cohort and saved folds."""

import argparse
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import torch
from sklearn.exceptions import ConvergenceWarning
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits
from torch import nn

from .run_onehot_logistic import metric_values, one_hot_encode
from .run_structure_comparison import estimator, inner_splits


SEED = 42
MODELS = {
    "seq101": (101, None), "seq201": (201, None), "joint101": (101, 101),
    "jointcrop": (101, 101), "jointfull": (101, 201),
}


class CompactCNN(nn.Module):
    def __init__(self, with_structure):
        super().__init__()
        self.sequence = nn.Sequential(
            nn.Conv1d(4, 16, 7, padding=3), nn.GELU(),
            nn.AdaptiveAvgPool1d(5), nn.Flatten(),
        )
        self.structure = None
        if with_structure:
            self.structure = nn.Sequential(
                nn.MaxPool2d(5, stride=4, padding=2),
                nn.Conv2d(1, 8, 3, padding=1), nn.GELU(),
                nn.AdaptiveAvgPool2d((5, 5)), nn.Flatten(),
            )
        self.head = nn.Sequential(
            nn.Dropout(0.2), nn.Linear(80 + (200 if with_structure else 0), 16),
            nn.GELU(), nn.Dropout(0.2), nn.Linear(16, 1),
        )

    def forward(self, sequence, pairing=None):
        features = self.sequence(sequence)
        if self.structure is not None:
            features = torch.cat([features, self.structure(pairing)], dim=1)
        return self.head(features).squeeze(-1)


def report_fold(name, fold, y, training, train_prob, testing, test_prob, **settings):
    train_metrics = metric_values(y[training], train_prob)
    return {
        "model": name, "fold": fold, **settings,
        **{f"train_{k}": v for k, v in train_metrics.items()},
        **metric_values(y[testing], test_prob),
    }


def logistic(x, y, train, test, splits, fold):
    settings = {"seed": SEED, "max_iter": 4000}
    history = []
    for c in (0.001, 0.01, 0.1, 1.0):
        for inner, (fit, valid) in enumerate(splits):
            model = estimator(c, settings)
            model.fit(x[train[fit]], y[train[fit]])
            ap = average_precision_score(y[train[valid]], model.predict_proba(x[train[valid]])[:, 1])
            history.append({"model": "logistic", "fold": fold, "C": c, "inner_fold": inner, "inner_ap": ap})
    ranking = pd.DataFrame(history).groupby("C").inner_ap.mean()
    best_c = float(ranking.idxmax())
    model = estimator(best_c, settings)
    model.fit(x[train], y[train])
    probability = model.predict_proba(x[test])[:, 1]
    record = report_fold("logistic", fold, y, train, model.predict_proba(x[train])[:, 1],
                         test, probability, C=best_c, features=x.shape[1])
    return probability, record, history


def cnn(x, pairing, y, outer_train, test, inner, fold):
    torch.manual_seed(SEED + fold)
    generator = torch.Generator().manual_seed(SEED + fold)
    fit, valid = (outer_train[ix] for ix in inner)
    model = CompactCNN(pairing is not None)
    optimizer = torch.optim.AdamW(model.parameters(), lr=0.001, weight_decay=0.001)
    target = torch.as_tensor(y, dtype=torch.float32)
    batch_size = 128

    def logits(index):
        return model(x[index], None if pairing is None else pairing[index])

    def probabilities(indices):
        model.eval()
        with torch.no_grad():
            return np.concatenate([logits(index).sigmoid().numpy() for index in
                                   np.array_split(indices, (len(indices) + batch_size - 1) // batch_size)])

    best_ap, best_epoch, best = -np.inf, 0, None
    history = []
    for epoch in range(1, 16):
        model.train()
        shuffled = fit[torch.randperm(len(fit), generator=generator).numpy()]
        for start in range(0, len(shuffled), batch_size):
            batch = shuffled[start:start + batch_size]
            optimizer.zero_grad()
            loss = nn.functional.binary_cross_entropy_with_logits(logits(batch), target[batch])
            loss.backward()
            optimizer.step()
        train_prob, valid_prob = probabilities(fit), probabilities(valid)
        train_metrics, valid_metrics = metric_values(y[fit], train_prob), metric_values(y[valid], valid_prob)
        ap = valid_metrics["average_precision"]
        history.append({
            "model": "cnn", "fold": fold, "epoch": epoch, "train_ap": train_metrics["average_precision"],
            "inner_ap": ap, "train_log_loss": train_metrics["log_loss"], "inner_log_loss": valid_metrics["log_loss"],
        })
        if ap > best_ap + 0.0001:
            best_ap, best_epoch = ap, epoch
            best = {k: v.detach().clone() for k, v in model.state_dict().items()}
        if epoch - best_epoch >= 4:
            break
    model.load_state_dict(best)
    probability = probabilities(test)
    record = report_fold("cnn", fold, y, fit, probabilities(fit), test, probability,
                         selected_epoch=best_epoch, inner_ap=best_ap,
                         parameters=sum(p.numel() for p in model.parameters()))
    return probability, record, history


def model_arm(args):
    length, map_length = MODELS[args.arm]
    sites = pd.read_csv(args.samples, sep="\t").sort_values("sample_key").reset_index(drop=True)
    if not sites.sample_key.is_unique or set(sites.fold) != set(range(5)):
        raise ValueError("Expected unique keys and folds 0–4.")
    if sites.groupby("gene_id").fold.nunique().max() != 1 or sites.groupby("pair_id").fold.nunique().max() != 1:
        raise ValueError("Gene or matched pair crosses folds.")
    sequences = sites[f"sequence_{length}nt"]
    if not sequences.str.fullmatch(f"[ACGT]{{{length}}}").all():
        raise ValueError("Invalid model input sequence.")
    one_hot = one_hot_encode(sequences, length)
    tensor = torch.from_numpy(one_hot.reshape(-1, length, 4).transpose(0, 2, 1).copy()).float()
    pairing = None
    if map_length is not None:
        with np.load(args.pairing, allow_pickle=False) as data:
            keys = pd.Index(data["sample_keys"])
            order = keys.get_indexer(sites.sample_key)
            maps = data["values"]
            if (order < 0).any() or maps.shape != (len(keys), map_length, map_length):
                raise ValueError("Pairing features do not align with sample keys and map dimensions.")
            pairing = torch.from_numpy(maps[order, None, :, :])
    y = sites.label.eq("positive").astype(int).to_numpy()
    genes = sites.gene_id.to_numpy()
    models = ["logistic", "cnn"] if map_length is None else ["cnn"]
    predictions, metrics, history = [], [], []
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    with threadpool_limits(limits=1), warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        for fold in range(5):
            train = np.flatnonzero(sites.fold.to_numpy() != fold)
            test = np.flatnonzero(sites.fold.to_numpy() == fold)
            splits = inner_splits(y[train], genes[train], {"inner_splits": 3, "seed": SEED})
            for model in models:
                if model == "logistic":
                    proba, record, logs = logistic(one_hot, y, train, test, splits, fold)
                else:
                    proba, record, logs = cnn(tensor, pairing, y, train, test, splits[0], fold)
                if not np.isfinite(proba).all():
                    raise ValueError("Nonfinite probabilities.")
                frame = sites.loc[test, ["sample_key", "pair_id", "gene_id", "label", "fold"]].copy()
                predictions.append(frame.assign(arm=args.arm, model=model, y=y[test], probability=proba))
                metrics.append(record)
                history.extend(logs)
                print(f"{args.arm} {model}, fold {fold}: AP={record['average_precision']:.4f}", flush=True)
    pd.concat(predictions).to_csv("oof_predictions.tsv", sep="\t", index=False)
    pd.DataFrame(metrics).to_csv("fold_metrics.tsv", sep="\t", index=False)
    filename = "training_diagnostics.tsv" if map_length is None else "learning_curves.tsv"
    pd.DataFrame(history).to_csv(filename, sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("arm", choices=MODELS)
    parser.add_argument("samples", type=Path)
    parser.add_argument("pairing", type=Path, nargs="?")
    args = parser.parse_args()
    if (MODELS[args.arm][1] is None) != (args.pairing is None):
        parser.error("A pairing archive is required exactly for the joint arms.")
    model_arm(args)


if __name__ == "__main__":
    main()
