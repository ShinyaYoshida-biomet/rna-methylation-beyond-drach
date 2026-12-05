"""Locate enriched matrix hits and replace each hit in the saved CNN's input."""
import argparse
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from src.experiments.run_onehot_cnn import SequenceCNN
from src.motifs.chipmunk import read_chipmunk

BASES = "ACGT"


def flank(row, side):
    start = row.anchor + (-22 if side == "five" else 3)
    return start, row.seq[start:start + 20]


def scan(model, sites, matrices, result, side):
    controls = sites.query("split == 'train' and label == 'candidate_negative'")
    background = "".join(flank(row, side)[1] for row in controls.itertuples())
    counts = np.array([1 + background.count(base) for base in BASES])
    output = []
    for motif in result.itertuples():
        pwm = matrices[motif.motif]
        width = len(pwm)
        if width != 4:
            raise ValueError("This exhaustive substitution analysis expects four-base matrices")
        weights = np.log2(((pwm + 1e-6) / (pwm + 1e-6).sum(axis=1, keepdims=True)) / (counts / counts.sum()))
        words = list(product(range(4), repeat=width))
        scores = {"".join(BASES[i] for i in word): weights[np.arange(width), word].sum() for word in words}
        replacements = torch.tensor([w for w, score in zip(words, scores.values()) if score < motif.threshold])
        replacement_bases = torch.nn.functional.one_hot(replacements, 4).permute(0, 2, 1).float()
        if not len(replacements):
            raise ValueError("No subthreshold replacement words")
        records = []
        for row in sites.query("split == 'test'").itertuples():
            start, window = flank(row, side)
            for offset in range(len(window) - width + 1):
                word = window[offset:offset + width]
                if scores[word] < motif.threshold:
                    continue
                pos = start + offset
                enc = np.array(list(row.seq)) == np.array(list(BASES))[:, None]
                x = torch.from_numpy(enc.astype('float32'))
                original = model(x[None]).item()
                variants = x.repeat(len(replacements), 1, 1)
                variants[:, :, pos:pos + width] = replacement_bases
                delta = original - model(variants).mean().item()
                gap = row.anchor - 2 - (pos + width) if side == 'five' else pos - (row.anchor + 3)
                records.append(dict(side=side, motif=motif.consensus, label=row.label, pair=row.pair,
                                    matched_word=word, center_from_A=pos + (width-1)/2 - row.anchor,
                                    gap_nt=gap, logit_drop=delta))
        hits = pd.DataFrame(records)
        for label, rate in [('positive', motif.positive), ('candidate_negative', motif.control)]:
            assert hits.loc[hits.label == label, 'pair'].nunique() == round(rate * motif.pairs)
        output.append(hits)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('anchors', 'enrichment', 'five', 'three', 'checkpoint'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    sites = pd.read_csv(args.anchors, sep='\t')
    selected = pd.read_csv(args.enrichment, sep='\t').query("analysis == 'original' and holm < .05 and positive > control")
    model = SequenceCNN(32, 7, .2)
    model.load_state_dict(torch.load(args.checkpoint, weights_only=True, map_location='cpu'))
    model.eval()
    torch.set_num_threads(2)
    frames = []
    with torch.inference_mode():
        for side, group in selected.groupby('side'):
            matrices, _, _ = read_chipmunk(getattr(args, side))
            frames.extend(scan(model, sites, dict(matrices), group, side))
    hits = pd.concat(frames, ignore_index=True)
    hits.to_csv('hits.tsv', sep='\t', index=False)
    rows = []
    for keys, group in hits.groupby(['side', 'motif', 'label']):
        effects = group.groupby('pair').logit_drop.mean()
        rows.append(dict(zip(['side', 'motif', 'label'], keys), hits=len(group), windows=len(effects),
                         gap_q25=group.gap_nt.quantile(.25), gap_median=group.gap_nt.median(),
                         gap_q75=group.gap_nt.quantile(.75), center_median=group.center_from_A.median(),
                         mean_logit_drop=effects.mean(), fraction_lower=(effects > 0).mean()))
    pd.DataFrame(rows).to_csv('summary.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main()
