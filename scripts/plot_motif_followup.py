"""uv visualization of saved Pixi motif-follow-up results; no statistical tests."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, required=True)
    args = parser.parse_args()
    bins = pd.read_csv(args.results/'position_bins.tsv', sep='\t')
    tests = pd.read_csv(args.results/'position_tests.tsv', sep='\t')
    import json
    manifest = json.loads((args.results/'manifest.json').read_text())
    matrices = pd.read_csv(manifest['inputs']['matrices']['path'], sep='\t')
    directory = args.results/'figures'
    directory.mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(14, 5), constrained_layout=True)
    image = None
    limit = max(abs(bins.difference).max()*100, 1)
    for ax, view in zip(axes, ['upstream', 'downstream', 'full']):
        frame = bins[bins.view == view].copy()
        frame['row'] = 'fold '+frame.fold.astype(str)+' / '+frame.motif
        frame['bin'] = frame.bin_left.astype(str)+' to '+(frame.bin_right_exclusive-1).astype(str)
        column_order = frame.sort_values('bin_left')['bin'].drop_duplicates().tolist()
        table = frame.pivot(index='row', columns='bin', values='difference').reindex(columns=column_order)
        image = ax.imshow(table.to_numpy()*100, cmap='RdBu_r', vmin=-limit, vmax=limit, aspect='auto')
        ax.set(yticks=np.arange(len(table)), yticklabels=table.index,
               xticks=np.arange(len(table.columns)), xticklabels=table.columns,
               title=view + (' (supplementary)' if view == 'full' else ''),
               xlabel='Best qualifying match start relative to central A (nt)')
        ax.tick_params(axis='y', labelsize=7)
        ax.tick_params(axis='x', labelsize=8, rotation=40)
    fig.colorbar(image, ax=axes, label='Positive minus control occurrence (percentage points)', shrink=.7)
    passed = int((tests.holm_p < .05).sum())
    fig.suptitle(f'Held-out positional differences; {passed}/{len(tests)} tests pass joint Holm correction')
    fig.savefig(directory/'position_differences.png', dpi=180)
    plt.close(fig)
    family = matrices[(matrices.view == 'upstream') & matrices.motif.str.contains('GACGCCC')]
    groups = list(family.groupby(['fold', 'motif']))
    fig, axes = plt.subplots(len(groups), 1, figsize=(8, 5), constrained_layout=True)
    for ax, ((fold, motif), frame) in zip(np.atleast_1d(axes), groups):
        frame = frame.sort_values('position')
        test = tests[(tests.fold == fold) & (tests.view == 'upstream') &
                     (tests.motif == motif) & (tests.test == 'overall_occurrence')]
        if len(test) != 1:
            raise ValueError(f'Missing or duplicate occurrence test: {fold}, {motif}')
        test = test.iloc[0]
        image = ax.imshow(frame[['A','C','G','U']].to_numpy().T, vmin=0, vmax=1, cmap='Blues', aspect='auto')
        ax.set(yticks=range(4), yticklabels=list('ACGU'), xticks=range(len(frame)),
               xticklabels=range(1, len(frame)+1),
               title=f'Fold {fold}: {motif}\nOccurrence p={test.p_value:.4g}; Holm-adjusted p={test.holm_p:.4g}',
               xlabel='Position within motif')
    fig.colorbar(image, ax=np.atleast_1d(axes).tolist(), label='Base probability', shrink=.7)
    fig.suptitle('Related upstream probability matrices; discovery training sets overlap')
    fig.savefig(directory/'upstream_family_matrices.png', dpi=180)
    plt.close(fig)
    print(directory)


if __name__ == '__main__':
    main()
