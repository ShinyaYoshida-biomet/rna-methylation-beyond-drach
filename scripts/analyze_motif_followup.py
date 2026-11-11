"""Read saved motif artifacts; export descriptive PWM similarity and positional tests.

Run with the motif Pixi environment. Does not modify the source run.
"""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import platform

import numpy as np
import pandas as pd

EDGES = {'upstream': [-50, -38, -26, -14, -2],
         'downstream': [3, 15, 27, 39, 51],
         'full': [-50, -30, -10, 10, 30, 51]}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def similarity(a, b):
    """Forward-only, uniform-centered cosine with unaligned-column penalty.

    Norms include entire motifs. Require >=70% of shorter motif to overlap.
    Descriptive score, not a calibrated motif-match p-value.
    """
    a, b = a - .25, b - .25
    denominator = np.linalg.norm(a) * np.linalg.norm(b)
    if denominator == 0:
        return 0., 0, 0
    minimum = max(min(4, len(a), len(b)), int(np.ceil(.7 * min(len(a), len(b)))))
    options = []
    for shift in range(-len(b) + minimum, len(a) - minimum + 1):
        left, right = max(0, shift), min(len(a), shift + len(b))
        if right - left >= minimum:
            score = (a[left:right] * b[left-shift:right-shift]).sum() / denominator
            options.append((float(score), shift, right-left))
    return max(options)


def holm(p):
    order = np.argsort(p)
    result = np.empty(len(p))
    result[order] = np.minimum(1, np.maximum.accumulate(np.asarray(p)[order] * np.arange(len(p), 0, -1)))
    return result


def position_tests(frame, edges, permutations, seed):
    # Each sequence contributes only its saved best hit, including ties as
    # resolved by the original scanner. No subthreshold positions are counted.
    keys = ['gene_id', 'pair_id']
    assert not frame.duplicated(keys + ['label']).any()
    pos = frame[frame.label == 'positive'].set_index(keys).sort_index()
    neg = frame[frame.label == 'candidate_negative'].set_index(keys).sort_index()
    assert pos.index.equals(neg.index)
    assert len(pos) and pos.index.get_level_values('gene_id').nunique() > 1
    def indicators(data):
        x = data.start_relative_to_A.to_numpy()
        hit = data.hit.to_numpy(dtype=bool)
        result = np.column_stack([hit & (x >= lo) & (x < hi) for lo, hi in zip(edges[:-1], edges[1:])]).astype(float)
        assert np.array_equal(result.sum(axis=1), hit.astype(float))
        return result
    a, b = indicators(pos), indicators(neg)
    delta = a - b
    gene = pd.DataFrame(delta, index=pos.index).groupby(level='gene_id').sum().to_numpy()
    pooled = (a.sum(axis=0) + b.sum(axis=0))
    fractions = pooled / pooled.sum() if pooled.sum() else np.zeros(len(edges)-1)
    # Remove overall occurrence difference to examine redistribution among bins.
    shape = gene - gene.sum(axis=1, keepdims=True) * fractions
    rng = np.random.default_rng(seed)
    signs = rng.choice(np.array([-1., 1.]), size=(permutations, len(gene)))
    null = signs @ gene
    null_shape = signs @ shape
    observed = gene.sum(axis=0)
    statistics = [abs(observed.sum()), np.abs(observed).max(), np.abs(shape.sum(axis=0)).max()]
    simulated = [np.abs(null.sum(axis=1)), np.abs(null).max(axis=1), np.abs(null_shape).max(axis=1)]
    p = [(1 + int((v >= s - 1e-10).sum())) / (permutations + 1) for s, v in zip(statistics, simulated)]
    rows = [{'bin_left': lo, 'bin_right_exclusive': hi, 'positive_hits': int(a[:, i].sum()),
             'control_hits': int(b[:, i].sum()), 'test_pairs': len(pos),
             'positive_rate': a[:, i].mean(), 'control_rate': b[:, i].mean(),
             'difference': delta[:, i].mean()} for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:]))]
    return p, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-dir', type=Path, required=True)
    parser.add_argument('--output-root', type=Path, default=Path('artifacts/motif_followup'))
    parser.add_argument('--permutations', type=int, default=9999)
    parser.add_argument('--seed', type=int, default=42)
    args = parser.parse_args()
    if args.permutations < 99:
        parser.error('Use at least 99 permutations')
    files = {name: args.run_dir/'summary'/f'{name}.tsv' for name in ['motifs', 'matrices', 'occurrences']}
    identity = {'inputs': {k: {'path': str(p.resolve()), 'sha256': digest(p)} for k, p in files.items()},
                'source_sha256': digest(Path(__file__)), 'seed': args.seed,
                'permutations': args.permutations, 'bins': EDGES,
                'pixi_lock_sha256': digest(Path('workflows/motif_discovery/pixi.lock')),
                'python': platform.python_version(), 'numpy': np.__version__, 'pandas': pd.__version__}
    out = args.output_root / hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:12]
    if out.exists():
        raise FileExistsError(f'Output exists: {out}; choose a new output root to repeat')
    motifs, matrices, occurrences = [pd.read_csv(files[k], sep='\t') for k in files]
    assert occurrences.hit.dtype == bool
    assert set(occurrences.label) == {'positive', 'candidate_negative'}
    key = ['fold', 'view', 'motif']
    assert not motifs.duplicated(key).any()
    assert set(map(tuple, motifs[key].to_numpy())) == set(map(tuple, occurrences[key].drop_duplicates().to_numpy()))
    pwms = {}
    for k, group in matrices.groupby(key):
        group = group.sort_values('position')
        assert group.position.tolist() == list(range(len(group)))
        pwm = group[['A', 'C', 'G', 'U']].to_numpy()
        assert np.allclose(pwm.sum(axis=1), 1, atol=1e-3)
        pwms[k] = pwm
    similarities = []
    for a, b in itertools.combinations(pwms, 2):
        if a[1] != b[1] or a[0] == b[0]:
            continue
        value, shift, overlap = similarity(pwms[a], pwms[b])
        similarities.append(dict(view=a[1], fold_a=a[0], motif_a=a[2], fold_b=b[0], motif_b=b[2],
                                 similarity=value, shift_b_relative_to_a=shift, overlap=overlap))
    tests, bins = [], []
    for i, (k, frame) in enumerate(occurrences.groupby(key, sort=True)):
        p, rows = position_tests(frame, EDGES[k[1]], args.permutations, args.seed + i)
        meta = dict(zip(key, k))
        for name, value in zip(['overall_occurrence', 'any_position_bin', 'position_shape'], p):
            tests.append({**meta, 'test': name, 'p_value': value})
        bins.extend([{**meta, **row} for row in rows])
    tests = pd.DataFrame(tests)
    tests['holm_p'] = holm(tests.p_value)
    out.mkdir(parents=True)
    pd.DataFrame(similarities).sort_values('similarity', ascending=False).to_csv(out/'matrix_similarity.tsv', sep='\t', index=False)
    tests.to_csv(out/'position_tests.tsv', sep='\t', index=False)
    pd.DataFrame(bins).to_csv(out/'position_bins.tsv', sep='\t', index=False)
    identity['outputs'] = {p.name: digest(p) for p in sorted(out.glob('*.tsv'))}
    (out/'manifest.json').write_text(json.dumps(identity, indent=2) + '\n')
    print(out)
    print(tests.groupby('test')[['p_value', 'holm_p']].min().to_string())
    print('Tests passing joint Holm 0.05:', int((tests.holm_p < .05).sum()))


if __name__ == '__main__':
    main()
