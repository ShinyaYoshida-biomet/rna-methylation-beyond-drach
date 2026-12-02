import re
import numpy as np
import pandas as pd

BASES = 'ACGU'

def read_motifs(path):
    text = path.read_text()
    motifs = []
    for block in re.split(r'^MOTIF ', text, flags=re.M)[1:]:
        name = block.splitlines()[0].split()[0]
        lines = block.splitlines()
        index = next(i for i, line in enumerate(lines) if 'letter-probability matrix:' in line)
        width = int(re.search(r'\bw=\s*(\d+)', lines[index])[1])
        pwm = np.array([[float(x) for x in line.split()] for line in lines[index+1:index+1+width]])
        if pwm.shape != (width, 4) or not np.allclose(pwm.sum(axis=1), 1, atol=1e-3):
            raise ValueError('Invalid motif probability matrix')
        motifs.append((name, pwm))
    return motifs

def score(sequence, weights):
    encoded = np.array([BASES.index(b) for b in sequence.replace('T', 'U')])
    windows = np.lib.stride_tricks.sliding_window_view(encoded, len(weights))
    values = weights[np.arange(len(weights)), windows].sum(axis=1)
    position = int(values.argmax())
    return float(values[position]), position

def paired_interval(frame, resamples, seed):
    pairs = frame.pivot(index=['gene_id', 'pair_id'], columns='label', values='hit')
    difference = pairs.positive.astype(float) - pairs.candidate_negative.astype(float)
    grouped = difference.groupby(level='gene_id').agg(['sum', 'count'])
    rng = np.random.default_rng(seed)
    samples = rng.integers(len(grouped), size=(resamples, len(grouped)))
    estimates = grouped['sum'].to_numpy()[samples].sum(axis=1) / grouped['count'].to_numpy()[samples].sum(axis=1)
    return float(difference.mean()), *np.quantile(estimates, [0.025, 0.975]).tolist()

def evaluate(sites, fold, bounds, motifs, config, seed, view, *,
             sequence_column="sequence_101nt", center=50):
    a, b = bounds
    # None means descriptive scoring of the full discovery data, without
    # held-out confidence intervals. These motifs have no outer test set.
    train = sites if fold is None else sites[sites.fold != fold]
    test = sites if fold is None else sites[sites.fold == fold]
    controls = train.loc[train.label == 'candidate_negative', sequence_column].str[a:b]
    background = np.ones(4)
    for sequence in controls:
        for base in sequence.replace('T', 'U'):
            background[BASES.index(base)] += 1
    background /= background.sum()
    summaries, occurrences, matrices = [], [], []
    for motif, pwm in motifs:
        # Evaluation uses an explicit order-0 log2 likelihood score. It is
        # separate from STREME's internal higher-order discovery scoring.
        smoothed = (pwm + 1e-6) / (pwm + 1e-6).sum(axis=1, keepdims=True)
        weights = np.log2(smoothed / background)
        threshold = float(np.quantile([score(s, weights)[0] for s in controls], config['control_quantile'], method='higher'))
        rows = []
        for row in test.itertuples():
            value, position = score(getattr(row, sequence_column)[a:b], weights)
            rows.append({'fold': fold, 'view': view, 'motif': motif, 'sample_key': row.sample_key,
                         'gene_id': row.gene_id, 'pair_id': row.pair_id, 'label': row.label,
                         'score': value, 'threshold': threshold, 'hit': value >= threshold,
                         'start_relative_to_A': a + position - center})
        frame = pd.DataFrame(rows)
        rates = frame.groupby('label').hit.mean()
        if fold is None:
            effect, low, high = float(rates['positive'] - rates['candidate_negative']), None, None
        else:
            effect, low, high = paired_interval(frame, config['resamples'], seed)
        summaries.append({'fold': fold, 'view': view, 'motif': motif,
                          'consensus': ''.join(BASES[i] for i in pwm.argmax(axis=1)),
                          'width': len(pwm), 'positive_rate': rates['positive'],
                          'control_rate': rates['candidate_negative'], 'paired_rate_difference': effect,
                          'ci_low': low, 'ci_high': high, 'threshold': threshold,
                          'test_pairs': len(frame)//2, 'test_genes': frame.gene_id.nunique()})
        occurrences.extend(rows)
        for position, probabilities in enumerate(pwm):
            matrices.append({'fold': fold, 'view': view, 'motif': motif, 'position': position,
                             **dict(zip(BASES, probabilities.tolist()))})
    return summaries, occurrences, matrices
