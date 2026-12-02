"""Discover motifs in HeLa positives and score the same motifs in matched controls."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import file_digest
from itertools import combinations
import json
from pathlib import Path
import platform
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
from xml.sax.saxutils import escape

import numpy as np
import pandas as pd

from scripts.analyze_motif_followup import EDGES, holm, position_tests, similarity
from src.motifs.evaluate import BASES, evaluate
from src.motifs.prepare import VIEWS, prepare


CONFIG = {'control_quantile': 0.95, 'resamples': 2000}
SEED = 42
PERMUTATIONS = 9999
EXPECTED_PAIRS = 1917
KEYS = ['view', 'fold', 'motif']
P_VALUE_NAMES = ['overall_occurrence', 'any_position_bin', 'position_shape']
VIEW_LABELS = {
    'upstream': '48 nt before DRACH (5′ side)',
    'downstream': '48 nt after DRACH (3′ side)',
    'full': 'Full 101 nt (includes DRACH)',
}
JAR_SHA256 = '1dc81253be3dd016eff39a58d8ae142d9b6cccf1317a402596ae84715fd00b57'
JAR_URL = 'https://autosome.org/ChIPMunk/chipmunk_v8.jar'


def sha256(path):
    with path.open('rb') as handle:
        return file_digest(handle, 'sha256').hexdigest()


def read_chipmunk(path):
    """Read ChIPHorde count rows, treating its T row as U in RNA-oriented output."""
    text = path.read_text()
    count = re.search(r'^INFO\|found (\d+) motifs?, used (\d+) sequences$', text, re.M)
    if not count:
        raise ValueError(f'Missing ChIPHorde result header in {path}')
    motifs, scores = [], []
    for rank, block in enumerate(re.split(r'^MOTF\|', text, flags=re.M)[1:], 1):
        fields = dict(line.split('|', 1) for line in block.splitlines() if '|' in line)
        counts = np.array([fields[base].split() for base in 'ACGT'], dtype=float).T
        sums = counts.sum(axis=1, keepdims=True)
        if (counts.shape != (int(fields['LENG']), 4) or not 4 <= len(counts) <= 12
                or not np.isfinite(counts).all() or (counts < 0).any() or (sums <= 0).any()):
            raise ValueError(f'Invalid ChIPHorde count matrix in {path}')
        name = f'ChIPMunk-{rank}'
        motifs.append((name, counts / sums))
        scores.append({'motif': name, 'discovery_rank': rank, 'chipmunk_kdic': float(fields['KDIC']),
                       'discovery_alignment_sequences': int(fields['SEQS'])})
    if len(motifs) != int(count[1]) or len(motifs) > 5:
        raise ValueError(f'ChIPHorde motif count mismatch in {path}')
    return motifs, scores, int(count[2])


def load_full(path):
    sites = pd.read_csv(path, sep='\t', keep_default_na=False)
    sites['sample_key'] = sites.pair_id + '|' + sites.label
    labels = sites.groupby('pair_id').label.agg(frozenset)
    matching = sites.groupby('pair_id')[['gene_id', 'strand', 'chrom', 'region_class', 'drach_5mer']].nunique()
    if (len(sites) != 2 * EXPECTED_PAIRS or len(labels) != EXPECTED_PAIRS
            or not labels.eq(frozenset({'positive', 'candidate_negative'})).all()
            or not matching.eq(1).all().all() or sites.gene_id.eq('').any()
            or not sites.sequence_101nt.str.fullmatch('[ACGT]{101}').all()
            or not sites.sequence_101nt.str[48:53].eq(sites.drach_5mer).all()
            or not sites.drach_5mer.str.fullmatch('[AGT][AG]AC[ACT]').all()):
        raise ValueError('Invalid full matched HeLa cohort')
    return sites.sort_values('sample_key').reset_index(drop=True)


def discover(sites, fold, view, jar, raw):
    train = sites if fold is None else sites.loc[sites.fold != fold]
    positive = train.loc[train.label == 'positive'].sort_values('sample_key')
    left, right = VIEWS[view]
    directory = raw / ('full' if fold is None else f'fold_{fold}') / view
    directory.mkdir(parents=True)
    fasta = '\n'.join(f'>{index}\n{sequence[left:right].replace("T", "U")}'
                      for index, sequence in enumerate(positive.sequence_101nt)) + '\n'
    input_path = directory / 'positive.fa'
    input_path.write_text(fasta)
    command = ['java', '-Xmx768m', '-cp', str(jar), 'ru.autosome.ChIPHorde',
               ','.join(['4:12'] * 5), 'mask', 'no', '0.0', 'r:positive.fa',
               '24', '10', '1', '1', 'random', 'auto']
    (directory / 'command.json').write_text(json.dumps({
        'argv': command, 'training_positives': len(positive), 'fasta_sha256': sha256(input_path),
    }, indent=2) + '\n')
    print(f'Discovering {directory.parent.name}/{view} on {len(positive)} positives', flush=True)
    records = directory / 'chipmunk.txt'
    try:
        with records.open('w') as out, (directory / 'stderr.log').open('w') as err:
            subprocess.run(command, cwd=directory, stdout=out, stderr=err, check=True, timeout=480)
    finally:
        input_path.unlink()
    motifs, metadata, used = read_chipmunk(records)
    if used != len(positive):
        raise ValueError(f'ChIPHorde used {used} of {len(positive)} sequences in {directory}')
    print(f'Finished {directory.parent.name}/{view} with {len(motifs)} motifs', flush=True)
    return fold, view, motifs, metadata


def heldout_tests(occurrences, matrices):
    tests, bins, alignments = [], [], []
    for index, (key, frame) in enumerate(occurrences.groupby(KEYS, sort=True)):
        view, _, _ = key
        p_values, counts = position_tests(frame, EDGES[view], PERMUTATIONS, SEED + index)
        metadata = dict(zip(KEYS, key))
        tests.extend({**metadata, 'test': test, 'p_value': p}
                     for test, p in zip(P_VALUE_NAMES, p_values, strict=True))
        bins.extend({**metadata, **count} for count in counts)
    tests = pd.DataFrame(tests, columns=[*KEYS, 'test', 'p_value'])
    tests['holm_p'] = holm(tests.p_value)
    tests.sort_values(['holm_p', 'p_value', *KEYS, 'test']).to_csv('position_tests.tsv', sep='\t', index=False)
    pd.DataFrame(bins).to_csv('position_bins.tsv', sep='\t', index=False)
    for view, frame in matrices.groupby('view', sort=True):
        motifs = [(key, rows.sort_values('position')[list(BASES)].to_numpy())
                  for key, rows in frame.groupby(['fold', 'motif'], sort=True)]
        for ((fold_a, motif_a), a), ((fold_b, motif_b), b) in combinations(motifs, 2):
            if fold_a != fold_b:
                value, shift, overlap = similarity(a, b)
                alignments.append({'view': view, 'fold_a': fold_a, 'motif_a': motif_a,
                                   'fold_b': fold_b, 'motif_b': motif_b, 'similarity': value,
                                   'shift_b_relative_to_a': shift, 'overlap': overlap})
    fields = ['view', 'fold_a', 'motif_a', 'fold_b', 'motif_b', 'similarity', 'shift_b_relative_to_a', 'overlap']
    pd.DataFrame(alignments, columns=fields).sort_values('similarity', ascending=False).to_csv(
        'matrix_similarity.tsv', sep='\t', index=False)
    return tests


def plot_summary(summaries, tests=None):
    """Draw a compact aggregate view without adding plotting dependencies to Pixi."""
    heldout = tests is not None
    if heldout:
        occurrence = tests.loc[tests.test == 'overall_occurrence', KEYS + ['p_value', 'holm_p']]
        joined = summaries.merge(occurrence, on=KEYS, validate='one_to_one')
        if (len(joined) != len(summaries) or len(occurrence) != len(summaries)
                or len(tests) != len(P_VALUE_NAMES) * len(summaries)
                or not np.allclose(joined.occurrence_p, joined.p_value)
                or not np.allclose(joined.occurrence_holm_p, joined.holm_p)):
            raise ValueError('The saved occurrence results and joint tests do not match')
    width, height = 1050, 460 if heldout else 390
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
           '<rect width="100%" height="100%" fill="#f1f6f7"/>',
           '<g font-family="sans-serif" fill="#153247">']

    def text(x, y, value, size=14, bold=False, anchor='start'):
        weight = 'bold' if bold else 'normal'
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" '
                   f'text-anchor="{anchor}">{escape(value)}</text>')

    title = 'ChIPMunk motifs on held-out genes' if heldout else 'ChIPMunk candidates from all positives'
    text(28, 42, title, 25, True)
    caption = ('Each row represents one held-out fold. Each dot represents one motif.' if heldout
               else 'Exploratory hit rates from the same cohort used to discover the motifs.')
    text(28, 69, caption, 15)
    effects = 100 * summaries.paired_rate_difference
    limit = max(5, int(np.ceil(effects.abs().max() / 5)) * 5)
    for index, view in enumerate(VIEWS):
        left = 28 + index * 336
        start, end = left + (57 if heldout else 18), left + 304
        center = (start + end) / 2

        def x(value):
            return center + value / limit * (end - center)

        panel_height = 288 if heldout else 239
        svg.append(f'<rect x="{left}" y="89" width="322" height="{panel_height}" rx="10" fill="white"/>')
        text(left + 18, 120, VIEW_LABELS[view], 17, True)
        svg.append(f'<line x1="{center}" x2="{center}" y1="133" y2="285" stroke="#a7b8bf"/>')
        svg.append(f'<line x1="{start}" x2="{end}" y1="285" y2="285" stroke="#a7b8bf"/>')
        for offset in (-limit, 0, limit):
            text(x(offset), 309, f'{offset:d}', 12, anchor='middle')
        panel = summaries.loc[summaries.view == view]
        if heldout:
            for fold in sorted(panel.fold.unique()):
                text(left + 15, 151 + 27 * fold, f'Fold {fold}', 10)
        for row_index, row in enumerate(panel.itertuples()):
            y = 148 + 27 * row.fold if heldout else 150 + 28 * row_index
            y += 3 * (row.discovery_rank - 3) if heldout else 0
            effect_x = x(100 * row.paired_rate_difference)
            color = '#9d2439' if heldout and row.occurrence_holm_p < 0.05 else '#087e85'
            svg.append(f'<circle cx="{effect_x}" cy="{y}" r="4.2" fill="{color}"/>')
            if not heldout:
                place = 'start' if effect_x < center else 'end'
                text(effect_x + (8 if place == 'start' else -8), y + 4, row.consensus, 12, anchor=place)
        if heldout and not panel.empty:
            best = panel.sort_values(['occurrence_p', 'fold', 'discovery_rank']).iloc[0]
            holm_p = '1.0' if best.occurrence_holm_p == 1 else f'{best.occurrence_holm_p:.4g}'
            text(left + 16, 340, f'Lowest raw occurrence p · {best.consensus} (fold {best.fold})', 11.5, True)
            text(left + 16, 360, f'Raw p = {best.occurrence_p:.4f}   ·   Holm p = {holm_p}', 12)
    axis_y = 402 if heldout else 353
    text(width / 2, axis_y, 'Positive minus matched-control motif hit rate (percentage points)', 14, anchor='middle')
    if heldout:
        n = int(tests.holm_p.lt(0.05).sum())
        text(width / 2, 430, f'{n} of {len(tests)} occurrence and position tests pass joint Holm correction (α = 0.05).',
             14, True, 'middle')
    svg.append('</g></svg>')
    Path('motifs.svg').write_text('\n'.join(svg) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--sites', type=Path)
    inputs.add_argument('--plot-from', type=Path, help='Render a figure from a saved motifs.tsv.')
    parser.add_argument('--position-tests', type=Path, help='Saved joint tests for a held-out figure.')
    parser.add_argument('--folds', type=Path, help='Saved outer folds. Omit for exploratory full-cohort discovery.')
    parser.add_argument('--jar', type=Path)
    parser.add_argument('--workers', type=int, default=3)
    args = parser.parse_args()
    if args.plot_from:
        summaries = pd.read_csv(args.plot_from, sep='\t')
        heldout = 'occurrence_p' in summaries
        if heldout != bool(args.position_tests) or args.jar or args.folds:
            parser.error('Supply saved joint tests only for a held-out figure; omit discovery inputs')
        tests = pd.read_csv(args.position_tests, sep='\t') if heldout else None
        plot_summary(summaries, tests)
        return
    if args.position_tests:
        parser.error('--position-tests requires --plot-from')
    if args.workers < 1 or not args.jar or sha256(args.jar) != JAR_SHA256:
        parser.error('Use one or more workers and the pinned official ChIPMunk v8 JAR')

    with TemporaryDirectory(prefix='chipmunk-preparation-') as preparation:
        if args.folds:
            sites, diagnostics = prepare(Path('.'), {'path': args.sites, 'folds': args.folds,
                                         'expected_pairs': EXPECTED_PAIRS}, Path(preparation))
        else:
            sites, diagnostics = load_full(args.sites), None
    folds = range(5) if args.folds else [None]
    raw = Path('discovery')
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs = [pool.submit(discover, sites, fold, view, args.jar.resolve(), raw)
                for fold in folds for view in VIEWS]
        discovered = [job.result() for job in jobs]
    shutil.make_archive('discovery', 'zip', root_dir='.', base_dir=raw)

    summaries, occurrences, matrices = [], [], []
    for fold, view, motifs, metadata in discovered:
        summary, hits, weights = evaluate(sites, fold, VIEWS[view], motifs,
                                           CONFIG, SEED + (fold or 0), view)
        for row, fields in zip(summary, metadata, strict=True):
            row.update(fields)
        summaries.extend(summary)
        occurrences.extend(hits)
        matrices.extend(weights)
    if not summaries:
        raise ValueError('ChIPMunk recovered no motifs in any view')
    summaries, occurrences, matrices = map(pd.DataFrame, (summaries, occurrences, matrices))
    occurrences.to_csv('occurrences.tsv', sep='\t', index=False)
    matrices.to_csv('matrices.tsv', sep='\t', index=False)
    tests = None
    if args.folds:
        tests = heldout_tests(occurrences, matrices)
        occurrence = tests.query("test == 'overall_occurrence'")
        summaries = summaries.merge(occurrence.drop(columns='test'), on=KEYS, validate='one_to_one')
        summaries = summaries.rename(columns={'p_value': 'occurrence_p', 'holm_p': 'occurrence_holm_p'})
        summaries = summaries.sort_values(['occurrence_holm_p', 'occurrence_p', *KEYS])
        print(f'Joint Holm correction: {tests.holm_p.lt(0.05).sum()}/{len(tests)} tests pass', flush=True)
    else:
        summaries = summaries.drop(columns=['fold', 'ci_low', 'ci_high'])
        summaries = summaries.rename(columns={'test_pairs': 'discovery_pairs', 'test_genes': 'discovery_genes'})
    summaries.to_csv('motifs.tsv', sep='\t', index=False)
    plot_summary(summaries, tests)
    outputs = [path for path in Path('.').iterdir() if path.is_file()]
    manifest = {
        'mode': 'held_out_genes' if args.folds else 'in_sample_full_cohort',
        'discovery': 'ChIPHorde v8; single-strand mode; positive-only; sequential masking',
        'discovery_randomness': 'ChIPMunk v8 uses stochastic searches and exposes no RNG seed in its CLI.',
        'jar': {'source': JAR_URL, 'sha256': JAR_SHA256},
        'java': subprocess.run(['java', '-version'], capture_output=True, text=True, check=True).stderr.strip(),
        'versions': {'python': platform.python_version(), 'numpy': np.__version__, 'pandas': pd.__version__},
        'input_hashes': {'sites': sha256(args.sites), 'folds': sha256(args.folds) if args.folds else None},
        'pairs': EXPECTED_PAIRS, 'views': VIEWS, 'motifs_reported': len(summaries),
        'fold_diagnostics': diagnostics, 'evaluation': CONFIG,
        'permutations': PERMUTATIONS if args.folds else None, 'evaluation_seed': SEED,
        'file_hashes': {path.name: sha256(path) for path in sorted(outputs)},
    }
    Path('manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')


if __name__ == '__main__':
    main()
