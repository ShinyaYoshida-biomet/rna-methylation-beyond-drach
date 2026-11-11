"""Nested gene-grouped logistic comparison; execute with uv."""
import argparse
from pathlib import Path
import platform
import tomllib
import warnings
import joblib
import numpy as np
import pandas as pd
import sklearn
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits
from .run_onehot_logistic import one_hot_encode, metric_values
from src.structure.common import ROOT, sha, identity_hash, complete, verify, write_json
from src.structure.validate import validate, upper_triangle

def estimator(C, config):
    return make_pipeline(StandardScaler(), LogisticRegression(C=C, solver='liblinear',
        max_iter=config['max_iter'], random_state=config['seed']))

def inner_splits(y, genes, config):
    splits = list(StratifiedGroupKFold(n_splits=config['inner_splits'], shuffle=True,
        random_state=config['seed']).split(np.zeros(len(y)), y, groups=genes))
    for train, test in splits:
        if set(genes[train]) & set(genes[test]):
            raise ValueError('Inner gene leakage')
        if len(np.unique(y[test])) != 2 or len(np.unique(y[train])) != 2:
            raise ValueError('Inner split missing a class')
    return splits

def compare_intervals(frame, config):
    groups = [np.flatnonzero(frame.gene_id.to_numpy() == gene) for gene in sorted(frame.gene_id.unique())]
    metrics = ['average_precision', 'auroc', 'log_loss', 'brier_score']
    baseline = metric_values(frame.y.to_numpy(), frame.sequence.to_numpy())
    result = []
    for name in ['structure', 'combined']:
        point = metric_values(frame.y.to_numpy(), frame[name].to_numpy())
        differences = {metric: [] for metric in metrics}
        # Same resampling scheme for each comparison, preserving pairing across models.
        local_rng = np.random.default_rng(config['model']['seed'])
        for _ in range(config['evaluation']['bootstrap_repeats']):
            indices = np.concatenate([groups[i] for i in local_rng.integers(len(groups), size=len(groups))])
            y = frame.y.to_numpy()[indices]
            base = metric_values(y, frame.sequence.to_numpy()[indices])
            candidate = metric_values(y, frame[name].to_numpy()[indices])
            for metric in metrics:
                differences[metric].append(candidate[metric] - base[metric])
        for metric in metrics:
            low, high = np.quantile(differences[metric], [.025, .975])
            result.append({'comparison': f'{name} - sequence', 'metric': metric,
                           'difference': point[metric] - baseline[metric], 'ci_low': low, 'ci_high': high})
    return pd.DataFrame(result)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--features', type=Path, required=True)
    parser.add_argument('--config', type=Path, default=Path('configs/experiments/sequence_structure_logistic_comparison.toml'))
    args = parser.parse_args()
    feature_dir = ROOT / args.features
    feature_manifest = verify(feature_dir)
    config = tomllib.loads((ROOT / args.config).read_text())
    metadata = {'config': config, 'features': str(feature_dir.relative_to(ROOT)),
        'feature_manifest_hash': sha(feature_dir / 'manifest.json'), 'fold_hash': sha(ROOT / config['data']['folds']),
        'uv_lock_hash': sha(ROOT / 'uv.lock'), 'source_hashes': {
            'runner': sha(Path(__file__)), 'encoding_metrics': sha(Path(__file__).with_name('run_onehot_logistic.py')),
            'validation': sha(ROOT / 'src/structure/validate.py'), 'provenance': sha(ROOT / 'src/structure/common.py')},
        'versions': {'sklearn': sklearn.__version__, 'numpy': np.__version__, 'python': platform.python_version()}}
    directory = ROOT / config['output']['root'] / ('structure_logreg__nested_gene5__' + identity_hash(metadata))
    if (directory / 'manifest.json').exists():
        verify(directory)
        print(f'Verified comparison: {directory}')
        return
    directory.mkdir(parents=True, exist_ok=True)
    sites = pd.read_csv(feature_dir / 'sample_index.tsv', sep='\t', keep_default_na=False)
    folds = pd.read_csv(ROOT / config['data']['folds'], sep='\t', keep_default_na=False)
    if set(folds.sample_key) != set(sites.sample_key) or folds.sample_key.duplicated().any() or sites.sample_key.duplicated().any():
        raise ValueError('Sample and saved-fold coverage differ')
    for column in ['gene_id', 'pair_id', 'label', 'chrom', 'strand', 'region_class', 'drach_5mer']:
        if not sites.set_index('sample_key')[column].sort_index().equals(folds.set_index('sample_key')[column].sort_index()):
            raise ValueError(f'Fold metadata mismatch: {column}')
    sites = sites.merge(folds[['sample_key', 'fold']], on='sample_key', validate='one_to_one', sort=False)
    if sorted(sites.fold.unique()) != list(range(5)) or sites.groupby('gene_id').fold.nunique().max() != 1:
        raise ValueError('Expected saved five-fold gene grouping')
    for _, pair in sites.groupby('pair_id'):
        if len(pair) != 2 or set(pair.label) != {'positive', 'candidate_negative'} or pair.fold.nunique() != 1:
            raise ValueError('Invalid matched-pair assignment')
    pairing = np.load(feature_dir / 'pairing_probabilities.npz')
    unpaired = np.load(feature_dir / 'unpaired_probabilities.npz')
    if not np.array_equal(pairing['sample_keys'], sites.sample_key) or not np.array_equal(unpaired['sample_keys'], sites.sample_key):
        raise ValueError('Feature row alignment failed')
    write_json(directory / 'validation.json', validate(pairing['values'], unpaired['values']))
    sequence = one_hot_encode(sites.sequence_101nt, 101)
    structure = upper_triangle(pairing['values']).astype(np.float64)
    features = {'sequence': sequence, 'structure': structure, 'combined': np.concatenate([sequence, structure], axis=1)}
    y = sites.label.eq('positive').astype(int).to_numpy()
    genes = sites.gene_id.to_numpy()
    output = sites[['sample_key', 'pair_id', 'gene_id', 'label', 'fold']].copy()
    output['y'] = y
    fold_metrics, tuning, selected, inner_assignments = [], [], [], []
    coefficients = {name: [] for name in features}
    (directory / 'models').mkdir(exist_ok=True)
    with threadpool_limits(limits=1), warnings.catch_warnings():
        warnings.simplefilter('error', ConvergenceWarning)
        for outer in range(5):
            train = np.flatnonzero(sites.fold.to_numpy() != outer)
            test = np.flatnonzero(sites.fold.to_numpy() == outer)
            splits = inner_splits(y[train], genes[train], config['model'])
            for inner, (_, validation) in enumerate(splits):
                for index in train[validation]:
                    inner_assignments.append({'outer_fold': outer, 'inner_fold': inner, 'sample_key': sites.iloc[index].sample_key})
            for name in config['model']['representations']:
                X = features[name]
                scores = []
                for C in config['model']['C']:
                    values = []
                    for inner, (a, b) in enumerate(splits):
                        model = estimator(C, config['model'])
                        model.fit(X[train[a]], y[train[a]])
                        metric = metric_values(y[train[b]], model.predict_proba(X[train[b]])[:, 1])['average_precision']
                        values.append(metric)
                        tuning.append({'model': name, 'outer_fold': outer, 'inner_fold': inner, 'C': C, 'average_precision': metric})
                    scores.append((float(np.mean(values)), C))
                # Deterministic tie break favors stronger regularization.
                best_score, best_C = sorted(scores, key=lambda row: (-row[0], row[1]))[0]
                model = estimator(best_C, config['model'])
                model.fit(X[train], y[train])
                probability = model.predict_proba(X[test])[:, 1]
                output.loc[test, name] = probability
                fold_metrics.append({'model': name, 'fold': outer, **metric_values(y[test], probability)})
                selected.append({'model': name, 'fold': outer, 'C': best_C, 'inner_mean_AP': best_score, 'features': X.shape[1]})
                coefficients[name].append(model[-1].coef_[0])
                joblib.dump(model, directory / 'models' / f'{name}_fold_{outer}.joblib')
                print(f'Fold {outer}: {name}, C={best_C}, AP={fold_metrics[-1]["average_precision"]:.4f}', flush=True)
    output.to_csv(directory / 'predictions.tsv', sep='\t', index=False)
    pd.DataFrame(fold_metrics).to_csv(directory / 'fold_metrics.tsv', sep='\t', index=False)
    pd.DataFrame(tuning).to_csv(directory / 'tuning.tsv', sep='\t', index=False)
    pd.DataFrame(selected).to_csv(directory / 'selected_parameters.tsv', sep='\t', index=False)
    pd.DataFrame(inner_assignments).to_csv(directory / 'inner_assignments.tsv', sep='\t', index=False)
    metrics = pd.DataFrame([{'model': name, **metric_values(y, output[name].to_numpy())} for name in features])
    metrics.to_csv(directory / 'metrics.tsv', sep='\t', index=False)
    np.savez_compressed(directory / 'coefficients.npz', **{name: np.stack(rows) for name, rows in coefficients.items()})
    compare_intervals(output, config).to_csv(directory / 'comparison.tsv', sep='\t', index=False)
    write_json(directory / 'config.json', config)
    complete(directory, metadata)
    print(metrics.to_string(index=False), flush=True)
    print(f'Completed comparison: {directory}', flush=True)

if __name__ == '__main__':
    main()
