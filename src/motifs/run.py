import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import tomllib
import numpy as np
import pandas as pd
from .prepare import prepare, VIEWS
from .discover import discover
from .evaluate import read_motifs, evaluate
from .report import report, report_full_dataset

ROOT = Path(__file__).resolve().parents[2]

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + '\n')

def discovery_stage(inputs, output, config, fold):
    checkpoint = output / 'checkpoint.json'
    if checkpoint.exists():
        hashes = json.loads(checkpoint.read_text())
        if any(not (output / p).exists() or digest(output / p) != h for p, h in hashes.items()):
            raise RuntimeError(f'Changed discovery checkpoint: {output}')
    else:
        print(f'Discovering {output.parent.name}: {output.name}', flush=True)
        discover(inputs, output, config, fold)
        write_json(checkpoint, {p.name: digest(p) for p in output.iterdir() if p.is_file()})
    return read_motifs(output / 'streme.txt')

def main():
    parser = argparse.ArgumentParser(description='Run reproducible strand-specific motif discovery')
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--prepare-only', action='store_true')
    args = parser.parse_args()
    config_path = ROOT / args.config
    config = tomllib.loads(config_path.read_text())
    discovery = config['discovery']
    if not set(discovery['views']).issubset(VIEWS) or not discovery['views']:
        raise ValueError('Select known, nonempty sequence views')
    if not 3 <= discovery['min_width'] <= discovery['max_width'] <= 30 or discovery['motifs'] < 1:
        raise ValueError('Invalid motif widths or count')
    if not 0 < config['evaluation']['control_quantile'] < 1 or config['evaluation']['resamples'] < 100:
        raise ValueError('Invalid evaluation quantile or bootstrap count')
    lock = ROOT / 'workflows/motif_discovery/pixi.lock'
    if not lock.exists():
        raise RuntimeError('Install/lock the dedicated Pixi environment first')
    inputs = {key: digest(ROOT / config['data'][key]) for key in ['path', 'folds']}
    source_hashes = {p.name: digest(p) for p in sorted(Path(__file__).parent.glob('*.py'))}
    identity = {'config': config, 'input_hashes': inputs, 'lock_hash': digest(lock), 'source_hashes': source_hashes}
    run_id = 'streme__sgkf_gene5_seed42__' + hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:12]
    destination = ROOT / config['output']['root'] / run_id
    destination.mkdir(parents=True, exist_ok=True)
    completed = destination / 'manifest.json'
    if completed.exists():
        saved = json.loads(completed.read_text())
        if all((destination / p).is_file() and digest(destination / p) == h for p, h in saved['artifacts'].items()):
            print(f'Verified completed run: {destination}')
            return
        raise RuntimeError('Completed artifacts changed; inspect before rerunning')
    preparation = ROOT / 'derived_data/motifs' / run_id
    preparation.mkdir(parents=True, exist_ok=True)
    sites, diagnostics = prepare(ROOT, config['data'], preparation)
    write_json(destination / 'validation.json', {'rows': len(sites), 'pairs': sites.pair_id.nunique(), 'folds': diagnostics})
    write_json(preparation / 'manifest.json', identity)
    (destination / 'config.toml').write_bytes(config_path.read_bytes())
    print(f'Validated {len(sites)} rows; inputs: {preparation}', flush=True)
    if args.prepare_only:
        return
    version = subprocess.run(['streme', '--version'], capture_output=True, text=True, check=True).stdout.strip()
    summaries, occurrences, matrices = [], [], []
    for fold in range(5):
        for view in config['discovery']['views']:
            output = destination / f'fold_{fold}' / view
            motifs = discovery_stage(preparation / f'fold_{fold}' / view, output, config['discovery'], fold)
            result = evaluate(sites, fold, VIEWS[view], motifs,
                              config['evaluation'], config['discovery']['seed'] + fold, view)
            for aggregate, values in zip([summaries, occurrences, matrices], result):
                aggregate.extend(values)
    report(destination, summaries, occurrences, matrices)
    if discovery.get('full_dataset', False):
        full_summaries, full_occurrences, full_matrices = [], [], []
        for view in discovery['views']:
            output = destination / 'full_dataset' / view
            motifs = discovery_stage(preparation / 'full_dataset' / view, output, discovery, 0)
            result = evaluate(sites, None, VIEWS[view], motifs, config['evaluation'], discovery['seed'], view)
            for aggregate, values in zip([full_summaries, full_occurrences, full_matrices], result):
                aggregate.extend(values)
        report_full_dataset(destination, full_summaries, full_occurrences, full_matrices)
    commit = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
    status = subprocess.run(['git', 'status', '--short'], cwd=ROOT, capture_output=True, text=True, check=True).stdout.splitlines()
    pixi_version = subprocess.run(['pixi', '--version'], capture_output=True, text=True, check=True).stdout.strip()
    manifest = {**identity, 'run_id': run_id, 'git': {'commit': commit, 'status': status},
                'prepared_artifacts': {str(p.relative_to(preparation)): digest(p) for p in sorted(preparation.rglob('*')) if p.is_file()},
                'versions': {'pixi': pixi_version, 'streme': version, 'python': platform.python_version(),
                'numpy': np.__version__, 'pandas': pd.__version__}, 'platform': platform.platform(),
                'artifacts': {str(p.relative_to(destination)): digest(p) for p in sorted(destination.rglob('*')) if p.is_file()}}
    write_json(completed, manifest)
    print(f'Completed: {destination}', flush=True)

if __name__ == '__main__':
    main()
