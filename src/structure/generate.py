import argparse
from pathlib import Path
import platform
import tomllib
import numpy as np
import pandas as pd
import RNA
from .common import ROOT, sha, identity_hash, complete, verify, write_json
from .validate import validate

def main():
    parser = argparse.ArgumentParser(description='Generate complete RNAfold ensemble pairing matrices')
    parser.add_argument('--config', type=Path, required=True)
    args = parser.parse_args()
    config = tomllib.loads((ROOT / args.config).read_text())
    lock = ROOT / 'workflows/rna_structure/pixi.lock'
    metadata = {'config': config, 'input_hash': sha(ROOT / config['data']['path']),
                'lock_hash': sha(lock), 'source_hashes': {p.name: sha(p) for p in Path(__file__).parent.glob('*.py')},
                'versions': {'ViennaRNA': RNA.__version__, 'numpy': np.__version__, 'pandas': pd.__version__, 'python': platform.python_version()}}
    directory = ROOT / config['output']['root'] / ('rnafold__' + identity_hash(metadata))
    if (directory / 'manifest.json').exists():
        verify(directory)
        print(f'Verified features: {directory}')
        return
    directory.mkdir(parents=True, exist_ok=True)
    sites = pd.read_csv(ROOT / config['data']['path'], sep='\t', keep_default_na=False)
    sites['sample_key'] = sites.pair_id + '|' + sites.label
    sites = sites.sort_values('sample_key').reset_index(drop=True)
    length = config['data']['length']
    if len(sites) != config['data']['expected_rows'] or sites.sample_key.duplicated().any():
        raise ValueError('Unexpected sample coverage')
    if not sites.sequence_101nt.str.fullmatch('[ACGT]{101}').all():
        raise ValueError('Invalid input sequence')
    matrices = np.zeros((len(sites), length, length), dtype=np.float32)
    structures = []
    settings = RNA.md()
    settings.temperature = config['folding']['temperature']
    settings.dangles = config['folding']['dangles']
    settings.noLP = int(config['folding']['no_lonely_pairs'])
    for index, row in enumerate(sites.itertuples()):
        compound = RNA.fold_compound(row.sequence_101nt.replace('T', 'U'), settings)
        structure, mfe = compound.mfe()
        compound.exp_params_rescale(mfe)
        _, ensemble_energy = compound.pf()
        # ViennaRNA bpp() is one-indexed and returns its upper triangle.
        upper = np.asarray(compound.bpp())[1:length+1, 1:length+1]
        matrix = np.triu(upper, 1)
        matrices[index] = matrix + matrix.T
        structures.append({'sample_key': row.sample_key, 'structure': structure,
                           'mfe_kcal_mol': mfe, 'ensemble_energy_kcal_mol': ensemble_energy})
        if (index+1) % 500 == 0:
            print(f'Folded {index+1}/{len(sites)}', flush=True)
    unpaired = 1 - matrices.sum(axis=2)
    diagnostics = validate(matrices, unpaired, length)
    np.savez_compressed(directory / 'pairing_probabilities.npz', values=matrices, sample_keys=sites.sample_key.to_numpy(dtype=str))
    np.savez_compressed(directory / 'unpaired_probabilities.npz', values=unpaired, sample_keys=sites.sample_key.to_numpy(dtype=str))
    sites.to_csv(directory / 'sample_index.tsv', sep='\t', index=False)
    pd.DataFrame(structures).to_csv(directory / 'structures.tsv', sep='\t', index=False)
    write_json(directory / 'validation.json', diagnostics)
    complete(directory, metadata)
    print(f'Completed features: {directory}', flush=True)

if __name__ == '__main__':
    main()
