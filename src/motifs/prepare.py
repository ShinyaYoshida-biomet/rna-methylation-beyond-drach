import pandas as pd

VIEWS = {"upstream": (0, 48), "downstream": (53, 101), "full": (0, 101)}

def prepare(root, config, destination):
    sites = pd.read_csv(root / config['path'], sep='\t', keep_default_na=False)
    folds = pd.read_csv(root / config['folds'], sep='\t', keep_default_na=False)
    sites['sample_key'] = sites.pair_id + '|' + sites.label
    if sites.sample_key.duplicated().any() or folds.sample_key.duplicated().any():
        raise ValueError('Duplicate sample keys')
    if set(sites.sample_key) != set(folds.sample_key):
        raise ValueError('Dataset and fold coverage differ')
    for column in ['pair_id', 'label', 'gene_id', 'chrom', 'strand', 'region_class', 'drach_5mer']:
        aligned = sites.set_index('sample_key')[column].sort_index()
        if not aligned.equals(folds.set_index('sample_key')[column].sort_index()):
            raise ValueError(f'Fold metadata mismatch: {column}')
    sites = sites.merge(folds[['sample_key', 'fold']], on='sample_key', validate='one_to_one')
    seq = sites.sequence_101nt
    if not (seq.str.fullmatch('[ACGT]{101}').all() and seq.str[50].eq('A').all()
            and seq.str[48:53].eq(sites.drach_5mer).all()
            and sites.drach_5mer.str.fullmatch('[AGT][AG]AC[ACT]').all()):
        raise ValueError('Invalid sequence length, alphabet, or centered DRACH')
    if not sites.strand.isin(['+', '-']).all() or sites.gene_id.eq('').any():
        raise ValueError('Missing gene or invalid strand')
    if sorted(sites.fold.unique()) != list(range(5)):
        raise ValueError('Expected five saved folds numbered 0–4')
    if sites.groupby('gene_id').fold.nunique().max() != 1:
        raise ValueError('Gene occurs across folds')
    for _, pair in sites.groupby('pair_id'):
        if len(pair) != 2 or set(pair.label) != {'positive', 'candidate_negative'}:
            raise ValueError('Invalid matched pair')
        if any(pair[c].nunique() != 1 for c in ['gene_id', 'strand', 'chrom', 'region_class', 'drach_5mer', 'fold']):
            raise ValueError('Pair matching or fold mismatch')
    if sites.pair_id.nunique() != config['expected_pairs']:
        raise ValueError('Unexpected pair count')
    diagnostics = []
    for fold in range(5):
        train, test = sites[sites.fold != fold], sites[sites.fold == fold]
        diagnostics.append({'fold': fold, 'train_rows': len(train), 'test_rows': len(test),
                            'exact_shared_sequences': len(set(train.sequence_101nt) & set(test.sequence_101nt))})
        if diagnostics[-1]['exact_shared_sequences']:
            raise ValueError('Exact sequences shared across outer boundary')
        for view, (a, b) in VIEWS.items():
            for split, frame in [('train', train), ('test', test)]:
                for label in ['positive', 'candidate_negative']:
                    path = destination / f'fold_{fold}' / view / f'{split}_{label}.fa'
                    path.parent.mkdir(parents=True, exist_ok=True)
                    subset = frame[frame.label == label].sort_values('sample_key')
                    path.write_text(''.join(f'>{r.sample_key}\n{r.sequence_101nt[a:b].replace("T", "U")}\n' for r in subset.itertuples()))
    sites = sites.sort_values('sample_key').reset_index(drop=True)
    for view, bounds in VIEWS.items():
        write_full_dataset_fasta(sites, destination / 'full_dataset' / view, bounds)
    sites.to_csv(destination / 'sequence_index.tsv', sep='\t', index=False)
    pd.DataFrame(diagnostics).to_csv(destination / 'fold_diagnostics.tsv', sep='\t', index=False)
    return sites, diagnostics

def write_full_dataset_fasta(sites, destination, bounds):
    """All matched rows, with the same oriented windows as outer-fold discovery."""
    destination.mkdir(parents=True, exist_ok=True)
    a, b = bounds
    for label in ['positive', 'candidate_negative']:
        subset = sites[sites.label == label].sort_values('sample_key')
        (destination / f'train_{label}.fa').write_text(''.join(
            f'>{r.sample_key}\n{r.sequence_101nt[a:b].replace("T", "U")}\n'
            for r in subset.itertuples()))
