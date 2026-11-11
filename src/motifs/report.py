import pandas as pd

def report(destination, summaries, occurrences, matrices):
    directory = destination / 'summary'
    directory.mkdir(exist_ok=True)
    pd.DataFrame(summaries, columns=['fold', 'view', 'motif', 'consensus', 'width', 'positive_rate',
        'control_rate', 'paired_rate_difference', 'ci_low', 'ci_high', 'threshold', 'test_pairs', 'test_genes']).to_csv(directory / 'motifs.tsv', sep='\t', index=False)
    pd.DataFrame(occurrences, columns=['fold', 'view', 'motif', 'sample_key', 'gene_id', 'pair_id',
        'label', 'score', 'threshold', 'hit', 'start_relative_to_A']).to_csv(directory / 'occurrences.tsv', sep='\t', index=False)
    pd.DataFrame(matrices, columns=['fold', 'view', 'motif', 'position', 'A', 'C', 'G', 'U']).to_csv(directory / 'matrices.tsv', sep='\t', index=False)
    # Exact consensus recurrence is descriptive; differing motifs are not pooled.
    if summaries:
        recurrence = pd.DataFrame(summaries).groupby(['view', 'consensus']).agg(folds=('fold', 'nunique')).reset_index()
    else:
        recurrence = pd.DataFrame(columns=['view', 'consensus', 'folds'])
    recurrence.to_csv(directory / 'consensus_recurrence.tsv', sep='\t', index=False)
    (destination / 'report.md').write_text(f'''# Motif discovery run

Evaluated {len(summaries)} fold-specific motifs. See summary/motifs.tsv.
Primary analyses: upstream and downstream separately. Full windows are supplementary.
Effects are held-out positive minus matched-control occurrence rates, with gene-cluster
bootstrap 95% intervals. Intervals are exploratory and not multiplicity-adjusted.
Each fold discovers its own motifs; rows must not be pooled as if they were one motif.
Exact-consensus recurrence is descriptive, not a motif-family significance test.
Candidate controls are absent from the downloaded Atlas records, not verified unmethylated.
Sequences are strand-oriented genomic windows; splice junctions and high sequence similarity
across genes have not been comprehensively assessed. Motifs do not establish protein identity
or causality. STREME internal significance is distinct from the held-out evaluation here.
''')
