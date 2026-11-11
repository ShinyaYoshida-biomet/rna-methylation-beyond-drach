# Full-dataset exploratory motif discovery

Added one candidate motif set per sequence view using all 1,917 matched positives
and 1,917 candidate controls. STREME searches the upstream 48 nt, downstream 48 nt,
and supplementary full 101 nt independently, returning five motifs per view.

The existing gene-grouped five-fold analysis remains the evaluation of how
discovery generalizes to unseen genes. It does not independently validate these
exact full-dataset candidates: their discovery uses every outer fold. STREME's
internal holdout stays enabled, but is distinct from gene-grouped external validation.

Run: `artifacts/motif_runs/streme__sgkf_gene5_seed42__fda273a366ee`.
Raw full-data outputs and descriptive tables are under `full_dataset/` in that run.
The dedicated Pixi workflow computes results; uv executes notebook 06, including
all 15 candidate logos and their in-sample positive/control occurrence rates.
These full-data rates have no held-out confidence intervals and may be optimistic
because motifs were discovered from the same data. No candidate is selected using
outer-fold performance. Independent data would be needed to confirm selected motifs.

The first-ranked STREME identifiers are `1-AAGAC` upstream, `1-AAAUGCCC` downstream,
and `1-CUGUUAUY` for full windows. These identifiers summarize probability matrices;
they do not imply exact required sequences, causal mechanisms, or protein identity.
The notebook shows complete matrices as probability logos and all candidate rates.

Validation: all rows passed the existing data/fold checks, all five targeted tests
passed (including full-data coverage and exclusion of held-out intervals), and the
updated notebook executed successfully with embedded figures.
