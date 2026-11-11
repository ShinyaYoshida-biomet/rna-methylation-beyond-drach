# Direct motif discovery: first STREME analysis

The environment boundary is uv for all notebooks and existing ML/data preparation,
and Pixi for motif preparation, discovery, scoring, and statistical evaluation.
See [workflow commands and methods](../../workflows/motif_discovery/README.md).
Notebook 06 uses the interpretation name already reserved in the roadmap.

The first run uses the existing 1,917 pairs and saved five-fold gene-grouped
assignments. Labels alone were stratified in those assignments; region classes
and gene counts were not forced into equal proportions. Validation passed sample
coverage, pair metadata, centered DRACH, gene exclusivity, and exact sequence
separation across folds. No genome realignment or similarity clustering was added.

STREME 5.5.9 discovers five motifs per fold in each of three views: upstream 48 nt,
downstream 48 nt, and supplementary full 101 nt. RNA alphabet searches forward
only. Evaluation uses training-control backgrounds and thresholds, with gene-cluster
bootstrap intervals on held-out paired occurrence differences.

Current run: `artifacts/motif_runs/streme__sgkf_gene5_seed42__9a69338317c0`.
Its manifest records actual versions, source/input hashes, lock hash, and Git state.
Two independent executions produced byte-identical four summary TSV files in this
environment. This does not guarantee identical outputs across platforms. Four
targeted tests cover scanning direction/position, paired cluster intervals, MEME
matrix parsing, and rejection of gene leakage and malformed sequences.

There are 75 evaluated motifs. Median positive-minus-control occurrence differences
are approximately +1.04 percentage points upstream, +0.52 downstream, and +0.26
for full windows. Seven individual intervals lie above zero (2 upstream, 3 downstream,
2 full), before multiple-comparison correction. These are exploratory associations;
they do not establish robust enrichment or an extended DRACH definition. No exact
maximum-probability consensus repeats across folds within a view; this does not
exclude related PWM families. Discovery training sets overlap across folds.

Notebook 06 displays all held-out effects, training-ranked probability logos,
match positions, and exact-consensus recurrence. Candidate negatives are not
verified unmethylated and motif matches do not establish RBM15 binding or causality.
Next comparisons may include PWM similarity grouping, known RBP motifs, and
ChIPMunk, after reviewing these results.
