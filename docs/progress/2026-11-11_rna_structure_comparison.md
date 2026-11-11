# Full pairing-matrix logistic comparison

Goal: test whether explicit RNA pairing features help explain m6A site selection
around DRACH. The first experiment uses the existing 3,834 sequences and saved
five-fold gene-grouped assignments. All 1,917 pairs are retained.

Features: `derived_data/structure/rnafold__3293b7eaaef5`.
Comparison: `artifacts/runs/structure_logreg__nested_gene5__9e14480ad7c1`.
See [methods and commands](../../workflows/rna_structure/README.md).

ViennaRNA 2.7.2 produces a 101 x 101 ensemble pairing matrix per sequence. Three
L2 logistic models use one-hot sequence (404), unique upper-triangle pairing
probabilities (5,050), and both (5,454). Three inner gene-grouped folds select C
by AP from [0.001, 0.01, 0.1, 1], with scaling fitted inside training splits.
The sequence baseline is retrained with the same protocol. This is not a direct
comparison to older fixed-C logistic runs.

| Input | Pooled OOF AP | AUROC | Log loss | Brier |
|---|---:|---:|---:|---:|
| Sequence | 0.5631 | 0.5717 | 0.6865 | 0.2467 |
| Structure | 0.5249 | 0.5228 | 1.6630 | 0.3664 |
| Combined | 0.5361 | 0.5369 | 1.5523 | 0.3451 |

**Adding this full pairing representation did not improve the logistic baseline.**
Combined minus sequence AP is -0.0270, with a gene-bootstrap 95% interval of
[-0.0471, -0.0057]. Bootstrap intervals resample the fixed OOF predictions;
they omit full model-retraining variability and are exploratory, unadjusted
across metrics, after earlier analyses of the same cohort.

**Structure models produce overly extreme probabilities and poor log loss.**
AP-based regularization selection does not optimize calibration. The result is
specific to this high-dimensional, standardized, additive representation and
predefined C grid. Rare pairing probabilities and their scaling are possible
contributors to instability, not an established explanation. It does not prove
that RNA structure is biologically irrelevant. Potential follow-ups include
stronger regularization, alternative variance handling, and the lower-dimensional
unpaired-probability representation, with decisions made before fresh evaluation.

QC passed dimensions, probability bounds, symmetry, diagonal zeros, row-sum
accounting, exact upper-triangle reconstruction, canonical pair identities,
minimum loop separation, feature/sample alignment, and saved fold metadata.
Two targeted tests cover reconstruction/accounting, corruption rejection and
inner-fold group isolation. Both notebooks execute from fresh kernels and
reproduce saved metrics. They show example pairing matrices, cohort summaries,
model comparisons, probability distributions and standardized coefficient maps.

The environment boundary is Pixi for folding/features and uv for models and all
notebooks. Files, model checkpoints and predictions stay ignored; code, locks,
configuration, documentation and executed notebooks are shared. Features record
input, code, lock and version hashes; model runs also record the saved folds,
inner assignments, selection scores and Git state. Predicted structure adds a
sequence-derived representation rather than independent experimental evidence.
