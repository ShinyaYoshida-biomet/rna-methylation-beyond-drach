# Sequence and RNA-structure comparison

Pixi generates RNAfold probability matrices; uv trains models and runs **all**
notebooks. The motif environment remains dedicated to motif analysis. Run these
commands from the repository root:

```bash
pixi install --locked --manifest-path workflows/rna_structure/pixi.toml
pixi run --locked --manifest-path workflows/rna_structure/pixi.toml generate
uv run --locked python -m src.experiments.run_structure_comparison \
  --features derived_data/structure/rnafold__3293b7eaaef5
uv run --locked jupyter lab
```

The generator prints the content-derived feature directory. If its ID changes,
use that printed path for training and set the notebook's explicit `FEATURE_DIR`.
Training prints the comparison directory to use as `RUN_DIR` in notebook 04b.
Existing completed artifacts are reused only after hash verification.

Open `03b_rna_structure_qc.ipynb`, then
`04b_sequence_structure_comparison.ipynb`. Both read saved artifacts and embed
figures for GitHub. Generation and fitting belong in Python modules.

## Features

The existing 3,834 strand-oriented 101-nt windows are converted from T to U.
ViennaRNA 2.7.2 uses 37 C, dangle model 2, and permits lonely pairs. Parameters
otherwise follow the pinned version's defaults. For each sequence, compute the
minimum-free-energy fold, rescale ensemble parameters, compute the partition
function, and export every available pairing probability through the Python API.
There is no dot-plot threshold applied to these matrices. API indices are
one-based; stored arrays are zero-based. The API's upper triangle is symmetrized
and stored as float32. Extremely small probabilities can underflow at that precision.

Save a 101 x 101 pairing matrix, its 101-value unpaired summary, and the MFE
dot-bracket structure with energies. Models use 5,050 unique upper-triangle
pairing features; unpaired probabilities and energies are only QC outputs in
this experiment. Dataset hashes, code hashes, versions, settings, Git state,
and the dedicated Pixi lock hash identify feature provenance.

## Models and evaluation

Compare sequence one-hot (404), pairing structure (5,050), and concatenated
inputs (5,454) using L2 logistic regression. Reuse the saved five outer folds,
grouped by Ensembl gene, stratified by label only. Validate matching metadata
and keep each gene and pair in one outer fold. Three inner gene-grouped folds,
seed 42, select C from [0.001, 0.01, 0.1, 1] by mean AP. Ties favor smaller C.
The inner splits are identical across input representations. StandardScaler is
fitted separately within each training split; constants are handled by the scaler.
Liblinear uses max_iter=4,000 and seed 42. A convergence warning fails the run.
Numerical training threads are limited to one. The fresh sequence baseline
uses this same selection protocol rather than reusing historical fixed-C scores.

Primary metric is pooled out-of-fold average precision. AUROC, log loss and
Brier score supplement it; fold-level metrics are saved. Probability scores
refer to this balanced positive/control sample, not population methylation rates.
Bootstrap whole genes 1,000 times to compare predictions from the same observations.
Intervals are conditional on the fitted OOF models, omit full retraining variability,
are exploratory and unadjusted across metrics. They are not an independent test
after the team's earlier inspection of this cohort. Fitted pipelines, inner
assignments, tuning scores, chosen C values, coefficients, predictions and
input/code/environment hashes are saved under ignored `artifacts/runs/`.

Coefficient arrays are in standardized feature units, with five rows per model
in outer-fold order. Pair-feature order is `numpy.triu_indices(101, 1)`; combined
models place the 404 sequence features first. Their maps describe fitted
associations and cannot establish a mechanism, binding protein or causal contact.
Predicted structure is derived from the sequence, so it adds a representation
and physical assumptions rather than an independent experimental measurement.

## Checks

```bash
uv run --locked python -m unittest discover -s tests -p test_structure.py
```

Validation covers dimensions, symmetry, diagonal zeros, finite/bounded values,
row-sum accounting, exact upper-triangle reconstruction, sample alignment, and
saved outer/inner group isolation. The notebooks also reproduce saved metrics
from predictions and display pairing and coefficient maps.

ViennaRNA reference: https://www.tbi.univie.ac.at/RNA/
