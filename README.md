# Beyond DRACH

## Final presentation · human DeepM6ASeq

[Read the PDF](slides/beyond_drach/Beyond%20DRACH.pdf) · [Find the evidence for each page](slides/beyond_drach/README.md) · [Dataset and matched pairs](docs/methods/deepm6aseq_dataset.md) · [How we discovered and tested RNA motifs](docs/methods/chipmunk_motif_enrichment.md)

Reproduce the final human analysis from the repository root with uv, Make and curl.

```sh
uv sync --locked
make reproduce-human
make verify-human
```

The [human workflow guide](workflows/human_deepm6aseq/README.md) explains the published split, matching, saved CNN checkpoint, both ChIPMunk fits and optional retraining. The [reference results](results/human_deepm6aseq/) are small enough to review without running the workflow.

The [manuscript protein screen](workflows/human_deepm6aseq/README.md#manuscript-protein-screen) extends the UGGCCA analysis to all 11 six-mers that passed the human PWM cutoff. The [protein ranking table](results/human_deepm6aseq/protein_summary.tsv) includes all 224 screened entries.

## Earlier CBIO7102 work

The sections below describe the original HeLa study and supporting workflows.
The HeLa cohort is separate from the final human DeepM6ASeq analysis.

## What is shared

- The Beyond DRACH slide deck
- Reproducible download and sample-construction scripts
- A locked Python/Jupyter environment
- An executed notebook with aggregate static figures for GitHub
- A local interactive IGV genome-browser workflow
- A project roadmap covering validation and experiment-management decisions

Downloaded references, m6A-Atlas records, derived samples, and BED tracks are
not stored in Git. Each teammate generates them locally from the source files.

## Setup

The project uses Python 3.12 and
[`uv`](https://docs.astral.sh/uv/).

### Standard setup with uv

From the repository root:

```bash
uv sync
```

`pyproject.toml` declares the direct dependencies and `uv.lock` pins the full
environment, so a separate `requirements.txt` is unnecessary.

Run project commands through the locked environment with `uv run`, as shown in
the sections below.

### Setup for Conda users

Conda users do not need to install or run uv. Create the environment directly
from `environment.yml`:

```bash
conda env create --file environment.yml
conda activate beyond-drach
```

The environment installs Python, JupyterLab, pandas, matplotlib, and ipykernel
from conda-forge. `igv-notebook` is installed through the environment file's
small `pip:` subsection because it is distributed through PyPI. After the
environment is created, run the workflow without the `uv run` prefix:

```bash
python src/download_m6a_atlas.py
python src/download_grch38_reference.py
python src/extract_candidate_negatives.py \
  --genome raw_data/reference/gencode_v50/GRCh38.primary_assembly.genome.fa.gz \
  --gtf raw_data/reference/gencode_v50/gencode.v50.primary_assembly.basic.annotation.gtf.gz
jupyter lab
```

Keep `beyond-drach` activated whenever running these commands:

```bash
conda activate beyond-drach
```

`environment.yml` pins the same direct package versions used by the current uv
environment. Conda and uv can still resolve some low-level transitive packages
differently, so teammates should use one setup consistently rather than mixing
the two environments.

## Reproduce the data

Run all commands from the repository root.

### 1. Download and inspect m6A-Atlas

```bash
uv run python src/download_m6a_atlas.py
```

This script does not filter or label samples. It preserves the raw compressed
table and creates a provenance manifest plus aggregate inspection summary
under `raw_data/`.

### 2. Download the matching GRCh38 reference

```bash
uv run python src/download_grch38_reference.py
```

This downloads the GENCODE v50 GRCh38 primary-assembly FASTA and matching
primary-assembly basic GTF. Checksums and provenance are recorded locally.

### 3. Construct matched candidate negatives

```bash
uv run python src/extract_candidate_negatives.py \
  --genome raw_data/reference/gencode_v50/GRCh38.primary_assembly.genome.fa.gz \
  --gtf raw_data/reference/gencode_v50/gencode.v50.primary_assembly.basic.annotation.gtf.gz
```

The extractor selects exclusive HeLa m6A-CLIP sites as positives and matches
each to at most one candidate DRACH site with the same gene, strand, transcript
region, and exact DRACH 5-mer. Candidate sites already recorded anywhere in
the downloaded m6A-Atlas table are excluded. Matching uses the nearest eligible
genomic site without candidate reuse.

The word **candidate** is important: absence from m6A-Atlas does not prove that
a site is unmethylated or sufficiently covered by the originating assay.
Intergenic or ambiguous sites are reported as unmatched instead of weakening
the matching rules.

## Visualize the sites

Start JupyterLab from the repository root:

```bash
uv run jupyter lab
```

Open:

```text
notebooks/01_positive_negative_genome_browser.ipynb
```

The notebook provides:

- GitHub-renderable static summaries of chromosome distribution, transcript
  region, and matching distance;
- local BED tracks for positive and candidate-negative sites;
- an interactive hg38 IGV browser;
- `show_pair(pair_id)` for navigating to a selected matched pair.

GitHub renders the embedded static figure but blocks the JavaScript required
for the live IGV view. Run the notebook locally for interactive browsing.

## Run the first modelling baseline

The first experiment uses one-hot encoding of each 101-nt sequence followed by
five-fold stratified logistic regression:

```bash
uv run python -m src.experiments.run \
  --config configs/experiments/onehot_logistic_stratified.toml
```

For Conda, activate `beyond-drach` and run the same command without `uv run`.
The command validates the matched table, creates deterministic folds, checks
fold coverage and leakage diagnostics, fits all folds, produces out-of-fold
predictions, calculates metrics, plots positional coefficients, and writes a
readable report.

Runs are stored under a deterministic identifier such as:

```text
artifacts/runs/onehot_logreg__skf5_seed42__420cbc3e/
```

The final hash depends on the dataset, configuration, and pipeline source, so
it changes when an input that affects the analysis changes. Repeating the same
run recomputes the core outputs and checks their SHA256 hashes against the
previous execution. A mismatch stops the command instead of silently replacing
the reference result.

The first validation checkpoint compares the full and central-DRACH-masked
one-hot representations under ordinary label-stratified and gene-grouped
five-fold validation. Run its other three configurations with:

```bash
uv run python -m src.experiments.run \
  --config configs/experiments/onehot_logistic_group_gene.toml
uv run python -m src.experiments.run \
  --config configs/experiments/onehot_logistic_stratified_masked.toml
uv run python -m src.experiments.run \
  --config configs/experiments/onehot_logistic_group_gene_masked.toml
```

Across these four runs, pooled out-of-fold AUROC remains weak (0.546--0.565).
Gene grouping removes observed pair and gene overlap without causing a
performance collapse, while masking the five central DRACH positions changes
AUROC by less than 0.002. See
`notebooks/04_baseline_model_comparison.ipynb` for the comparison figures and
interpretation. This checkpoint does not yet test leakage through highly
similar sequences from different genes.

The next fixed baseline compares logistic regression with a Random Forest on
the full one-hot representation. It reuses exactly the same fold assignments
for each validation strategy:

```bash
uv run python -m src.experiments.run \
  --config configs/experiments/onehot_random_forest_stratified.toml
uv run python -m src.experiments.run \
  --config configs/experiments/onehot_random_forest_group_gene.toml
```

The predefined Random Forest uses 500 trees, minimum leaf size 5, square-root
feature sampling, balanced class weights, and seed 42. Single-process fitting
is intentional: repeated executions produced byte-identical predictions,
whereas parallel fitting did not. Random Forest pooled AUROC is 0.5535 under ordinary
folds and 0.5678 under gene-grouped folds—a small improvement of 0.0074 and 0.0033
over logistic regression, not reliable classification.

The first neural baseline is a compact 1D CNN over the same 101 × 4 one-hot
input. Its checkpoint is selected using a gene-grouped inner split contained
entirely within each outer-training fold:

```bash
uv run python -m src.experiments.run \
  --config configs/experiments/onehot_cnn_stratified.toml
uv run python -m src.experiments.run \
  --config configs/experiments/onehot_cnn_group_gene.toml
```

The fixed CNN reaches pooled AUROC 0.5444 under ordinary folds and 0.5557 under
gene-grouped folds. Its gene-grouped mean fold AUROC is 0.5694, versus 0.5673
for the Random Forest; this small aggregation-dependent difference does not
establish a clear winner.

## Run the frozen Nucleotide Transformer baseline

The first roadmap step using a pretrained sequence model uses the public
[`InstaDeepAI/nucleotide-transformer-v2-50m-multi-species`](https://huggingface.co/InstaDeepAI/nucleotide-transformer-v2-50m-multi-species)
checkpoint. The exact model revision is pinned in the configuration. The model
uses repository-defined code, loaded only from that immutable revision, and is
licensed CC BY-NC-SA 4.0.

Generate the label-independent, mean-pooled embeddings locally:

```bash
uv run python -m src.embeddings.create_nucleotide_transformer_embeddings \
  --config configs/embeddings/nucleotide_transformer_v2_50m.toml
```

Then evaluate the first linear head:

```bash
uv run python -m src.experiments.run \
  --config configs/experiments/nt_v2_50m_logistic_stratified.toml
uv run python -m src.experiments.run \
  --config configs/experiments/nt_v2_50m_logistic_group_gene.toml
```

The frozen embedding matrix has shape 3,834 × 512. The logistic head reaches
pooled AUROC 0.5371 under ordinary folds and 0.5504 under gene-grouped folds, so this
mean-pooled representation does not improve the one-hot baselines. The model
weights, cached embeddings, predictions, and fitted heads remain local.

The position-aware neural comparison retains the full 22 × 512 token matrix:

```bash
uv run python -m src.embeddings.create_nucleotide_transformer_embeddings \
  --config configs/embeddings/nucleotide_transformer_v2_50m_tokens.toml
uv run python -m src.experiments.run \
  --config configs/experiments/nt_v2_50m_attention_mlp_stratified.toml
uv run python -m src.experiments.run \
  --config configs/experiments/nt_v2_50m_attention_mlp_group_gene.toml
```

The frozen token encoder plus attention-and-MLP head reaches pooled AUROC
0.5501 under ordinary folds and 0.5734 under gene-grouped folds. The latter is
0.0056 above the Random Forest, but average precision is lower and the ordinary
split does not improve; the gain is therefore preliminary.

Each ignored run directory contains:

```text
config.toml                    exact experiment settings
manifest.json                 data, code, Git, and environment provenance
fold_assignments.tsv          validation fold for every sample
fold_diagnostics.tsv          pair, gene, and exact-sequence overlap checks
fold_category_counts.tsv      chromosome, strand, region, and DRACH counts
predictions.tsv               out-of-fold probabilities for every sample
fold_metrics.tsv              metrics for each fold
aggregate_metrics.json        combined and fold-summary metrics
coefficients.tsv              linear-head coefficients (logistic models only)
feature_importances.tsv       position/base importances (Random Forest only)
training_history.tsv          inner-fold learning curves (CNN only)
reproducibility.json          hashes checked by repeated executions
report.md                     human-readable result summary
figures/                      generated interpretation figures
models/                       fitted fold checkpoints
```

Individual stages are also callable for inspection:

```bash
uv run python -m src.experiments.validate_dataset \
  --config configs/experiments/onehot_logistic_stratified.toml

uv run python -m src.experiments.create_folds \
  --config configs/experiments/onehot_logistic_stratified.toml \
  --output-dir /tmp/beyond-drach-fold-check
```

### Inspect the baseline in notebooks

After producing the explicit run above, open these executed analysis notebooks:

```text
notebooks/02_dataset_and_split_qc.ipynb
notebooks/03_embedding_qc.ipynb
notebooks/04_baseline_model_comparison.ipynb
```

Notebook 02 verifies saved-artifact hashes, sample coverage, category balance,
pair separation, and shared genes. Its sequence-overlap diagnostic covers exact
duplicates only; highly similar and overlapping windows require a later
analysis. Notebook 03 verifies the 101×4 one-hot representation and positional
alignment. Notebook 04 independently recomputes out-of-fold metrics and
compares logistic regression with a constant-probability reference. These
notebooks read saved outputs and do not retrain the model.

## Earlier HTML slide deck

Open `slides/beyond_drach/index.html` in a browser. Keep the four files under
`slides/beyond_drach/assets/` next to the HTML file.

## Project decisions

See [`docs/project_roadmap.md`](docs/project_roadmap.md) for the research plan,
label definitions, validation strategy, experiment layout, and external-data
evaluation policy.

## Repository layout

```text
.
├── README.md
├── configs/experiments/
│   └── onehot_logistic_stratified.toml
├── docs/
│   └── project_roadmap.md
├── environment.yml
├── pyproject.toml
├── uv.lock
├── src/
│   ├── download_m6a_atlas.py
│   ├── download_grch38_reference.py
│   ├── extract_candidate_negatives.py
│   └── experiments/
├── notebooks/
│   ├── 01_positive_negative_genome_browser.ipynb
│   ├── 02_dataset_and_split_qc.ipynb
│   ├── 03_embedding_qc.ipynb
│   └── 04_baseline_model_comparison.ipynb
└── slides/beyond_drach/
```

The ignored `raw_data/` and `derived_data/` directories are created as needed.

## Motif discovery

uv manages existing data preparation, ML, and **all notebooks**. The dedicated
Pixi environment manages motif FASTA preparation, STREME discovery, and held-out
evaluation. Saved results connect the two workflows.

See [motif setup and commands](workflows/motif_discovery/README.md). Run the
analysis with Pixi, then open `notebooks/06_sequence_interpretation.ipynb` using
`uv run --locked jupyter lab` to inspect results and generate figures.

## RNA structure comparison

The [structure workflow](workflows/rna_structure/README.md) uses a separate Pixi
environment to export RNAfold pairing-probability matrices. uv runs the nested
gene-grouped logistic comparisons and notebooks `03b_rna_structure_qc.ipynb` and
`04b_sequence_structure_comparison.ipynb`. The three model inputs are sequence,
structure, and sequence plus structure.
