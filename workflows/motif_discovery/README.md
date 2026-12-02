# Motif discovery

Environment boundary: **uv runs all notebooks and existing ML/data preparation;
Pixi runs motif preparation, STREME, scoring, and statistical evaluation.**
Results pass between them as saved files. Neither invokes the other manager.

Run from the repository root:

```bash
pixi install --locked --manifest-path workflows/motif_discovery/pixi.toml
pixi run --locked --manifest-path workflows/motif_discovery/pixi.toml test
pixi run --locked --manifest-path workflows/motif_discovery/pixi.toml prepare
pixi run --locked --manifest-path workflows/motif_discovery/pixi.toml motifs
uv run --locked jupyter lab
```

Open `notebooks/06_sequence_interpretation.ipynb` and set its explicit `RUN_DIR`
to the directory printed by the motif command. The notebook verifies saved artifact
hashes and creates figures; it does not run STREME or recompute evaluation.
Supported lock targets are osx-arm64 and linux-64. Other platforms require a
deliberate environment update. Pixi itself is not pinned by its dependency lock;
record `pixi --version` when reproducing the setup.

## Inputs and outputs

`configs/motifs/streme_hela_clip.toml` selects the existing canonical table and
saved five-fold gene-grouped assignments. Download/preparation remains in the
existing uv workflow. There are 1,917 complete matched pairs. Validation checks
sample coverage, metadata agreement, centered DRACH, pair integrity, exclusive
gene assignment, and exact sequence overlap across folds. The strand field and
centered motif are checked; orientation provenance comes from the existing data
preparation, not independent genome realignment here.

FASTA inputs are written under `derived_data/motifs/<run_id>/`; outputs under
`artifacts/motif_runs/<run_id>/`. Both are ignored by Git. A run ID incorporates
configuration, input hashes, Pixi lock hash, and motif module hashes. Logs,
commands, versions, validation, matrices, occurrences, summaries, and artifact
hashes are saved. Completed runs are reused only after hash verification;
interrupted discovery stages resume from verified checkpoints. To change analysis
settings, edit the configuration; do not overwrite completed artifacts manually.

## Analysis

Primary views are upstream `[0:48]` and downstream `[53:101]`; full `[0:101]`
is supplementary. Positions are zero-based relative to the central A at index 50.
Windows are genomic and strand-oriented, not splice-reconstructed transcripts.
Convert T to U and use STREME's RNA alphabet so reverse complements are not searched.
The flanks are never concatenated. Each outer fold discovers up to five motifs of
width 4–12 from training positives versus matched training controls. STREME's
internal holdout remains inside those training genes; its significance estimates
do not replace outer evaluation and do not account for gene clustering.

For evaluation, smooth each PWM with 1e-6 per cell, normalize its rows, and score
the best forward-strand match with an order-0 log2 likelihood ratio. Background
frequencies come only from training controls with one pseudocount per base.
The occurrence threshold is the training-control 95th score percentile, using
the higher observation and `>=` for hits (ties can exceed a 5% hit rate).
This evaluation score is separate from STREME's internal discovery score.

Report held-out positive and control hit rates and their paired difference.
Resample whole genes with replacement 2,000 times for percentile 95% intervals,
retaining all pairs within sampled genes. These are exploratory, unadjusted
intervals over multiple motifs and views. Fold-specific motifs are not pooled.
Exact-consensus recurrence is a descriptive stability diagnostic; it does not
identify all related motif families. Use logos and matrices to inspect similarities.

Candidate controls are absent from the downloaded Atlas records, not verified
unmethylated. Similar or overlapping windows across different genes remain a
limitation. Sequence associations do not establish RBM15 binding or causality.
Matching candidates to known RNA-binding protein motifs is a separate follow-up.

## Full-dataset candidate discovery

`discovery.full_dataset = true` adds STREME searches using all 1,917 positives
and all 1,917 matched controls, separately for upstream, downstream, and full
windows. Raw outputs and separate summary tables live under
`<run_id>/full_dataset/`. Notebook 06 shows their logos and descriptive occurrence
rates alongside the outer-fold analysis. STREME's internal holdout stays enabled.
The full-dataset scoring background and 95th-percentile threshold use all controls;
its occurrence rates are explicitly in-sample, with no held-out confidence intervals.

The fold analysis evaluates how discovery generalizes to new genes. The full-data
search produces one candidate motif set per view for biological exploration.
Fold-specific results do not independently validate the exact full-data motifs;
their discovery already used every outer fold. Independent data would be needed
to confirm those selected candidates. No motifs are selected by outer-fold scores.

STREME reference: https://meme-suite.org/meme/doc/streme.html

## STREME on 201-nt windows

Use `eligible_pairs.tsv` from `src/qc_hela_windows.py`. The inner run uses the
48 bases on each side of DRACH within the original 101-nt window. The outer
run uses the 50 added bases on each side. Both reuse the saved gene folds.
Run from the repository root with `eligible_pairs` set to the absolute input path
and `motif_output` set to a fresh output directory for each run.

```bash
motif_repo="$PWD"
motif_manifest="$motif_repo/workflows/motif_discovery/pixi.toml"
motif_output="$motif_repo/artifacts/motif_runs/hela201-bands"
mkdir -p "$motif_output"/{inner,outer,comparison}

for band in inner outer; do
  (cd "$motif_output/$band" && PYTHONPATH="$motif_repo" \
    pixi run --locked --manifest-path "$motif_manifest" \
    python -m src.motifs.hela201_bands "$band" "$eligible_pairs" \
    "$motif_repo/configs/motifs/streme_hela_clip.toml")
done

(cd "$motif_output/comparison" && PYTHONPATH="$motif_repo" \
  uv run --locked --project "$motif_repo" python -m src.motifs.compare_hela201_bands \
  ../inner/motifs.tsv ../outer/motifs.tsv \
  --occurrences ../inner/heldout_occurrences.tsv ../outer/heldout_occurrences.tsv \
  --matrices ../inner/matrices.tsv ../outer/matrices.tsv)
```

The comparison uses uv's Matplotlib to write the figure alongside the tables
of gene-level permutation tests, joint Holm-adjusted p-values, and matrix similarities.

## ChIPMunk on 101-nt windows

Install Java and make `java` available on `PATH`. Save the [official ChIPMunk v8
JAR](https://autosome.org/ChIPMunk/chipmunk_v8.jar) at
`artifacts/tools/chipmunk_v8.jar`. The command checks the JAR against the
SHA-256 recorded in the source. Use the matched sites and saved fold assignments
listed in `configs/motifs/streme_hela_clip.toml`.

From the repository root, set `motif_sites` and `motif_folds` to those absolute
input paths and choose a fresh `chipmunk_output` directory for each run.

```bash
motif_repo="$PWD"
motif_manifest="$motif_repo/workflows/motif_discovery/pixi.toml"
chipmunk_jar="$motif_repo/artifacts/tools/chipmunk_v8.jar"
chipmunk_output="$motif_repo/artifacts/motif_runs/chipmunk-v8"
mkdir -p "$chipmunk_output"/{full,heldout}

(cd "$chipmunk_output/full" && PYTHONPATH="$motif_repo" \
  pixi run --locked --manifest-path "$motif_manifest" \
  python -m src.motifs.chipmunk --sites "$motif_sites" --jar "$chipmunk_jar")

(cd "$chipmunk_output/heldout" && PYTHONPATH="$motif_repo" \
  pixi run --locked --manifest-path "$motif_manifest" \
  python -m src.motifs.chipmunk --sites "$motif_sites" --jar "$chipmunk_jar" \
  --folds "$motif_folds")
```

Discovery uses only positives. Held-out scoring compares positives with their
matched controls on genes left out of discovery. Full-cohort scoring is descriptive.
ChIPMunk's search is stochastic, so keep the matrices and raw discovery logs to
inspect the exact candidates from a given run. The held-out output includes
`position_tests.tsv` with raw and Holm-adjusted p-values. To redraw `motifs.svg`
from saved tables, use `--plot-from /path/to/motifs.tsv`, adding
`--position-tests /path/to/position_tests.tsv` for held-out output.
