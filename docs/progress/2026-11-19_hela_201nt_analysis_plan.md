# HeLa 201-nt analysis plan

Status: proposed for review. This document records the 13 planned nodes on the
SaigenBio canvas at revision 50.

The experiment asks whether a wider window around DRACH helps explain which
sites carry an Atlas-supported m6A call. It separates the effect of additional
sequence from the effect of folding with more context. All comparisons use
the same eligible matched pairs and saved outer gene folds.

Review the extension and cohort QC before running models or motif discovery.
The model comparison reports out-of-fold performance, and the motif comparison
tests enrichment on held-out genes with a joint correction.

## Dataset and folding

### Extended HeLa sequence windows

A 201-nt window or an extraction flag for every original matched site.

Use the same GENCODE v50 GRCh38 primary-assembly FASTA and 1-based site coordinates. Extract ±100 nt around the central A and reverse-complement minus-strand windows. Keep the sample key, pair, gene, label and original 101-nt sequence.

**Inputs.** Corrected HeLa matched cohort, GENCODE v50 reference.
**Expected files.** `extended_windows.tsv`, `extraction_issues.tsv`.
**Review.** Review the 201-nt plan and confirm the draft cohort and reference as execution inputs.

### Shared cohort and fold QC

An eligible paired cohort, original gene-grouped assignments, and counts for every exclusion.

Require a complete A/C/G/T window and an exact central slice match at [50:151]. Treat a center or strand mismatch as an extraction error to investigate. If a window is out of bounds or ambiguous, exclude both members of its pair from all comparisons. Keep original fold IDs, verify sample alignment and pair and gene isolation, and check exact duplicates and cross-fold genomic overlaps for both window lengths.

**Inputs.** Extended HeLa sequence windows, Five gene-grouped folds.
**Expected files.** `eligible_pairs.tsv`, `retained_folds.tsv`, `window_qc.json`.
**Review.** Review retained pairs and fold checks before fitting or motif discovery.

### RNAfold 201-nt pairing maps

One full 201 × 201 ensemble probability matrix per eligible site.

Use the existing pinned ViennaRNA settings for both labels. Validate shape, symmetry, zero diagonal, probability bounds, row sums and sample alignment. Preserve the full maps with version and input hashes.

**Inputs.** Shared cohort and fold QC.
**Expected files.** `pairing_201nt.npz`, `structure_qc.json`.
**Review.** Review this plan before execution.

### Central pairing maps from 201 nt

Central 101 × 101 blocks aligned to the original 101-nt coordinates.

Crop both axes at [50:151] after folding. The central block isolates changes in pairing within the original window. Any cross-boundary pairing is retained in the full maps.

**Inputs.** RNAfold 201-nt pairing maps.
**Expected files.** `pairing_201nt_center101.npz`, `crop_qc.json`.
**Review.** Review this plan before execution.

## Model comparisons

### 101-nt sequence baselines

Out-of-fold predictions and learning curves for matched sequence-only baselines.

Fit L2 logistic regression and a compact 1D CNN on central one-hot sequence. Reuse compatible saved predictions only if cohort, folds and protocol are identical. Use inner gene-grouped tuning and early stopping as applicable.

**Inputs.** Shared cohort and fold QC.
**Expected files.** `oof_predictions.tsv`, `fold_metrics.tsv`, `training_diagnostics.tsv`.
**Review.** Review this plan before execution.

### 201-nt sequence models

Out-of-fold predictions for the same model families with the extended sequence.

Use the same eligible pairs, outer and inner folds, tuning budget and metrics as the 101-nt sequence baselines. Preserve the same CNN width and fixed-size, center-aligned pooling where practical. Record feature and parameter counts.

**Inputs.** Shared cohort and fold QC.
**Expected files.** `oof_predictions.tsv`, `fold_metrics.tsv`, `training_diagnostics.tsv`.
**Review.** Review this plan before execution.

### Sequence plus 101-nt folding

Held-out predictions for a compact CNN using 101-nt sequence and its 101-nt pairing map.

Reuse the saved RNAfold matrices after checking sample keys and input provenance. Feed the 101-nt sequence to the 1D branch and raw pairing probabilities to a small 2D branch with shared filters and center-aligned spatial pooling. Apply weight decay, dropout and inner gene-grouped early stopping.

**Inputs.** Shared cohort and fold QC, RNAfold pairing probabilities.
**Expected files.** `oof_predictions.tsv`, `fold_metrics.tsv`, `learning_curves.tsv`.
**Review.** Review this plan before execution.

### Sequence plus wider folding context

Held-out predictions using central sequence and the central block from 201-nt folding.

Use the same 101-nt sequence, CNN branches, pooling, inner and outer folds, seed policy and tuning budget as the 101-nt folding model. Change only the folding context used to generate the central matrix.

**Inputs.** Shared cohort and fold QC, Central pairing maps from 201 nt.
**Expected files.** `oof_predictions.tsv`, `fold_metrics.tsv`, `learning_curves.tsv`.
**Review.** Review this plan before execution.

### Sequence plus full pairing maps

Held-out predictions from a compact CNN that can see pairings into the new flanks.

Keep the sequence branch at 101 nt. Give the 2D branch the full 201 × 201 matrix with center-aligned pooling and a small head. Record parameter counts and any pooling changes when comparing against the cropped model.

**Inputs.** Shared cohort and fold QC, RNAfold 201-nt pairing maps.
**Expected files.** `oof_predictions.tsv`, `fold_metrics.tsv`, `learning_curves.tsv`.
**Review.** Review this plan before execution.

### Held-out window-length comparison

Paired performance differences for added sequence, wider folding context, and full pairing maps.

Primary metric is pooled out-of-fold average precision. Also report AUROC, log loss, Brier score, fold scores and training versus held-out gaps. Compare 201 vs 101 sequence, 201-folded central vs 101-folded central, and full vs cropped pairing maps. Resample whole genes on identical predictions for exploratory intervals.

**Inputs.** 101-nt sequence baselines, 201-nt sequence models, Sequence plus 101-nt folding, Sequence plus wider folding context, Sequence plus full pairing maps.
**Expected files.** `performance_comparison.tsv`, `paired_intervals.tsv`, `model_comparison.png`.
**Review.** Review controlled comparisons before expanding to more models or longer windows.

## Motif comparisons

### STREME motifs in original flanks

Fold-specific motifs and held-out occurrence results from -50 to -3 and +3 to +50.

Run strand-specific STREME on the original upstream and downstream bands, preserving separate FASTAs and matching for each outer training fold. Score fixed motifs and training thresholds in untouched genes. Reuse existing results if the input, folds and test protocol match.

**Inputs.** Shared cohort and fold QC.
**Expected files.** `motifs.tsv`, `heldout_occurrences.tsv`.
**Review.** Review this plan before execution.

### STREME motifs in added flanks

Fold-specific motifs and held-out occurrence results from -100 to -51 and +51 to +100.

Search the two newly added bands separately using the same STREME settings and gene folds as the original-flank comparison. Score held-out genes with training-fixed thresholds. Keep discovery evidence separate from held-out tests.

**Inputs.** Shared cohort and fold QC.
**Expected files.** `motifs.tsv`, `heldout_occurrences.tsv`.
**Review.** Review this plan before execution.

### Inner versus outer motif evidence

A comparison of held-out enrichment and motif recurrence across the four bands.

Apply gene-block tests for the planned occurrence comparisons and correct jointly across all tested motifs and bands. If positional tests are included, specify them before execution and include them in the correction family. Describe motif recurrence and effect sizes with their limits.

**Inputs.** STREME motifs in original flanks, STREME motifs in added flanks.
**Expected files.** `motif_comparison.tsv`, `motif_summary.png`.
**Review.** Review the corrected tests before selecting motifs for biological follow-up.
