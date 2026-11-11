# Motif matrix similarity and positional follow-up

Source discovery run: `streme__sgkf_gene5_seed42__9a69338317c0`.
Follow-up outputs: `artifacts/motif_followup/29aa58cd9400/` (local, ignored).
This analysis reads the existing saved matrices and held-out best-match records;
it does not rerun discovery or change its thresholds or folds.

## Findings

**Related upstream motifs recur, but enrichment and preferred spacing remain
unconfirmed after multiple-testing correction.**

The three upstream `GACGCCC…` matrices are strongly similar despite differing
exact consensus strings:

| Discovery folds | Motif names | Aligned matrix similarity |
|---|---|---:|
| 1 and 3 | `GACGCCCC` / `GACGCCC` | 0.964 |
| 0 and 3 | `GACGCCCV` / `GACGCCC` | 0.953 |
| 0 and 1 | `GACGCCCV` / `GACGCCCC` | 0.937 |

These scores support describing a candidate family. They are descriptive scores,
not probabilities or calibrated motif-match significance. Training sets overlap
across folds; these discoveries are not independent replications. Only one of
the three had an unadjusted held-out interval excluding zero in the original run.

Another upstream pair, `GGACYUGCW` and `GGACUUGCAW`, has similarity 0.865.
Full-window motifs `CRGUCCA` and `CAGUCCR` have similarity 0.969. Full-window
searches remain supplementary. None of these similarities identifies an RBP.

Across 75 fold-specific motifs, **zero of 225 follow-up tests pass joint Holm
correction at 0.05**. The smallest unadjusted p-values are:

| Test | Motif and fold | Minimum p-value |
|---|---|---:|
| Overall positive/control occurrence difference | Upstream `GACGCCC`, fold 3 | 0.0081 |
| Difference in any positional bin | Downstream `UAGCCAAA`, fold 1 | 0.0076 |
| Positional shape beyond overall occurrence difference | Upstream `ACAAUA`, fold 1 | 0.0182 |

Every joint Holm-adjusted p-value is 1.0. The previous individual bootstrap
intervals were unadjusted; this result qualifies their interpretation rather than
contradicting their numerical values. Failure to reject does not establish that
sequence signals or spacing effects are absent. Effects are modest, fold-specific
hit counts are small, and testing many motifs reduces power.

## Methods and interpretation

- Compare matrices only within the same view and across different folds. Center
  each base probability on 0.25; maximize forward-only cosine similarity over
  offsets. Entire-matrix norms penalize unmatched columns. Require at least 70%
  of the shorter motif to overlap (and at least four columns for these widths).
  This is a simple descriptive alignment, not a calibrated motif database search.
- Positions are saved best qualifying match **starts**, relative to DRACH's
  central A at 0. Count each sequence at most once per motif. Do not count
  subthreshold best matches. The original scanner chooses the earliest tied
  best score, which can influence apparent position.
- Use four fixed upstream bins with edges `[-50,-38,-26,-14,-2]`, four downstream
  bins `[3,15,27,39,51]`, and five supplementary full-window bins
  `[-50,-30,-10,10,30,51]`. Intervals include the left edge and exclude the right.
  Motif width limits valid starts; compare the same motif and search view between
  labels rather than assuming a uniform distribution over all bases.
- For every motif, test (1) overall occurrence, (2) maximum absolute bin-rate
  difference, and (3) maximum absolute residual bin difference after removing the
  overall occurrence difference according to pooled hit-position frequencies.
  The third is a coarse positional-shape diagnostic; it does not identify an
  optimal nucleotide distance or reconstruct all motif occurrences.
- Perform 9,999 gene-block sign randomizations, seed 42 with deterministic
  per-motif offsets. Swapping all positive/control pairs within a gene together
  preserves pair and gene dependence. Tests are two-sided; the maximum statistic
  accounts for the bins within each test. Apply Holm across all 225 tests,
  including supplementary full-window tests. No fold-specific motifs are pooled.
- The randomization assumes within-gene joint label exchangeability under the
  null. This is a working assumption for observational matched data, not a
  randomized experiment. Cross-gene sequence dependence remains unresolved.
  Candidate controls are not experimentally verified unmethylated.

These are exploratory follow-up tests after inspecting the discovery results.
Bins were fixed for this script before computing the new tests; this is not an
independently preregistered confirmation. There is currently no basis for claiming
a fixed-distance extension of DRACH, RBM15 recognition, or a regulatory mechanism.

## Reproduce and inspect

Run from the repository root. Pixi performs statistics; uv renders saved results:

```bash
pixi run --locked --manifest-path workflows/motif_discovery/pixi.toml \
  python scripts/analyze_motif_followup.py \
  --run-dir artifacts/motif_runs/streme__sgkf_gene5_seed42__9a69338317c0

uv run --locked python scripts/plot_motif_followup.py \
  --results artifacts/motif_followup/29aa58cd9400
```

The analysis prints its content-derived output directory and refuses to overwrite
one that exists; use `--output-root artifacts/motif_followup_repeat` for a repeat.
The manifest records input/source/lock hashes, versions, bins, seed, permutation
count, and statistical output hashes. The plotting script reads saved tables and
performs no statistical tests.

Outputs:

- `matrix_similarity.tsv`: all 750 within-view, cross-fold matrix comparisons.
- `position_tests.tsv`: raw and jointly adjusted p-values.
- `position_bins.tsv`: held-out counts, rates, and differences by bin.
- `figures/upstream_family_matrices.png`: the three related upstream matrices.
- `figures/position_differences.png`: positional differences for all 75 motifs.

Next useful work is comparison with known RNA-binding-protein motifs and
independent binding evidence. Any targeted positional confirmation chosen from
these results needs fresh evaluation data to avoid treating post-hoc selection
as confirmation.
