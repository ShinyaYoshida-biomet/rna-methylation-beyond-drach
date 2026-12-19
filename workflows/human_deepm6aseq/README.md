# Reproduce the human DeepM6ASeq presentation

[PDF and page-by-page evidence](../../slides/beyond_drach/README.md) · [Archived results](../../results/human_deepm6aseq/) · [Analysis code](../../src/human/)

Run from the repository root on macOS or Linux with `uv`, Make and curl. The lockfile selects Python 3.12 and the Python packages. The default run uses CPU and requires internet access on the first download. It runs independently of Keynote, the HTML deck, notebooks and SaigenBio.

```sh
uv sync --locked
make reproduce-human
make verify-human
```

A successful run ends with `PASS: human presentation replay matches the archived results.` The commands regenerate the numbers and scientific plots. The Keynote layout, photographs and explanatory diagrams are maintained by hand.

## What the commands use

- [download.py](../../src/human/download.py) lists the URLs and expected SHA-256 hashes. `make download-human` fetches and checks about 105 MB in `raw_data/human/`. If a source changes, the command stops. Preserve any mismatched file separately and check its provenance before replacing it.
- The [published DeepM6ASeq archive](https://github.com/rreybeyb/DeepM6ASeq/tree/master/data) covers multiple organisms. The converter opens only `data/hs/{train,test}_{pos,neg}.fa`. The other inputs are the human hg38 cell-line table from m6A-Atlas, GENCODE v50 basic transcript annotations and the CisBP-RNA human matrices and metadata distributed by [RBPBench](https://github.com/michauhl/RBPBench/tree/ac629bf82fb412466593c44bd695f6c7e780f09c/test).
- The [replay](../../src/human/replay.py) uses the two ChIPMunk V8 fits from the slides, a later refit for sensitivity analysis and the trained human [CNN checkpoint](../../results/human_deepm6aseq/model.pt). It recomputes the downstream scores, statistical tests and plots. No test probabilities or hit calls are read from the reference tables during analysis.
- Generated files go to `artifacts/human_deepm6aseq/`. Set the same `OUT=/path/to/results` on both Make commands to use another directory. Only downloads, analysis code and the frozen model and motif inputs are needed to generate results.
- [verify.py](../../src/human/verify.py) checks the converted and matched table hashes, 24 archived tables, all nine CNN metrics, the DDGMMH ranking subset and the readability of all four archived and regenerated PNGs. Counts, labels, ranks and peak offsets must match. Absolute tolerances are 0.000002 for CNN metrics, the Grad-CAM cutoff and distance estimates, and 1e-10 for other numeric table values. Figure files need not be byte-identical across machines.

## Refit separately

```sh
make train-human
make discover-human
```

The first command writes a fresh checkpoint, epoch log, predictions, ROC plot and metrics to `artifacts/human_deepm6aseq-training/`. The second also needs Java on PATH. It downloads the checksum-pinned ChIPMunk JAR and writes a new discovery run under `artifacts/human_deepm6aseq-discovery/`, including `discovered/{five,three}.txt` and `flank_enrichment.tsv`. Neither command replaces archived files. ChIPMunk starts randomly, so candidates and cutoffs can change. CNN training fixes seed 42, but numerical behavior can vary by platform. Use the frozen inputs to check the historical slide numbers.

### Why two slide fits and a separate refit?

The two discovery runs shown on pages 23–24 each identified a 3′ matrix with consensus UGGCCA. A later run with identical training sequences and random initialization selected a 3′ matrix with consensus UAGA (418 positive hits versus 322 controls in 2,227 pairs, within-run Holm-adjusted p = 0.001). UGGCCA was absent from that run’s ten candidates. All three runs used the same test pairs, so the later run measures sensitivity to the discovery process and cannot establish independent replication.

The replay scores the [saved refit matrices](../../results/human_deepm6aseq/matrices/refit/) and verifies [refit.tsv](../../results/human_deepm6aseq/refit.tsv) separately. The slide summaries still use the original two fits. A new `make discover-human` run may select different candidates again.

## How the cohorts relate

| Published human split | Positive | Candidate control | Matched pairs |
| --- | ---: | ---: | ---: |
| Training | 24,532 | 24,518 | 8,989 |
| Test | 6,307 | 6,304 | 2,227 |

The original FASTA conversion is adapted from Aleksandr Matsun’s project converter. The reported positive offset in the header identifies the selected A, which can lie away from the window midpoint. The matching code requires that A to be the center of an exact DRACH with 20 usable bases on both sides of the five-base motif. Of 6,307 test positives, 5,062 have a DRACH at the reported site and 2,926 have usable flanks. Within each split it selects controls with the same five bases and an A offset within five positions, prioritizing exact offsets and using each control once. The resulting 2,227 pairs contain 4,454 windows. A candidate control has no confirmed unmethylated label.

### Flank analysis

1. Search the 5′ and 3′ flanks separately in the 8,989 training positives, retaining five matrices per flank. Normalize each column of base counts into probabilities. Form log₂ odds with a 1e-6 pseudocount against the corresponding training control base frequencies, with one count added per base.
2. Scan each flank in RNA orientation. A hit means its best score reaches the 95th percentile of training control maxima, using the higher observed quantile. Test the paired hit difference with 9,999 two-sided sign flips, grouping pairs connected by exact sequence or original ID. Apply Holm correction across all ten candidates in each fit.
3. Inspect `first.tsv` and `repeat.tsv`. The same 2,227 test pairs were reused in both runs. Removing pairs that share a sequence with training leaves 2,223 pairs and adjusted p = 0.004 for the selected motif. UGGCCA lists the most frequent base at each position. DDGMMH summarizes the retained probability mass. Both are descriptions of the fitted matrix.
4. For cell-source comparisons, use the repeat matrix as in the archived analysis. Link positive sites to GSE71154 and GSE63753 by hg38 coordinate, strand and 45-base context. Compare the three single-source groups with cluster-robust tests, adjusting the two overall tests and six pairwise tests separately. Keep 426 multi-source and 460 unassigned positives in the pooled total. The [slide 15 table](../../results/human_deepm6aseq/source_enrichment.tsv) reports percentages with the number of matched pairs as the denominator. The difference in percentage points is 100 × (positive hits − control hits) / pairs, rounded once at the end. These groups do not establish a healthy-versus-cancer comparison.
5. For the protein ranking, score the modal word against each eligible matrix at its best six-column offset with a uniform background. Take the median across matrices per protein. The 2.31 bits for RBMY1J is a computed match score. It ranks first across 224 proteins for UGGCCA. Within RBMY1J, 232 other six-base words score higher.

### Manuscript protein screen

The manuscript extends the presentation's UGGCCA screen to [all 11 six-mers](../../results/human_deepm6aseq/pwm_words.tsv) accepted by the original downstream PWM. The same replay and verification commands above cover both analyses. The [screen](../../src/human/pwm_words.py) enumerates all 4,096 words, includes UUGACA at the exact cutoff, and checks that the union of matches covers 176 positive and 115 control windows. A window can contain multiple words, so the per-word counts overlap.

For each six-mer, rank 224 human protein entries by their median log-odds scores using the same [CisBP-RNA scoring code](../../src/human/evidence.py) as for UGGCCA. Matrices shorter than six bases are ineligible. The two RBMY1A1 matrices in this collection are both five bases wide. Each distinct word has equal weight in the summary, regardless of its frequency in the test data.

- To reproduce the manuscript table, keep rows with `median_rank <= 10` in [protein_summary.tsv](../../results/human_deepm6aseq/protein_summary.tsv). Use `protein`, `median_rank`, `best_rank` and `top_ten` (out of 11). Nine entries qualify, including RBMY1J and RC3H2 at median rank 10.
- [all_ranks.tsv](../../results/human_deepm6aseq/all_ranks.tsv) contains all 2,464 scores. `protein_rank` compares proteins for a fixed word. `word_rank_of_4096` compares words for a fixed protein.
- [top_three.tsv](../../results/human_deepm6aseq/top_three.tsv) lists the top three matches per word. [word_leaders.tsv](../../results/human_deepm6aseq/word_leaders.tsv) also shows the three eligible RBMY entries' ranks for each word.

The rankings describe sequence preferences. They cannot establish binding at the reported sites, family-level enrichment or recruitment of the methylation complex.

### CNN analysis

1. Use the full published human training split for model development. Select the epoch by AUROC on one internal stratified fold grouped by original pair ID. See the [model settings](../../configs/experiments/human_deepm6aseq.toml). Evaluate on all 12,611 published test windows.
2. For matched windows, average positive-logit gradients by channel at the last convolutional activation, weight the activations and apply ReLU. Interpolate to base positions. Within ±22 nt, exclude every four-base interval touching any exact DRACH. Take the highest remaining four-base mean. The 95th percentile across the 17,978 matched training windows is 0.00951829. Apply this fixed cutoff to 2,227 matched positive test windows. This yields 190, or 8.53%.
3. Sort the heatmap by peak position and mask DRACH sites in gray. Rank all exact six-base words by the number of selected windows containing each word anywhere. Count each window once per word. For overlap, use the first fitted matrix on the downstream 20 nt and require at least one shared base with the peak.
4. Independently of peak selection, compare second-DRACH A substitutions with the same substitution at a nearby non-DRACH A on the same side. Keep the selected motif intact. Average eligible C, G and U alternatives and then sites per window within each distance band. The figure shows motif drop minus control drop in whole-window logits with pointwise 95% intervals from 4,000 cluster resamples. Clusters link matched pairs by gene, transcript, original ID, exact sequence or overlapping genomic interval. The plot measures model sensitivity, and does not establish methylation changes at individual sites.
