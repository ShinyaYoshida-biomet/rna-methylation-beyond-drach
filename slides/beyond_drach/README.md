# Beyond DRACH · final human presentation

[Read the 25-page PDF](Beyond%20DRACH.pdf) · [Reproduce the results](../../workflows/human_deepm6aseq/README.md)

Use the PDF for page numbers. The release follows the December 8 presentation, with corrections to the methods, peak overlap, cell-source comparison and distance heading. Keep the editable Keynote deck locally and export only the visible slides to the shared PDF. The earlier HTML and transcript belong to an earlier presentation.

## Where each number comes from

The [reference directory](../../results/human_deepm6aseq/) contains the archived results. The replay writes the same filenames in `artifacts/human_deepm6aseq/`, together with figures and intermediate tables.

| PDF pages | What to check | Files |
| --- | --- | --- |
| 1–10 | Biological motivation, reader examples and a proposed mechanism. The cartoons illustrate hypotheses. | The reader examples on pp. 5–6 cite Huang et al. (2018) and Wang et al. (2014). |
| 11–12, 22 | 61,661 human windows in the published split. The illustrated DRACH pairs are a subset. | [Published split](../../results/human_deepm6aseq/published_split.tsv), [anchor QC](../../results/human_deepm6aseq/anchor_qc.tsv), generated `anchors.tsv` |
| 13, 23–24 | In both presentation fits, one of ten matrices passed Holm correction. Positive hits were 176/2,227 versus 115/2,227 in controls. Both fits used the same test pairs. | [All candidates](../../results/human_deepm6aseq/candidates.tsv), [first fit](../../results/human_deepm6aseq/first.tsv), [repeat fit](../../results/human_deepm6aseq/repeat.tsv), [Training logo](../../results/human_deepm6aseq/figures/training_logo.png) |
| 14, 20 | The heatmap covers ±22 nt. Word counts cover all 101 nt. See below for the distinction between frequency and overlap. | [Cutoff](../../results/human_deepm6aseq/cutoff.tsv), [peak starts](../../results/human_deepm6aseq/peak_positions.tsv), [overlap](../../results/human_deepm6aseq/peak_summary.tsv), [all 4,096 words](../../results/human_deepm6aseq/exact_words.tsv), [Heatmap](../../results/human_deepm6aseq/figures/strong_peaks.png), [108 DDGMMH words](../../results/human_deepm6aseq/matching_words.tsv) |
| 15 | The overall test of differences in paired excess across three exclusive sources gave Holm-adjusted p = 0.0295. No adjusted pairwise test passed 0.05. | [Slide 15 table](../../results/human_deepm6aseq/source_enrichment.tsv), [all source categories](../../results/human_deepm6aseq/source_counts.tsv), [tests](../../results/human_deepm6aseq/source_tests.tsv), outcome `paired_excess` |
| 16–18 | RBMY1J ranked first among 224 proteins scored for UGGCCA. Binding at these sites and writer recruitment remain open questions. | [Protein scores](../../results/human_deepm6aseq/protein_preferences.tsv) |
| 19 | AUROC 0.82929 on all 12,611 published human test windows. | [Metrics](../../results/human_deepm6aseq/cnn_metrics.json), [ROC curve](../../results/human_deepm6aseq/figures/roc.png) |
| 21 | Extra logit drop from changing a second DRACH relative to a nearby A. Each series represents a different window label. | [Coverage](../../results/human_deepm6aseq/coverage.tsv), [distance estimates](../../results/human_deepm6aseq/distance_effects.tsv), [Distance plot](../../results/human_deepm6aseq/figures/distance.png) |
| 13, 25 | DDGMMH summarizes the selected matrix at both 95% and 90% coverage per position. | [Selected motif at 95%](../../results/human_deepm6aseq/iupac.tsv), [all first-fit motifs at 90%](../../results/human_deepm6aseq/candidate_codes.tsv) |

## Figures and tables

These figures come from the verified human workflow. To regenerate them and check the tables, run the following commands from the repository root.

```sh
uv sync --locked
make reproduce-human
make verify-human
```

### Page 13 · Human flank motif

![Base frequencies at each of six positions in the first UGGCCA training matrix](../../results/human_deepm6aseq/figures/training_logo.png)

The logo shows base frequencies in the [first training matrix](../../results/human_deepm6aseq/matrices/first/three.txt). The [two slide runs](../../results/human_deepm6aseq/candidates.tsv) both identified UGGCCA. A [later refit](../../results/human_deepm6aseq/refit.tsv) selected UAGA instead. All three runs reused the same test pairs. See the [workflow guide](../../workflows/human_deepm6aseq/README.md#why-two-slide-fits-and-a-separate-refit) for the implications.

### Pages 14 and 20 · Strong Grad-CAM peaks

![190 positive windows ordered by peak location from 22 bases upstream to 22 bases downstream](../../results/human_deepm6aseq/figures/strong_peaks.png)

[Peak positions](../../results/human_deepm6aseq/peak_positions.tsv) · [Overlap counts](../../results/human_deepm6aseq/peak_summary.tsv) · [DDGMMH words ranked among all 4,096 six-base words](../../results/human_deepm6aseq/matching_words.tsv)

In 190 human positive test windows above the training cutoff, 9 contained the exact word UGGCCA anywhere. Its tied rank was 368. The position matrix also matches related sequences. In the specified downstream flank, 18 windows passed the matrix threshold and in 8 a qualifying match shared at least one base with the four-base peak. Only one window contained exact UGGCCA in that flank and its peak did not overlap that word.

The red words in the table fit the broader DDGMMH code. The code accepts 108 words. A match to this code alone does not meet the definition of a matrix hit. Gray heatmap cells mark masked DRACH bases. The experiment measures associations with window labels and model scores. Whether changing this flank alters methylation at the selected A remains unknown.

### Page 15 · Motif enrichment varied across human cell sources

[Download the four slide rows](../../results/human_deepm6aseq/source_enrichment.tsv) · [All eight source categories](../../results/human_deepm6aseq/source_counts.tsv) · [Overall and pairwise tests](../../results/human_deepm6aseq/source_tests.tsv)

| Source linked to the positive site | Matched pairs | Positive hits | Control hits | Difference (percentage points) |
| --- | ---: | ---: | ---: | ---: |
| All human test pairs | 2,227 | 176 (7.90%) | 115 (5.16%) | +2.74 |
| A549 lung cancer cells only | 521 | 51 (9.79%) | 25 (4.80%) | +4.99 |
| CD8+ T cells only | 276 | 26 (9.42%) | 11 (3.99%) | +5.43 |
| HEK293 embryonic kidney–derived cells only | 544 | 31 (5.70%) | 35 (6.43%) | −0.74 |

Each pair inherits the source of its positive site. The pooled row includes 426 pairs linked to multiple sources and 460 with no assigned source. The three exclusive groups account for the other 1,341 pairs.

The overall test compares the positive-minus-control differences across those three groups (Holm-adjusted p = 0.0295). No individual pairwise comparison passed correction. These data cannot isolate a cancer effect from cell source.

### Page 19 · Human CNN performance

![ROC curve for the human CNN on the full published test set](../../results/human_deepm6aseq/figures/roc.png)

[All test metrics](../../results/human_deepm6aseq/cnn_metrics.json) cover 12,611 windows, including those outside the matched subset.

### Page 21 · Distance to a second DRACH

![Extra CNN score drop after editing a second DRACH by distance, with positive and control windows shown separately](../../results/human_deepm6aseq/figures/distance.png)

[Distance estimates and intervals](../../results/human_deepm6aseq/distance_effects.tsv) · [Eligible windows and sites](../../results/human_deepm6aseq/coverage.tsv)

Each point shows the mean extra drop in the whole-window CNN score after editing the second DRACH A compared with a nearby control A. The horizontal axis measures the signed distance between the two DRACH adenosines. Bars show pointwise 95% cluster intervals.
