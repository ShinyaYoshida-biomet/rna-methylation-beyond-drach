# Beyond DRACH · final human presentation

[Read the 25-page PDF](Beyond%20DRACH.pdf) · [Download the editable Keynote deck](Beyond%20DRACH.key) · [Reproduce the results](../../workflows/human_deepm6aseq/README.md)

Use the PDF for page numbers. The release follows the December 8 presentation, with corrections to the methods, peak overlap, cell-source comparison and distance heading. The Keynote file retains skipped slides for editing. Leave them skipped when exporting. The earlier HTML and transcript belong to an earlier presentation.

## Where each number comes from

The [reference directory](../../results/human_deepm6aseq/) contains the archived results. The replay writes the same filenames in `artifacts/human_deepm6aseq/`, together with figures and intermediate tables.

| PDF pages | What to check | Files |
| --- | --- | --- |
| 1–10 | Biological motivation, reader examples and a proposed mechanism. The cartoons illustrate hypotheses. | The reader examples on pp. 5–6 cite Huang et al. (2018) and Wang et al. (2014). |
| 11–12, 22 | 61,661 human windows in the published split. The illustrated DRACH pairs are a subset. | [Published split](../../results/human_deepm6aseq/published_split.tsv), [anchor QC](../../results/human_deepm6aseq/anchor_qc.tsv), generated `anchors.tsv` |
| 13, 23–24 | In both fits, one of ten matrices passed Holm correction. Positive hits were 176/2,227 versus 115/2,227 in controls. Both fits used the same test pairs. | [All candidates](../../results/human_deepm6aseq/candidates.tsv), [first fit](../../results/human_deepm6aseq/first.tsv), [repeat fit](../../results/human_deepm6aseq/repeat.tsv), `training_logo.png` |
| 14, 20 | The heatmap covers ±22 nt. Word counts cover all 101 nt. See below for the distinction between frequency and overlap. | [Cutoff](../../results/human_deepm6aseq/cutoff.tsv), [peak starts](../../results/human_deepm6aseq/peak_positions.tsv), [overlap](../../results/human_deepm6aseq/peak_summary.tsv), [all 4,096 words](../../results/human_deepm6aseq/exact_words.tsv), `strong_peaks.png`, `matching_words.tsv` |
| 15 | The overall test of differences in paired excess across three exclusive sources gave Holm-adjusted p = 0.0295. No adjusted pairwise test passed 0.05. | [Counts](../../results/human_deepm6aseq/source_counts.tsv), [tests](../../results/human_deepm6aseq/source_tests.tsv), outcome `paired_excess` |
| 16–18 | RBMY1J ranked first among 224 proteins scored for UGGCCA. Binding at these sites and writer recruitment remain open questions. | [Protein scores](../../results/human_deepm6aseq/protein_preferences.tsv) |
| 19 | AUROC 0.82929 on all 12,611 published human test windows. | [Metrics](../../results/human_deepm6aseq/cnn_metrics.json), `roc.png` |
| 21 | Extra logit drop from changing a second DRACH relative to a nearby A. Each series represents a different window label. | [Coverage](../../results/human_deepm6aseq/coverage.tsv), [distance estimates](../../results/human_deepm6aseq/distance_effects.tsv), `distance.png` |
| 13, 25 | DDGMMH summarizes the selected matrix at both 95% and 90% coverage per position. | [Selected motif at 95%](../../results/human_deepm6aseq/iupac.tsv), [all first-fit motifs at 90%](../../results/human_deepm6aseq/candidate_codes.tsv) |

## How to read page 14

In 190 human positive test windows above the training cutoff, 9 contained the exact word UGGCCA anywhere. Its tied rank was 368. The position matrix also matches related sequences. In the specified downstream flank, 18 windows passed the matrix threshold and in 8 a qualifying match shared at least one base with the four-base peak. Only one window contained exact UGGCCA in that flank and its peak did not overlap that word.

The red words in the table fit the broader DDGMMH code. The code accepts 108 words. A match to this code alone does not meet the definition of a matrix hit. Gray heatmap cells mark masked DRACH bases. The experiment measures associations with window labels and model scores. Whether changing this flank alters methylation at the selected A remains unknown.
