# How we built matched RNA pairs from DeepM6ASeq

A **window** is a segment of 101 consecutive bases from a longer RNA transcript. We used **61,661 human RNA windows** from DeepM6ASeq to develop and evaluate our classifier. To study the bases around DRACH, we narrowed the dataset to **8,989 training pairs** and **2,227 test pairs**. Each pair contains one m6A-positive window and one control with the same five-base DRACH sequence at a similar position. This lets us compare the surrounding bases while holding the core sequence fixed.

## Where the windows came from

[Zhang and Hamada (2018)](https://doi.org/10.1186/s12859-018-2516-4) built DeepM6ASeq using miCLIP data, which identify reported m6A sites at single-base resolution. They mapped sites to the longest annotated transcripts in Ensembl release 91, grouped sites within 50 bases of each other and chose a representative site from each group.

- A **positive window** contains a reported m6A site. The authors varied its position inside the 101-base sequence, so the reported A can lie away from the midpoint.
- A **candidate control** is a nearby 101-base window with no reported m6A site. The authors chose the closest eligible window upstream or downstream where possible. A control could still contain a DRACH sequence. An undetected site could also be present.

The [DeepM6ASeq archive](https://github.com/rreybeyb/DeepM6ASeq/tree/master/data) contains human, mouse and zebrafish sequences. Our final analysis read four files from `data/hs/` and kept the published split. It excluded the separate HepG2/brain files and the unbalanced test controls. Each count below represents a sequence window. Many windows can come from the same transcript or cell source.

| Human FASTA file | At least one DRACH anywhere | No DRACH | All windows |
|---|---:|---:|---:|
| `train_pos.fa` | 23,789 | 743 | 24,532 |
| `train_neg.fa` | 19,761 | 4,757 | 24,518 |
| `test_pos.fa` | 6,118 | 189 | 6,307 |
| `test_neg.fa` | 5,132 | 1,172 | 6,304 |
| **Total** | **54,800** | **6,861** | **61,661** |

The [published split](../../results/human_deepm6aseq/published_split.tsv) gives 49,050 training windows (79.5%) and 12,611 test windows (20.5%). Across both splits there are 30,839 positives and 30,822 controls.

## How we built each pair

The original DeepM6ASeq controls were chosen for proximity to a positive window. Our question required a second matching step. For example, a positive with GGACA and a nearby control with UAACA differ in the core sequence itself. Comparing their flanks would leave that difference unexplained.

DRACH describes a family of five-base sequences. D allows A, G or U, R allows A or G, and H allows A, C or U. The middle A and the next C are fixed. We required an exact match across all five letters. The source files use T where RNA is shown here with U.

```text
                              selected A
                                  ↓
5′   [20 upstream bases]        GGACA        [20 downstream bases]   3′
          −22 to −3            −2 to +2             +3 to +22
```

We ran the [matching algorithm](../../src/human/prepare.py) separately within the training and test splits.

1. **Locate the positive site.** Read the zero-based offset immediately before `::` in the positive FASTA header. Keep the window only if that A is the middle base of a DRACH. A different DRACH elsewhere in the same window cannot substitute for the reported site.
2. **Check the flanks.** Require 20 bases on each side of the five-base motif, with no unknown base (`N`) in the resulting 45-base interval. In a 101-base window the A must therefore be at offset 22 through 78, inclusive.
3. **Build a control pool.** Find every DRACH in every control, including overlapping occurrences. Apply the same flank check. Index each eligible occurrence by its five letters and the offset of its A. One control can offer several possible matches.
4. **Match the closest positions first.** Make a pass over all positives for exact offsets, then separate passes for differences of 1, 2, 3, 4 and 5 bases. Within a pass, visit unmatched positives in FASTA order. At equal distance try the lower control offset first. If several controls share that offset and motif, take the last available one in FASTA order.
5. **Use each window once.** Once a match is made, mark the entire control as used, including all its other possible sites. Drop positives that have no available match after the final pass.

This procedure matches position **within the window**. It does not require the two windows to come from the same gene, cell type or genomic neighborhood.

### A real example from the human test set

For positive `site_9776`, the reported A is at offset 38 in GGACA. Its original nearby control has three DRACHs, but none is GGACA. A different control, `site_4384`, contains GGACA at offsets 10 and 40. Offset 10 leaves too little upstream sequence. Offset 40 is eligible and just two bases away from 38.

The following 45-base excerpts show pair `50289` in the generated `anchors.tsv`. We aligned the two motifs for display.

```text
                     5′ flank              DRACH   3′ flank
Positive  site_9776  UAUCGCUGACUUCAUGGAAU  GGACA   UCCUGUAUAAGCACUGAAAA
Control   site_4384  GAGUCAGACCUGGAGGUGGC  GGACA   GGUGGGCUUGCUGUGUACAC
```

The original IDs remain in `source_pair`. The new `pair` column connects the two rows used in our comparison. The `anchor` column records the selected A's offset in each full window.

## How many windows passed each step?

| Selection step | Training | Test |
|---|---:|---:|
| All positive windows | 24,532 | 6,307 |
| Positive windows with a DRACH anywhere | 23,789 | 6,118 |
| Reported A is the middle A of a DRACH | 19,792 | 5,062 |
| That DRACH has two usable 20-base flanks | 11,648 | 2,926 |
| Positive windows with an available matched control | **8,989** | **2,227** |
| Total windows in those pairs, including controls | **17,978** | **4,454** |

In the test set, 6,118 positives contained a DRACH somewhere, but only 5,062 had one at the reported site. Of the 2,926 that also passed the flank check, 699 had no available control under the matching rules. Each of the remaining 2,227 contributed one pair.

### Why we used 20 bases on each side

ChIPMunk searched for motifs 4 to 12 bases long. A 10-base flank cannot fit the two longest lengths. A 20-base flank gives even a 12-base motif nine possible starting positions while retaining more than half of the positive windows with DRACH at the reported site in both splits.

We later checked how many human positive windows would have enough sequence at each width **before matching controls**. We started with windows where the reported A is the middle A of a DRACH. On each side of the five-base DRACH, we counted consecutive bases up to the first unknown base (`N`) or the window edge. Both sides had to reach the specified length.

| Bases per side | Training windows (of 19,792) | Test windows (of 5,062) |
|---:|---:|---:|
| 10 | 15,768 (79.7%) | 4,016 (79.3%) |
| **20** | **11,648 (58.9%)** | **2,926 (57.8%)** |
| 30 | 7,592 (38.4%) | 1,890 (37.3%) |
| 40 | 3,425 (17.3%) | 840 (16.6%) |

Requiring 30 bases instead of 20 would exclude another 1,036 test windows. We matched controls and tested motif enrichment only at 20 bases per side. The counts show how much data each width leaves available. They cannot tell us where the biological signal ends.

## Which analysis used which sequences?

| Analysis | Training | Test |
|---|---|---|
| [Human CNN](../../src/human/cnn.py) | 49,050 windows for model development, including an internal validation fold grouped by original pair ID | All 12,611 windows for the published-split evaluation |
| [ChIPMunk enrichment](chipmunk_motif_enrichment.md) | 8,989 positives for discovery and their 8,989 controls for scoring and cutoffs | 2,227 positive–control pairs |
| [Grad-CAM](../../src/human/gradcam.py) | 17,978 matched windows for the peak cutoff | 190 of the 2,227 matched positives exceeded the cutoff |
| [Second-DRACH edits](../../results/human_deepm6aseq/coverage.tsv) | Used the trained CNN | 1,914 eligible positives and 1,605 eligible controls, selected independently of the 190 strong peaks |

The CNN predicts the label of the whole window. The matched analysis asks whether a nearby pattern appears more often in positive windows after matching the selected DRACH. Neither analysis directly measures how changing a flank affects methylation at an individual A.

## What do we know about the human cell sources?

The FASTA records do not give a cell type for each window. We [linked positive test sites](../../src/human/sources.py) to the human m6A-Atlas table using genomic position, strand and the surrounding 45 bases. We used records from [GSE71154](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71154) and [GSE63753](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63753).

| Source linked to the positive site | Matched test pairs |
|---|---:|
| A549 lung cancer cells only | 521 |
| CD8+ T cells only | 276 |
| HEK293 embryonic kidney–derived cells only | 544 |
| More than one of these sources | 426 |
| No assignment from these records | 460 |
| **Total** | **2,227** |

These [source assignments](../../results/human_deepm6aseq/source_counts.tsv) describe the positive site in each pair. They cannot establish the source of its matched control or support a healthy-versus-cancer comparison. The [source-specific enrichment table](../../results/human_deepm6aseq/source_enrichment.tsv) keeps the multi-source and unassigned pairs in the pooled result.

## Where zebrafish fits

The same archive contains zebrafish (*Danio rerio*) in `data/dr/`. The original authors retained sites reported in both biological replicates. We used these files in an [earlier zebrafish analysis](../progress/2026-12-05_zebrafish_flank_distances.md).

| Zebrafish split | Positives | Candidate controls | All windows | Matched pairs in the earlier analysis |
|---|---:|---:|---:|---:|
| Training | 11,055 | 11,053 | 22,108 | 4,847 |
| Test | 2,826 | 2,825 | 5,651 | 1,243 |

All 27,759 zebrafish windows are separate from the 61,661 human windows. The final human CNN, motif discovery, cutoff calibration and validation used human data throughout.

## Inspect the pairs yourself

Follow the [human workflow](../../workflows/human_deepm6aseq/README.md) to reproduce the data. The [downloader](../../src/human/download.py) checks the archive's SHA-256 digest. The [FASTA converter](../../src/human/fasta.py) preserves the original headers.

After `make reproduce-human`, look in `artifacts/human_deepm6aseq/` for `hs.tsv` (all windows), `offset_checks.tsv` (positive-site checks by strand) and `anchors.tsv` (two rows per matched pair). To inspect the example above, run this command from the repository root.

```sh
awk -F '\t' 'NR == 1 || $3 == 50289' artifacts/human_deepm6aseq/anchors.tsv
```

Run `make verify-human` to check the generated window and pair tables against the [recorded checksums](../../src/human/verify.py).
