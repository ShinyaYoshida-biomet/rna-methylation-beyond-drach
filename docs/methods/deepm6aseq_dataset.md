# How we built matched RNA pairs from DeepM6ASeq

## How researchers detect m6A in RNA

Which adenosine in an RNA sequence carries the N⁶-methyladenosine (m6A) modification? **miCLIP** (m6A individual-nucleotide-resolution crosslinking and immunoprecipitation) is a sequencing method that can pinpoint individual modified bases.

Researchers use ultraviolet light to attach an m6A-specific antibody to RNA. When the RNA is copied into DNA, the attached antibody can cause characteristic copying errors or stops. These signals help locate the modified base ([Linder et al., 2015](https://www.nature.com/articles/nmeth.3453)). A related method, **m6A-CLIP-seq**, also maps individual sites ([Ke et al., 2015](https://pubmed.ncbi.nlm.nih.gov/26404942/)).

## Where the experimental results are available

Researchers deposit sequencing data in public repositories such as the Gene Expression Omnibus (GEO). [m6A-Atlas v2.0](https://doi.org/10.1093/nar/gkad691) brings together sites reported by 13 high-resolution methods across seven species. Its [human cell-source table](https://rnamd.org/m6a/download/high/hg38/hg38_CL_Tech.txt.gz) includes records from two studies relevant to our analysis.

| GEO study | Method recorded in m6A-Atlas | Human cells we looked up |
|---|---|---|
| [GSE63753](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63753) | miCLIP | HEK293 |
| [GSE71154](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71154) | m6A-CLIP-seq | A549 and CD8+ T cells |

**DeepM6ASeq supplied our RNA sequences and their labels.** We later used m6A-Atlas to [identify possible cell sources](#what-do-we-know-about-the-human-cell-sources) for the positive sites in our matched test pairs.

## How DeepM6ASeq turned sites into sequence windows

[Zhang and Hamada (2018)](https://doi.org/10.1186/s12859-018-2516-4) used published m6A sites to build a dataset for training DeepM6ASeq to predict whether an RNA sequence contains m6A. They mapped sites to the longest annotated transcript of each gene in Ensembl release 91. To reduce redundancy, they grouped sites within 50 nucleotides (nt) of one another and chose a central site to represent each group.

A **window** is a segment of 101 consecutive bases from a transcript. The authors created two kinds of windows.

- **Positive windows** contained at least one reported m6A site. The authors randomly varied the window start where possible, so the reported A could lie away from the midpoint.
- **Candidate controls** contained no reported m6A site. For each positive, the authors searched upstream and downstream for the closest eligible window. Some short transcripts had no suitable control. A control can still contain a sequence that permits methylation. An undetected m6A site could also be present.

## Which human windows we used

The [DeepM6ASeq archive](https://github.com/rreybeyb/DeepM6ASeq/tree/master/data) contains human, mouse and zebrafish sequences. We read four human files from `data/hs/`, excluding the separate HepG2 and brain datasets and the unbalanced test controls. The **61,661 human windows** included 30,839 positives and 30,822 candidate controls. A transcript or cell source can contribute many windows.

We kept the [published split](../../results/human_deepm6aseq/published_split.tsv) of 49,050 training windows (79.5%) and 12,611 test windows (20.5%). We used all four files to develop and evaluate our human convolutional neural network (CNN). To compare the bases surrounding DRACH, we built a smaller set of pairs **separately within each split**.

### From 61,661 human windows to 11,216 matched pairs

**DRACH** is a five-base RNA pattern often found at m6A sites. It can also occur in controls. We wanted to compare the **flanks**, the bases immediately before and after DRACH, while keeping the five bases themselves the same.

```text
           61,661 human windows from DeepM6ASeq (101 nt each)
                 49,050 training  |  12,611 test
                                  |
              +-------------------+----> CNN uses all 61,661
              |
              v
     Match within each split (counts below combine both splits)
              +---------------------------------------+
              |                                       |
       30,839 positives                     30,822 candidate controls
              |                                       |
       29,907 with a DRACH                  24,893 with a DRACH
              |                                       |
       24,854 with the reported A           Consider every DRACH
       at the center of a DRACH             in each control window
              |                                       |
              |      Require 20 usable bases          |
              |      on each side of DRACH            |
              v                                       v
       14,574 eligible positives            19,420 eligible controls
              |                                       |
              +-------------------+-------------------+
                                  |
                   Match identical five-base sequences
                   with A positions at most 5 nt apart
                                  |
               Training         8,989 pairs    17,978 windows
               Test             2,227 pairs     4,454 windows
               Total           11,216 pairs    22,432 windows
```

## Which DRACH sites and flanks qualified

DRACH describes a family of five-base sequences. D allows A, G or U, R allows A or G, and H allows A, C or U. The middle A and the following C are fixed. For example, **GGACA** is one DRACH sequence. The FASTA files use T where we show U in RNA.

Of the 61,661 windows, **54,800 contained at least one DRACH**. A window with several occurrences counts once in this table.

| Human FASTA file | At least one DRACH anywhere | No DRACH | All windows |
|---|---:|---:|---:|
| `train_pos.fa` | 23,789 | 743 | 24,532 |
| `train_neg.fa` | 19,761 | 4,757 | 24,518 |
| `test_pos.fa` | 6,118 | 189 | 6,307 |
| `test_neg.fa` | 5,132 | 1,172 | 6,304 |
| **Total** | **54,800** | **6,861** | **61,661** |

For **positive windows**, we read the position of the reported A from the number immediately before `::` in the FASTA header. Positions start at zero. We required this A to be the middle base of a DRACH. For example, 6,118 test positives contained a DRACH somewhere, but only 5,062 had one at the reported site.

For **control windows**, there was no reported m6A position to guide us. We considered every DRACH, including overlapping occurrences. A control qualified if at least one occurrence passed the flank check.

For **both groups**, we required at least 20 consecutive known bases on each side of the five-base motif. We excluded any candidate site with an unknown base (`N`) in the resulting 45-base interval. In a 101-base window, the central A must therefore be at offset 22 through 78, inclusive.

```text
                              selected A
                                  |
                                  v
5'   [20 upstream bases]        GGACA        [20 downstream bases]   3'
          -22 to -3            -2 to +2             +3 to +22
```

## Why we used 20 bases on each side

We used [ChIPMunk](chipmunk_motif_enrichment.md) to search each flank for recurring patterns, or motifs, 4 to 12 bases long. A 10-base flank gives a 10-base motif only one possible starting position and cannot fit an 11- or 12-base motif. A 20-base flank gives a 12-base motif nine possible starts and a six-base motif 15.

Longer flanks leave fewer usable windows because the reported A can lie near either edge. We later checked how many windows each flank length would retain **before control matching**. We started with the 19,792 training positives and 5,062 test positives that had a DRACH at the reported A. We counted outward from each end of DRACH to the first `N` or the window edge. The percentages show how many of those windows had enough sequence on both sides.

| Bases per side | Training windows (of 19,792) | Test windows (of 5,062) |
|---:|---:|---:|
| 10 | 15,768 (79.7%) | 4,016 (79.3%) |
| **20** | **11,648 (58.9%)** | **2,926 (57.8%)** |
| 30 | 7,592 (38.4%) | 1,890 (37.3%) |
| 40 | 3,425 (17.3%) | 840 (16.6%) |

**A 20-base flank was the shortest option we compared that could fit every candidate length.** It retained more than half of the positives with DRACH at the reported A in both splits. Requiring 30 bases would exclude another 1,036 test windows. We matched controls and tested enrichment only at 20 bases per side, so this comparison cannot establish which width gives the strongest biological signal.

## How we built each pair

DeepM6ASeq chose controls by proximity on the transcript. For our question, a nearby control could still differ at the very motif we wanted to hold constant. For example, GGACA and UAACA both fit DRACH. Matching GGACA with GGACA lets us ask whether the surrounding bases differ when the five core bases are identical.

We ran the [matching algorithm](../../src/human/prepare.py) once on the training set and once on the test set.

1. **List eligible control sites.** Group each occurrence by its exact five letters and the position of its central A within the 101-base window. A single control can offer several sites.
2. **Match the closest positions first.** First match all possible positives at identical offsets. Repeat for differences of 1, 2, 3, 4 and 5 nt, in that order. Within each pass, visit unmatched positives in FASTA order. At equal distance, try the lower control offset first. If several controls share the motif and offset, take the last available one in FASTA order.
3. **Use each window once.** Once a control is paired, remove all its other sites from consideration. Exclude any positive still unmatched after the final pass.

The 5-nt limit compares positions **within the two windows**. The windows can come from different genes, cell types or genomic regions.

### A real example from the human test set

In positive `site_9776`, the reported A is at offset 38 in GGACA. Its original nearby control contains three DRACHs, but none is GGACA. A different control, `site_4384`, contains GGACA at offsets 10 and 40. Offset 10 leaves too little upstream sequence. Offset 40 qualifies and differs from 38 by only two bases.

These are the 45-base excerpts from pair `50289` in `anchors.tsv`, aligned on GGACA for display.

```text
                     5' flank              DRACH   3' flank
Positive  site_9776  UAUCGCUGACUUCAUGGAAU  GGACA   UCCUGUAUAAGCACUGAAAA
Control   site_4384  GAGUCAGACCUGGAGGUGGC  GGACA   GGUGGGCUUGCUGUGUACAC
```

The `source_pair` column preserves each original ID. The new `pair` column links the two rows we matched. The `anchor` column gives the selected A's offset in each full window.

## Final training and test datasets

### How many windows passed each step?

| Selection step | Training | Test | Total |
|---|---:|---:|---:|
| All positive windows | 24,532 | 6,307 | 30,839 |
| With a DRACH anywhere | 23,789 | 6,118 | 29,907 |
| With a DRACH at the reported A | 19,792 | 5,062 | 24,854 |
| **Eligible positives after the flank check** | **11,648** | **2,926** | **14,574** |
| All candidate control windows | 24,518 | 6,304 | 30,822 |
| With a DRACH anywhere | 19,761 | 5,132 | 24,893 |
| **Eligible controls after the flank check** | **15,457** | **3,963** | **19,420** |
| Eligible positives left unmatched | 2,659 | 699 | 3,358 |
| Eligible controls left unused | 6,468 | 1,736 | 8,204 |
| **Matched pairs** | **8,989** | **2,227** | **11,216** |
| **Windows in those pairs** | **17,978** | **4,454** | **22,432** |

Passing the [flank check](../../results/human_deepm6aseq/anchor_qc.tsv) made a window eligible for matching. For example, 3,963 test controls were eligible, but 699 of the 2,926 eligible test positives had no unused control meeting both matching rules when the algorithm finished. That left **2,227 test pairs**, each with one positive and one control.

Training accounted for 80.1% of the matched pairs and testing for 19.9%. These proportions resulted from matching within the published splits. We did not reshuffle the pairs or stratify them by tissue or cancer status.

### Which analysis used which sequences?


| Analysis | Training | Test |
|---|---|---|
| [Human CNN](../../src/human/cnn.py) | 49,050 windows for model development, including an internal validation fold stratified by label and grouped by original pair ID | All 12,611 windows for the published-split evaluation |
| [ChIPMunk enrichment](chipmunk_motif_enrichment.md) | 8,989 positives for discovery and their 8,989 controls for scoring and cutoffs | 2,227 positive–control pairs |
| [Grad-CAM](../../src/human/gradcam.py) | 17,978 matched windows for the peak cutoff | 190 of the 2,227 matched positives exceeded the cutoff |
| [Second-DRACH edits](../../results/human_deepm6aseq/coverage.tsv) | Used the trained CNN | 1,914 eligible positives and 1,605 eligible controls, selected independently of the 190 strong peaks |

The CNN predicts the label of the whole window. The matched analysis asks whether a nearby pattern appears more often in positive windows after matching the selected DRACH. Neither analysis directly measures how changing a flank affects methylation at an individual A.

### What do we know about the human cell sources?

The FASTA records do not give a cell type for each window. We [compared positive test sites with m6A-Atlas](../../src/human/sources.py) using genomic position, strand and the 45-base sequence around each site. We linked 1,767 of the 2,227 positive windows to at least one of the three cell sources in the two GEO studies.

| Source linked to the positive site | Matched test pairs |
|---|---:|
| A549 lung cancer cells only | 521 |
| CD8+ T cells only | 276 |
| HEK293 embryonic kidney–derived cells only | 544 |
| More than one of these sources | 426 |
| No assignment from these records | 460 |
| **Total** | **2,227** |

These [source assignments](../../results/human_deepm6aseq/source_counts.tsv) describe the positive site in each pair. They cannot establish the source of its matched control or support a healthy-versus-cancer comparison. The [source-specific enrichment table](../../results/human_deepm6aseq/source_enrichment.tsv) keeps the multi-source and unassigned pairs in the pooled result.

### Where zebrafish fits

The same archive contains zebrafish (*Danio rerio*) in `data/dr/`. The original authors retained sites reported in both biological replicates. We used these files in an [earlier zebrafish analysis](../progress/2026-12-05_zebrafish_flank_distances.md).

| Zebrafish split | Positives | Candidate controls | All windows | Matched pairs in the earlier analysis |
|---|---:|---:|---:|---:|
| Training | 11,055 | 11,053 | 22,108 | 4,847 |
| Test | 2,826 | 2,825 | 5,651 | 1,243 |

All 27,759 zebrafish windows are separate from the 61,661 human windows. The final human CNN, motif discovery, cutoff calibration and validation used human data throughout.

### Inspect the pairs yourself

Follow the [human workflow](../../workflows/human_deepm6aseq/README.md) to reproduce the data. The [downloader](../../src/human/download.py) checks the archive's SHA-256 digest. The [FASTA converter](../../src/human/fasta.py) preserves the original headers.

After `make reproduce-human`, look in `artifacts/human_deepm6aseq/` for `hs.tsv` (all windows), `offset_checks.tsv` (positive-site checks by strand), `anchor_qc.tsv` (window counts by DRACH content and flank availability) and `anchors.tsv` (two rows per matched pair). To inspect the example above, run this command from the repository root.

```sh
awk -F '\t' 'NR == 1 || $3 == 50289' artifacts/human_deepm6aseq/anchors.tsv
```

Run `make verify-human` to check the generated window and pair tables against the [recorded checksums](../../src/human/verify.py).
