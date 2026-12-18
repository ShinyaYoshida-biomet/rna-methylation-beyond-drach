# How we built matched RNA pairs from DeepM6ASeq

## How researchers detect m6A in RNA

**miCLIP** (m6A individual-nucleotide-resolution crosslinking and immunoprecipitation) maps N⁶-methyladenosine (m6A) at single-base resolution. UV light crosslinks an antibody to RNA at a modified site. Characteristic errors or stops when the RNA is copied into DNA reveal the site’s position ([Linder et al., 2015](https://www.nature.com/articles/nmeth.3453)). A related method, m6A-CLIP-seq, also maps individual sites ([Ke et al., 2015](https://pubmed.ncbi.nlm.nih.gov/26404942/)).

## Where the experimental results are available

The Gene Expression Omnibus (GEO) hosts sequencing data. [m6A-Atlas v2.0](https://doi.org/10.1093/nar/gkad691) compiles sites from 13 high-resolution methods across seven species. We used two studies in its [human data table](https://rnamd.org/m6a/download/high/hg38/hg38_CL_Tech.txt.gz) to [identify cell sources](#what-do-we-know-about-the-human-cell-sources).

| GEO study | Method recorded in m6A-Atlas | Human cells we looked up |
|---|---|---|
| [GSE63753](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63753) | miCLIP | HEK293 |
| [GSE71154](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71154) | m6A-CLIP-seq | A549 and CD8+ T cells |

## How Zhang and Hamada built the DeepM6ASeq dataset

The developers of **DeepM6ASeq**, [Zhang and Hamada (2018)](https://doi.org/10.1186/s12859-018-2516-4), trained their model to predict the presence of m6A from an RNA sequence alone. They mapped published sites to the longest annotated transcript of each gene in Ensembl release 91. To limit overlap, they grouped sites within 50 nucleotides (nt) of one another and selected a central site per group.

They extracted 101-base segments, or **windows**, from each transcript.

- **Positive.** Each window contained a selected site. The authors varied the window start at random where possible, so the reported A could lie away from the midpoint.
- **Control.** They chose the nearest window upstream or downstream on the same transcript with no reported m6A site. Short transcripts sometimes lacked a suitable control. Undetected methylation was still possible.

### Why we selected new pairs

We asked whether particular sequences **flanking DRACH** were more common in m6A-positive windows. The nearest control could contain a different DRACH or none at all, making it hard to separate differences in the flanks from differences in the core sequence. We therefore kept a positive window only if we found a control with the same five bases at a similar position.

## Which human windows we used

We used the four standard human FASTA files in `data/hs/` from the [DeepM6ASeq archive](https://github.com/rreybeyb/DeepM6ASeq/tree/master/data), which also includes mouse and zebrafish data. We preserved the published training and test sets and chose controls separately within each set.

<details>
<summary>Why we left out the HepG2 and brain files and the alternative test controls</summary>

- **HepG2 and human brain** (`hepg2_brain/`). [HepG2](https://www.cellosaurus.org/CVCL_0027) is a human liver tumor cell line derived from a hepatoblastoma. Zhang and Hamada used this cell line and brain tissue for a [separate m6A-seq evaluation](https://doi.org/10.1186/s12859-018-2516-4). The 663 positive windows are centered on enrichment peaks. Their headers lack the position of a specific methylated A, which we need to select the DRACH.
- **Alternative controls** (`test_neg_unbalanced.fa`). The authors selected controls on both sides of positives for a separate test with roughly two controls per positive. We compared FASTA headers and sequences. All 6,304 records in `test_neg.fa` also occur among the 12,052 alternative controls. Combining the files would duplicate those records. We used the standard set throughout.

</details>

### From 61,661 human windows to 11,216 pairs

```text
                                      Training              Test
Published human windows                49,050             12,611
Share of all windows                   79.5%              20.5%
                                          |                  |
Select eligible DRACH sites               v                  v
  Positive windows                     11,648              2,926
  Candidate control windows            15,457              3,963
                                          |                  |
Find one control per positive             v                  v
  Positives without a control           2,659                699
  Pairs retained                        8,989              2,227
  Windows in those pairs               17,978              4,454
```

## Which DRACH sites and flanks qualified

Zhang and Hamada supplied the four FASTA files below. Our [preparation script](../../src/human/prepare.py#L108-L117) generated [`published_split.tsv`](../../results/human_deepm6aseq/published_split.tsv) by checking each window for at least one DRACH. A window with several DRACHs contributes one count.

| Human FASTA file | At least one DRACH anywhere | No DRACH | All windows |
|---|---:|---:|---:|
| `train_pos.fa` | 23,789 | 743 | 24,532 |
| `train_neg.fa` | 19,761 | 4,757 | 24,518 |
| `test_pos.fa` | 6,118 | 189 | 6,307 |
| `test_neg.fa` | 5,132 | 1,172 | 6,304 |
| **Total** | **54,800** | **6,861** | **61,661** |

- **Positives.** The reported A must be the middle A of the selected DRACH. Its zero-based position appears immediately before `::` in the FASTA header.
- **Controls.** We considered all DRACH occurrences, including overlaps. One eligible occurrence was sufficient.
- **Both.** For the [flank check](../../results/human_deepm6aseq/anchor_qc.tsv), the central A had to lie at offset 22–78, with no unknown base (`N`) in the interval shown below.

```text
                              selected A
                                  |
                                  v
5'   [20 upstream bases]        GGACA        [20 downstream bases]   3'
          -22 to -3            -2 to +2             +3 to +22
```

## Why we used 20 bases on each side

A 10-base flank cannot fit the longest motifs in our [4–12 nt ChIPMunk search](chipmunk_motif_enrichment.md#why-we-searched-for-motifs-4-to-12-bases-long). A 20-base flank accommodates the full range. Longer flanks exclude more sites near window edges.

We later compared how many positives were eligible at four widths **before pairing**. For each positive with DRACH at the reported A, we counted outward to the first `N` or window edge. Both sides had to reach the specified width.

| Bases per side | Training windows (of 19,792) | Test windows (of 5,062) |
|---:|---:|---:|
| 10 | 15,768 (79.7%) | 4,016 (79.3%) |
| **20** | **11,648 (58.9%)** | **2,926 (57.8%)** |
| 30 | 7,592 (38.4%) | 1,890 (37.3%) |
| 40 | 3,425 (17.3%) | 840 (16.6%) |

Increasing the width from 20 to 30 nt would exclude another 1,036 test positives. We tested enrichment only at 20 nt, so these counts cannot establish which width gives the strongest signal.

## How we built each pair

Our [selection procedure](../../src/human/prepare.py) allowed the two windows to come from different genes, cell types or genomic regions.

| Criterion | Requirement |
|---|---|
| DRACH sequence | All five bases must be identical in the positive and control. |
| DRACH position | The central A must be at the same position or up to 5 nt away in the other window. |
| Flanking sequence | Both windows need at least 20 usable bases on each side of the selected DRACH. |
| Reuse | Each control window can be used only once, even if it contains several DRACHs. |

Both candidate controls below are unused and pass the flank check.

```text
             RNA segment          A offset    Decision
Positive     -----GGACA-------       38
Control 1    -------GGACA-----       40       Keep (same word, 2 nt apart)
Control 2    -----GGACU-------       38       Reject (last base differs)
```

<details>
<summary>How we chose among multiple controls</summary>

In the DRACH code, D allows A/G/U, R allows A/G and H allows A/C/U. The FASTA files use T for U. We indexed every eligible control site by its five letters and the offset of its central A.

1. Visit positives in FASTA order and look for identical offsets first.
2. Revisit unpaired positives in separate passes for differences of 1 through 5 nt. At equal distance, try the lower control offset first. For the same sequence and offset, take the last available control in FASTA order.
3. As soon as a control is used, remove all its sites from consideration.

</details>

<details>
<summary>Inspect the real GGACA pair in the test set</summary>

The reported A in `site_9776` lies at offset 38 in GGACA. None of the three DRACHs in its original nearby control was GGACA. Control `site_4384` contained GGACA twice. Offset 10 lacked enough upstream sequence, so we used offset 40 for pair `50289`.

```text
                     5' flank              DRACH   3' flank
Positive  site_9776  UAUCGCUGACUUCAUGGAAU  GGACA   UCCUGUAUAAGCACUGAAAA
Control   site_4384  GAGUCAGACCUGGAGGUGGC  GGACA   GGUGGGCUUGCUGUGUACAC
```

In `anchors.tsv`, `source_pair` preserves the original ID, `pair` links the two rows and `anchor` records the selected A’s offset. The excerpts above align on GGACA for display.

</details>

## Final training and test datasets

Of **11,648 eligible training positives**, 2,659 had no suitable unused control. The remaining **8,989 positives** each contributed one pair, giving 17,978 training windows. The same procedure yielded **2,227 test pairs**.

<details>
<summary>Counts at every selection step</summary>

| Selection step | Training | Test | Total |
|---|---:|---:|---:|
| All positive windows | 24,532 | 6,307 | 30,839 |
| With a DRACH anywhere | 23,789 | 6,118 | 29,907 |
| With a DRACH at the reported A | 19,792 | 5,062 | 24,854 |
| **Eligible positives after the flank check** | **11,648** | **2,926** | **14,574** |
| All candidate control windows | 24,518 | 6,304 | 30,822 |
| With a DRACH anywhere | 19,761 | 5,132 | 24,893 |
| **Eligible controls after the flank check** | **15,457** | **3,963** | **19,420** |
| Eligible positives without a control | 2,659 | 699 | 3,358 |
| Eligible controls left unused | 6,468 | 1,736 | 8,204 |
| **Pairs retained** | **8,989** | **2,227** | **11,216** |
| **Windows in those pairs** | **17,978** | **4,454** | **22,432** |

Training pairs accounted for 80.1% of all pairs and test pairs for 19.9%. We did not reshuffle the pairs or stratify them by tissue or cancer status.

</details>

### How we used the controls

[ChIPMunk](chipmunk_motif_enrichment.md) discovered motifs and estimated its own background using **training positives only**. We then used the **training controls** to estimate background base frequencies for scoring and set each motif’s hit threshold. We tested enrichment by comparing hit rates in the **held-out positives and their paired controls**.

### What do we know about the human cell sources?

The FASTA headers lack cell labels. We [looked up positive test sites in m6A-Atlas](../../src/human/sources.py) by genomic position, strand and the 45-base sequence, assigning at least one source to 1,767 windows.

| Source linked to the positive site | Matched test pairs |
|---|---:|
| A549 lung cancer cells only | 521 |
| CD8+ T cells only | 276 |
| HEK293 embryonic kidney–derived cells only | 544 |
| More than one of these sources | 426 |
| No assignment from these records | 460 |
| **Total** | **2,227** |

The [assignments](../../results/human_deepm6aseq/source_counts.tsv) apply only to positives and cannot support a healthy-versus-cancer comparison. The [pooled enrichment result](../../results/human_deepm6aseq/source_enrichment.tsv) includes multi-source and unassigned pairs.

### Where zebrafish fits

Our [earlier zebrafish analysis](../progress/2026-12-05_zebrafish_flank_distances.md) used the 27,759 *Danio rerio* windows in `data/dr/`. Zhang and Hamada retained sites shared by both biological replicates. The final motif analysis used human data only.

| Zebrafish split | Positives | Candidate controls | All windows | Matched pairs in the earlier analysis |
|---|---:|---:|---:|---:|
| Training | 11,055 | 11,053 | 22,108 | 4,847 |
| Test | 2,826 | 2,825 | 5,651 | 1,243 |

### Inspect the pairs yourself

Follow the [human workflow](../../workflows/human_deepm6aseq/README.md). The [downloader](../../src/human/download.py) checks the archive's SHA-256 digest. The [FASTA converter](../../src/human/fasta.py) preserves the original headers.

After `make reproduce-human`, look in `artifacts/human_deepm6aseq/` for `hs.tsv` (all windows), `published_split.tsv` (DRACH counts), `offset_checks.tsv` (positive-site checks by strand), `anchor_qc.tsv` (window counts by DRACH content and flank availability) and `anchors.tsv` (two rows per matched pair). To inspect the GGACA pair, run this command from the repository root.

```sh
awk -F '\t' 'NR == 1 || $3 == 50289' artifacts/human_deepm6aseq/anchors.tsv
```

Run `make verify-human` to check the generated window and pair tables against the [recorded checksums](../../src/human/verify.py).
