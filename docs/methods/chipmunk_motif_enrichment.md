# How we discovered and tested RNA motifs near DRACH

In the original human analysis, one pattern in the 20 bases after DRACH passed the [held-out test](../../results/human_deepm6aseq/candidates.tsv). We found it in 176 of 2,227 positive windows (7.90%) and 115 of 2,227 matched controls (5.16%). The difference was **2.74 percentage points**. Our paired test gave *p* = 0.003 after correction for ten candidates.

The name **UGGCCA** gives the most frequent base at each position. **DDGMMH** describes which other bases were common. We used a scoring matrix to decide whether an RNA window contained a hit.

## 1. Find patterns in training positives

We used [human DeepM6ASeq pairs matched by DRACH and position](deepm6aseq_dataset.md#how-we-built-each-pair). For each positive window we extracted the 20 bases immediately before DRACH and the 20 bases immediately after it. We searched the two sides separately.

A *k*-mer is a stretch of *k* consecutive bases. A 20-base flank contains 20 − *k* + 1 possible starting positions. For a six-base motif, that gives 15 overlapping words.

```text
Example flank   AUGGCCAGUUACGACUAGCU
Start 1         AUGGCC
Start 2          UGGCCA
Start 3           GGCCAG
                     …
Start 15                      CUAGCU
```

We ran ChIPMunk v8 through ChIPHorde on the **8,989 training positives**, separately for each side. Each search allowed lengths from 4 to 12 bases. The six-base length emerged during discovery.

1. Start with randomly generated position weight matrices. Each matrix describes a possible pattern.
2. Scan the sequences, align high-scoring words and update the matrix from the aligned bases. Repeat the search to find an informative alignment. A sequence can contribute no match.
3. Mask the sites found for that motif and search again until five candidates have been found on that side.

This lets related words contribute to one motif. Ranking all 4,096 exact six-base words in the 190 strong Grad-CAM windows was a [separate, descriptive analysis](../../results/human_deepm6aseq/exact_words.tsv). Those 190 windows played no role in motif discovery.

See the [ChIPMunk user guide](https://autosome.org/ChIPMunk/userguide_2020.pdf) and the [actual command and settings](../../src/human/enrichment.py).

## 2. Read the matrix

The [original downstream output](../../results/human_deepm6aseq/matrices/first/three.txt#L26-L47) labels the second motif `MOTF|motif # 1` because numbering starts at zero. Our tables call it `ChIPMunk-2`. ChIPMunk used 3,821 training sequences in this alignment. Its A, C, G and T rows contain weighted counts, some fractional. T represents U in the RNA.

The [parser](../../src/motifs/chipmunk.py) divides each count by its column total to obtain a **position probability matrix**. For example, the first column has 1,331 U counts out of 3,821, or 34.8%. The third column is entirely G.

| Base | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| A | 30.4% | 19.0% | 0% | 48.7% | 39.1% | **51.1%** |
| C | 1.9% | 0.5% | 0% | **51.3%** | **60.4%** | 18.5% |
| G | 32.8% | **41.4%** | **100%** | 0% | 0.3% | 2.6% |
| U | **34.8%** | 39.2% | 0% | 0% | 0.3% | 27.8% |
| Most frequent base | U | G | G | C | C | A |
| Our 95% code | D | D | G | M | M | H |

For the [95% code](../../results/human_deepm6aseq/iupac.tsv), we retained the most frequent bases in each column until their combined probability reached at least 95%. D allows A, G or U, M allows A or C, and H allows A, C or U. For position 1, U, G and A together account for 98.1%, giving D. We calculated DDGMMH ourselves. The software's own `IUPA` field uses a different rule. The [90% summary in the appendix](../../results/human_deepm6aseq/candidate_codes.tsv) also gives DDGMMH for this motif.

## 3. Define the background and score matches

**During discovery**, ChIPMunk estimated base frequencies automatically from the input to each search (`auto`). Its `BACK` field for the second downstream motif records the frequencies below. No matched control was supplied to ChIPMunk.

**During validation**, we estimated a separate background for each flank from the 8,989 matched training controls. We counted all 8,989 × 20 = 179,780 bases per side, added one count to each base and divided by 179,784. The controls were published RNA windows. We did not generate shuffled sequences.

| Background | A | C | G | U |
|---|---:|---:|---:|---:|
| ChIPMunk discovery, second 3′ motif | 29.03% | 21.27% | 24.76% | 24.94% |
| Training controls, 5′ | 26.17% | 22.90% | 24.39% | 26.54% |
| Training controls, 3′ | 25.57% | 23.59% | 24.01% | 26.83% |

For example, the downstream controls contained 43,169 G bases. The background probability of G was therefore 43,170 / 179,784 ≈ 0.2401. We added a small value to each motif probability and normalized each column again so that zero counts would give finite scores.

Let $P_{i,b}$ be the probability of base $b$ at position $i$, and $q_b$ its frequency in the corresponding control background. The **position weight matrix** gives each base a score in bits.

$$
W_{i,b} = \log_2\left(\frac{P_{i,b}+10^{-6}}{(1+4\times10^{-6})q_b}\right)
$$

G at position 3 contributes about $\log_2(1/0.2401) = 2.06$ bits. We sum the weights across the word and keep the best score in the flank.

$$
S(x) = \max_{1\leq j\leq 20-k+1}\sum_{i=1}^{k}W_{i,x_{j+i-1}}
$$

For each candidate we set the cutoff to the 95th percentile of these best scores in training controls, using the higher observed quantile. A window counted once if its best score reached or exceeded that cutoff. Ties can put more than 5% of controls above or at the cutoff. The 95% used here describes a distribution of scores across windows. The separate 95% rule for DDGMMH describes base frequencies within each column.

The [first downstream UGGCCA matrix](../../results/human_deepm6aseq/first.tsv) had a cutoff of **6.2636 bits**. These examples show why the letters alone cannot determine a hit.

| Exact word | Fits DDGMMH? | Score in bits | Reaches cutoff? |
|---|---|---:|---|
| UGGCCA | Yes | 6.694 | Yes |
| AGGCCA | Yes | 6.566 | Yes |
| UGGACU | Yes | 5.559 | No |

## 4. Test enrichment in held-out pairs

We fixed each matrix, flank, background and cutoff before scoring the 2,227 test pairs.

| Original downstream result | Hit | No hit | Total | Hit rate |
|---|---:|---:|---:|---:|
| m6A-positive | 176 | 2,051 | 2,227 | 7.90% |
| Matched control | 115 | 2,112 | 2,227 | 5.16% |

Each pair contributed +1 if only the positive had a hit, −1 if only the control did, and 0 if both or neither did. The sum was 61. Dividing by 2,227 gives a difference of 2.74 percentage points.

### Where the p-values come from

| Statistic | Question | Original result |
|---|---|---:|
| ChIPMunk `PVAL` | How surprising is the discovery alignment's coverage under the software's background and internal threshold? | 1.0 |
| Paired test | How unusual is the difference in hit counts between positives and matched controls under the null hypothesis? | 0.0003 |
| Holm-adjusted paired test | Does the difference remain significant after accounting for all ten candidates in this search? | 0.003 |

ChIPMunk's own threshold was 1.5230 on its internal scale. Its internal test gave no evidence of significance under that model. We rebuilt the weights from the counts and calibrated a separate threshold using controls. Reporting 0.003 as a ChIPMunk p-value would be incorrect.

To allow for related pairs, we linked pairs sharing an identical sequence or an original sample ID. This gave 1,461 clusters. Under the null hypothesis, we treated exchanging positive and control labels together within each cluster as equally likely as retaining them.

```text
Observed difference in counts       176 − 115 = 61
             ↓
Randomly reverse the sign of each cluster's total
             ↓
Repeat 9,999 times with NumPy seed 42
             ↓
2 randomized totals had magnitude at least 61
```

The two-sided Monte Carlo p-value was $(2+1)/(9{,}999+1)=0.0003$. Because this was the smallest p-value among ten candidates, [Holm correction](../../scripts/analyze_motif_followup.py#L44-L48) gave $10\times0.0003=0.003$. Only this candidate passed 0.05 in the original search. Removing four test pairs that shared an exact sequence with training left 2,223 pairs and an [adjusted p-value of 0.004](../../results/human_deepm6aseq/first.tsv).

## 5. Reproduce the result and interpret its limits

From the repository root, follow the [setup instructions](../../workflows/human_deepm6aseq/README.md) and run the following commands.

```sh
uv sync --locked
make reproduce-human
make verify-human
```

These commands use the archived [first](../../results/human_deepm6aseq/matrices/first/) and [repeat](../../results/human_deepm6aseq/matrices/repeat/) matrices. Both searches yielded UGGCCA and the same hit totals on the same test pairs. Their cutoffs differed, at 6.2636 and [6.3692 bits](../../results/human_deepm6aseq/repeat.tsv).

To run discovery again, use `make discover-human` with Java available. Inspect `artifacts/human_deepm6aseq-discovery/flank_enrichment.tsv`. The ChIPMunk v8 command accepts random starting matrices or a file of starting sequences. It exposes no numerical random seed. The fixed seed of 42 applies to our paired test.

A [later search](../../results/human_deepm6aseq/refit.tsv) on December 17, 2026 used identical downstream training sequences and returned UAGA as the significant downstream candidate (418 positive and 322 control hits, adjusted *p* = 0.001). UGGCCA was absent from its candidate list, so it did not retest the original matrix. All three searches reused the same test set. Holm correction covers the ten candidates within each search. It does not account for repeated searches.

<details>
<summary>Evidence from the later search</summary>

The [archived refit matrices](../../results/human_deepm6aseq/matrices/refit/) and [results](../../results/human_deepm6aseq/refit.tsv) preserve this separate run. Running discovery again may yield different candidates.

| Flank | Candidate | Consensus | Pairs | Clusters | Cutoff (bits) | Raw *p* | Holm *p* |
|---|---|---|---:|---:|---:|---:|---:|
| 3′ | ChIPMunk-4 | UAGA | 2,227 | 1,461 | 3.010566 | 0.0001 | 0.001 |

The downstream training FASTA had the same SHA-256 digest in all three runs, `effd3b3895e32fbd997703c0a3c30210aca07924295231648bd18183b1d01072`. The later run’s full `flank_enrichment.tsv` digest was `78d7c4979803cbc64547e50aab13c3da3470945cfaf55e2ead24b59cf2bb0aa2`.

</details>

The original matrix detected a downstream pattern more often in positive human RNA windows than in matched controls. The precise motif recovered by a fresh search varied. Independent human data would help establish whether the association generalizes. A useful next test is to account for additional DRACH sites, since some DDGMMH words, such as UGGACU, contain a DRACH themselves. Our analysis cannot establish that a protein binds the motif or changes methylation at the selected A.

## Sources

- [DeepM6ASeq dataset and pair construction](deepm6aseq_dataset.md), including a worked example from the human test set.
- [ChIPMunk v8 user guide](https://autosome.org/ChIPMunk/userguide_2020.pdf), including the search algorithm, background, seed options and ChIPHorde masking.
- [Scoring and paired test](../../src/human/enrichment.py), [95% code calculation](../../src/human/iupac.py) and [verification checks](../../src/human/verify.py).
- [Luo et al. (2022), Nature Communications](https://doi.org/10.1038/s41467-022-30209-7). This study provides context for examining downstream RNA sequences. It does not independently validate our specific matrix.
