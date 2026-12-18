# How we discovered and tested RNA motifs near DRACH

One downstream motif passed the [original human enrichment test](../../results/human_deepm6aseq/candidates.tsv). Its scoring matrix identified hits in **7.90% of positives and 5.16% of matched controls** (Holm-adjusted *p* = 0.003). [Exact UGGCCA and the broader DDGMMH code](#what-counts-as-a-hit) gave different results.

## 1. Find patterns in training positives

We ran ChIPMunk v8 through ChIPHorde on **8,989 human training positives** from the [matched dataset](deepm6aseq_dataset.md#how-we-built-each-pair), searching the [two 20-base flanks](deepm6aseq_dataset.md#why-we-used-20-bases-on-each-side) separately.

A *k*-mer spans *k* consecutive bases. Each flank has 20 − *k* + 1 possible starts, giving 15 for a six-base word.

```text
Example flank   AUGGCCAGUUACGACUAGCU
Start 1         AUGGCC
Start 2          UGGCCA
Start 3           GGCCAG
                     …
Start 15                      CUAGCU
```

### Why we searched for motifs 4 to 12 bases long

ChIPHorde requires a range for each search. We [specified 4–12 bases](../../src/human/enrichment.py#L40-L42) in all five searches per flank.

- **Lower bound.** Individual RNA-binding domains often contact 3–5 bases ([Dominguez et al., 2018](https://pubmed.ncbi.nlm.nih.gov/29883606/)). Four bases capture short patterns such as the UCAY core recognized by Nova ([Jensen et al., 2000](https://doi.org/10.1073/pnas.090553997)) while excluding shorter words that occur more often by chance.
- **Upper bound.** [Jolma et al. (2020)](https://doi.org/10.1101/gr.258848.119) reported a median RNA-binding model width of 10 bases. A 12-base limit accommodates longer patterns while leaving nine starts per flank.

We did not optimize these bounds. The [ten original candidates](../../results/human_deepm6aseq/candidates.tsv) spanned 4–7 bases. Six reached the lower bound, making shorter motifs worth testing.

### How ChIPMunk found the candidates

1. ChIPMunk initialized random position weight matrices.
2. It repeatedly aligned high-scoring words and updated each matrix from the alignment. A sequence could contribute no match.
3. ChIPHorde masked the sites of each discovered motif before the next search.

The [ranking of six-base words](../../results/human_deepm6aseq/exact_words.tsv) in 190 strong Grad-CAM windows was a separate descriptive analysis.

## 2. Read the matrix

ChIPMunk selected a six-base pattern as its second downstream motif, `ChIPMunk-2`. The [raw output](../../results/human_deepm6aseq/matrices/first/three.txt#L26-L47) uses zero-based numbering (`MOTF|motif # 1`) and T for U.

The [parser](../../src/motifs/chipmunk.py) divided each weighted count by its column total to obtain a **position probability matrix**. For the 3,821 aligned training sequences, the first column gives U a probability of 1,331 / 3,821 = 34.8%.

| Base | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| A | 30.4% | 19.0% | 0% | 48.7% | 39.1% | **51.1%** |
| C | 1.9% | 0.5% | 0% | **51.3%** | **60.4%** | 18.5% |
| G | 32.8% | **41.4%** | **100%** | 0% | 0.3% | 2.6% |
| U | **34.8%** | 39.2% | 0% | 0% | 0.3% | 27.8% |
| Most frequent base | U | G | G | C | C | A |
| Our 95% code | D | D | G | M | M | H |

Reading the most frequent base in each column gives **UGGCCA**. For our [95% code](../../results/human_deepm6aseq/iupac.tsv), we added bases in decreasing frequency until each column reached 95% coverage. In column 1, U, G and A together reached 98.1%, giving D. The [90% rule](../../results/human_deepm6aseq/candidate_codes.tsv) also yielded **DDGMMH** here. ChIPMunk uses a different rule for its `IUPA` field.

## 3. Define the background and score matches

**Discovery.** ChIPMunk estimated its background from the training positives (`auto`, reported as `BACK`).

**Validation.** We estimated each flank’s background from the 8,989 matched training controls without shuffling. We counted 179,780 bases per side and added one count per base type, giving a denominator of 179,784.

| Background | A | C | G | U |
|---|---:|---:|---:|---:|
| ChIPMunk discovery, second 3′ motif | 29.03% | 21.27% | 24.76% | 24.94% |
| Training controls, 5′ | 26.17% | 22.90% | 24.39% | 26.54% |
| Training controls, 3′ | 25.57% | 23.59% | 24.01% | 26.83% |

The 43,169 downstream G bases therefore gave a background frequency of 43,170 / 179,784 ≈ 0.2401. We smoothed the motif probabilities to keep scores finite at zero counts.

Let $P_{i,b}$ be the probability of base $b$ at position $i$, and $q_b$ its frequency in the corresponding control background. The **position weight matrix (PWM)** gives each base a score in bits.

$$
W_{i,b} = \log_2\left(\frac{P_{i,b}+10^{-6}}{(1+4\times10^{-6})q_b}\right)
$$

G at position 3 contributes about $\log_2(1/0.2401) = 2.06$ bits. We sum the weights across the word and keep the best score in the flank.

$$
S(x) = \max_{1\leq j\leq 20-k+1}\sum_{i=1}^{k}W_{i,x_{j+i-1}}
$$

For each candidate, we took the 95th percentile of training controls’ best scores using the higher observed quantile. Scores at the cutoff count as hits, so ties can raise the control hit rate above 5%. This percentile applies to window scores. The 95% used for DDGMMH applies to individual matrix columns.

The [original downstream cutoff](../../results/human_deepm6aseq/first.tsv) was **6.2636 bits** (rounded).

| Exact word | Fits DDGMMH? | Score in bits | Reaches cutoff? |
|---|---|---:|---|
| UGGCCA | Yes | 6.694 | Yes |
| AGGCCA | Yes | 6.566 | Yes |
| UGGACU | Yes | 5.559 | No |

## 4. Test enrichment in held-out pairs

### What counts as a hit?

We scanned the downstream flank in **2,227 human test pairs**, counting each window once per rule.

- **Exact UGGCCA** requires the six consensus letters.
- **Original PWM** accepts 11 of 4,096 words. UUGACA qualified by exactly meeting the cutoff.
- **DDGMMH** allows A/G/U at D, A/C at M and A/C/U at H. The 108 combinations (3 × 3 × 1 × 2 × 2 × 3) include all 11 words accepted by the PWM.

The columns overlap. A window containing UGGCCA counts in all three.

| Measure | Exact UGGCCA | Original PWM | DDGMMH |
|---|---:|---:|---:|
| Accepted six-base words | 1 | **11** | 108 |
| Positive windows with a hit | 20 | **176** | 1,189 |
| Control windows with a hit | 19 | **115** | 949 |
| Positive hit rate | 0.90% | **7.90%** | 53.39% |
| Control hit rate | 0.85% | **5.16%** | 42.61% |
| Difference in percentage points | +0.04 | **+2.74** | +10.78 |
| Relative increase over controls | +5.3% | **+53.0%** | +25.3% |
| Fold enrichment | 1.05× | **1.53×** | 1.25× |
| Two-sided paired *p*, unadjusted | 1.0000 | **0.0003** | 0.0001 |
| Holm-adjusted *p* for the original ten candidates | — | **0.003** | — |

**The original test used the PWM.** We fixed each candidate’s matrix, flank, background and cutoff before testing. The exact-word and DDGMMH comparisons were exploratory follow-ups on the same pairs, so their *p*-values are unadjusted.

Exact UGGCCA showed little difference. DDGMMH gave the largest percentage-point difference, while the PWM gave the largest relative increase.

### How to read the percentages

For the PWM, 100 × (176 − 115) / 2,227 gives **2.74 percentage points**. The rate ratio is 176 / 115 = **1.53×**, a **53.0% relative increase**. We used unrounded counts throughout. The one extra exact UGGCCA hit gives 0.0449 percentage points, displayed as 0.04.

### Where the p-values come from

For each rule, a pair contributed +1 for a positive-only hit, −1 for a control-only hit and 0 otherwise. For the PWM, 2,051 positives and 2,112 controls had no hit.

| Statistic | Question | Original result |
|---|---|---:|
| ChIPMunk `PVAL` | How surprising is the discovery alignment's coverage under the software's background and internal threshold? | 1.0 |
| Paired test | How unusual is the difference in hit counts between positives and matched controls under the null hypothesis? | 0.0003 |
| Holm-adjusted paired test | Does the difference remain significant after accounting for all ten candidates in this search? | 0.003 |

ChIPMunk used an internal threshold of 1.5230. We tested the control-calibrated PWM separately, grouping pairs that shared a sequence or an original sample ID into 1,461 clusters. Under the null, we could swap positive and control labels together within each cluster.

```text
Observed difference in counts       176 − 115 = 61
             ↓
Randomly reverse the sign of each cluster's total
             ↓
Repeat 9,999 times with NumPy seed 42
             ↓
2 randomized totals had magnitude at least 61
```

With 9,999 randomizations, the smallest reportable *p*-value is 0.0001. For the PWM, the two-sided Monte Carlo *p*-value was $(2+1)/(9{,}999+1)=0.0003$. Because this was the smallest p-value among ten candidates, [Holm correction](../../scripts/analyze_motif_followup.py#L44-L48) gave $10\times0.0003=0.003$. Only this candidate passed 0.05 in the original search. Removing four test pairs that shared an exact sequence with training left 2,223 pairs and an [adjusted p-value of 0.004](../../results/human_deepm6aseq/first.tsv).

### How does the number of motifs affect statistical power?

We asked how often the paired test would detect an enriched motif already on the candidate list. In this **retrospective simulation**, the motif occurred in 8% of positive windows and 5% of controls on average. These rates approximate the observed 7.90% and 5.16%.

| Motifs per flank | Total motifs tested | Detections in 10,000 simulations | Power after Holm correction |
|---:|---:|---:|---:|
| **5** | **10** | **8,816** | **88.2%** |
| 10 | 20 | 8,338 | 83.4% |
| 20 | 40 | 7,747 | 77.5% |
| 50 | 100 | 6,907 | 69.1% |

Both five and ten motifs per flank exceeded an illustrative 80% power benchmark. Testing more motifs raised the evidence needed to detect the target. A longer list could also help ChIPMunk find the target in the first place. We did not simulate discovery, so these results cannot establish an optimal list size.

[Full results (TSV)](../../results/human_deepm6aseq/power_summary.tsv) include positive hit rates from 5% to 10%. The 5% row for each list size measures false positives under equal hit rates. The 95% intervals describe simulation error only.

<details>
<summary>Simulation assumptions and reproduction</summary>

We grouped the 2,227 test pairs into the same 1,461 clusters used for the paired test. Within each cluster size, we pooled the observed hit counts from the original downstream PWM with their label-swapped counterparts. We reweighted these outcomes to reach the target rates and sampled whole clusters, keeping the number of clusters of each size fixed.

For each simulated dataset, we calculated the exact two-sided sign-flip probability and sampled the number of exceedances in 9,999 randomizations from a binomial distribution. We reused each simulated target across list sizes and supplied independent null *p*-values for all other candidates on the same 0.0001 grid. Real motifs may be correlated. We applied Holm correction at a family-wise error rate of 5%. The simulation seed was 20261218.

After `make reproduce-human`, run the [simulation](../../src/human/motif_power.py) and [table and figure code](../../src/human/motif_power_comparison.py) from the repository root.

```sh
uv run --locked python -m src.human.motif_power
cmp artifacts/human_deepm6aseq/power/power_summary.tsv results/human_deepm6aseq/power_summary.tsv
```

The command also writes a PNG, a PDF and calibration tables to `artifacts/human_deepm6aseq/power/`.

</details>

## 5. Reproduce the result and interpret its limits

After [setup](../../workflows/human_deepm6aseq/README.md), run these commands from the repository root.

```sh
uv sync --locked
make reproduce-human
make verify-human
```

These commands use the archived [first](../../results/human_deepm6aseq/matrices/first/) and [repeat](../../results/human_deepm6aseq/matrices/repeat/) matrices. Both searches yielded UGGCCA and the same hit totals on the same test pairs. Their cutoffs differed, at 6.2636 and [6.3692 bits](../../results/human_deepm6aseq/repeat.tsv).

<details>
<summary>Reproduce the three counting rules from the matched windows</summary>

In the project environment, run this code from the repository root after `make reproduce-human`. It adds the two exploratory comparisons and prints positive hits, control hits and raw paired *p* for each rule.

```python
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
from src.human.enrichment import log_odds, read_chipmunk, selected_motif

data = pd.read_table(Path("artifacts/human_deepm6aseq/anchors.tsv"))
results = Path("results/human_deepm6aseq")
fit = selected_motif(results / "first.tsv")
motifs, _, _ = read_chipmunk(results / "matrices/first/three.txt")
controls = data.query("split == 'train' and label == 'candidate_negative'")
bases = "".join(r.seq[r.anchor + 3:r.anchor + 23] for r in controls.itertuples())
counts = np.array([bases.count(b) + 1 for b in "ACGT"])
weights = log_odds(dict(motifs)[fit.motif], counts)
accepted = []
for word in product(range(4), repeat=6):
    if weights[np.arange(6), list(word)].sum() >= fit.threshold:
        accepted.append("".join("ACGU"[i] for i in word))

test = data.query("split == 'test'").copy()
test["flank"] = [
    r.seq[r.anchor + 3:r.anchor + 23].replace("T", "U")
    for r in test.itertuples()
]

# Keep pairs sharing a sequence or original ID in the same cluster.
parent = {k: k for k in test.pair.unique()}

def root(k):
    while parent[k] != k:
        parent[k] = parent[parent[k]]
        k = parent[k]
    return k

for key in ("seq", "source_pair"):
    for _, ids in test.groupby(key).pair:
        first = ids.iloc[0]
        for k in ids.iloc[1:]:
            parent[root(k)] = root(first)

rules = {
    "Exact": "UGGCCA",
    "PWM": "|".join(accepted),
    "DDGMMH": "[AGU][AGU]G[AC][AC][ACU]",
}
for name, pattern in rules.items():
    hit = test.flank.str.contains(pattern, regex=True)
    pairs = test.assign(hit=hit).pivot(index="pair", columns="label", values="hit")
    difference = pairs.positive.astype(int) - pairs.candidate_negative.astype(int)
    delta = difference.groupby([root(k) for k in pairs.index]).sum().to_numpy()
    rng = np.random.default_rng(42)
    signs = 2 * rng.integers(0, 2, (9999, len(delta)), dtype=np.int8) - 1
    p = (1 + (abs(signs @ delta) >= abs(delta.sum())).sum()) / 10000
    print(name, pairs.positive.sum(), pairs.candidate_negative.sum(), p)
```

</details>

For a fresh search, run `make discover-human` with Java and inspect `artifacts/human_deepm6aseq-discovery/flank_enrichment.tsv`. ChIPMunk v8 accepts random starting matrices or a file of starting sequences. It exposes no numerical seed. Seed 42 applies to the paired test.

A [third search](../../results/human_deepm6aseq/refit.tsv) on December 17, 2026 used identical training sequences but returned UAGA (418 positive hits versus 322 controls, adjusted *p* = 0.001). UGGCCA was absent, so this run did not retest its matrix. All three runs reused the same test pairs. Holm correction applies within each search.

<details>
<summary>Evidence from the later search</summary>

See the [archived refit matrices](../../results/human_deepm6aseq/matrices/refit/) and [results](../../results/human_deepm6aseq/refit.tsv).

| Flank | Candidate | Consensus | Pairs | Clusters | Cutoff (bits) | Raw *p* | Holm *p* |
|---|---|---|---:|---:|---:|---:|---:|
| 3′ | ChIPMunk-4 | UAGA | 2,227 | 1,461 | 3.010566 | 0.0001 | 0.001 |

The downstream training FASTA had the same SHA-256 digest in all three runs, `effd3b3895e32fbd997703c0a3c30210aca07924295231648bd18183b1d01072`. The later run’s full `flank_enrichment.tsv` digest was `78d7c4979803cbc64547e50aab13c3da3470945cfaf55e2ead24b59cf2bb0aa2`.

</details>

Independent human data would help establish whether the result generalizes. Some DDGMMH words, including UGGACU, contain another DRACH that could contribute to enrichment. These comparisons cannot establish protein binding or a causal effect on methylation.

## Sources

- [DeepM6ASeq dataset and pair construction](deepm6aseq_dataset.md), including a worked example from the human test set.
- [ChIPMunk v8 user guide](https://autosome.org/ChIPMunk/userguide_2020.pdf), including the search algorithm, background, seed options and ChIPHorde masking.
- [Scoring and paired test](../../src/human/enrichment.py), [95% code calculation](../../src/human/iupac.py) and [verification checks](../../src/human/verify.py).
- [Luo et al. (2022), Nature Communications](https://doi.org/10.1038/s41467-022-30209-7). This study provides context for examining downstream RNA sequences. It does not independently validate our specific matrix.
