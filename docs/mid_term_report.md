# Report

## Abstract

The methylation of mRNA has really important roles on regulating gene expression and is known to be associated with cancer.
However, except the fact that the writer complex has the motif preference with ambiguity DRACH, not much is known about the upstream behaviors of the methylation process, such as how the recruiter proteins bind to the target RNA region.

Our study aims to identify motifs flanking DRACH sites that contribute the most to the probability of the DRACH site being methylated. We utilized a dataset from m6A-Atlas-2.0, focusing on HeLa cells, and prepared a candidate-negative sample for comparison. We applied various machine learning methods, including one-hot embedding with linear models, random forest classifiers, convolutional neural networks, and pre-trained nucleotide transformers with downstream classifiers.

To ensure that models have enough classification capabilities, we will add RNA secondary structure information as an additional feature to the model. Alternatively, we will also apply motif-discovery methods to the positive samples to identify the flanking motifs.

## Introduction

- Epigenetics VS Epitranscripmics
  - As epigenetic modifications happen on histon and genome, Modification also happens on Transcritomes such as tRNA, mRNA and lncRNA.
  - Among those, mRNA
- m6A on mRNA is one of the most abundant and well-studied RNA modifications in eukaryotic cells.
- Recently the system to methylate rna is being studied.
  - A protein named RBM15 protein binds Uracil-rich region (Though there are no explicitly detected motifs) and recruit other protein complex such as WTAP, ZC3H13, consequently recruit a writer complex: METTL3-METTL14 complex to methylate the target RNA.
- This complex generally methylates the Adenosine at the center of motif called DRACH.
  - DRACH is an ambiguous motif, where D = A, G, or U and ....
  - In total 18 patterns.
- Not every DRACH site is methylated.
- Methylated DRACH sites lead multiple scenario of mRNA, such as regulating RNA stability, and being broken down, depending on the Reader.
  - Add literature...
  - with the name of some specific reader
    - One reader can cause phenomenonY....
- One of the remarkable but notorious role of m6A is proliferating of cancer cells.
- Cancer medicine in general, tries to intervene METTL3-METTL14 complex.
  - However, it might cause unexpected and causal impact on organism, because m6A is a fundamental modification for normal cells as well.
  - Potentially, one of the way to solve this problem is to design an antigen that would prevent RBM15 from binding to the target RNA region.
  - Since the actual binding sites of these recruiter (like RBM15) are not well-known, revealing the associated binding motif near DRACH sites is the helpful first step to design these antigens.
- In short the goal of this study is identifying motifs flanking DRACH sites that contribute the most to the probability of the DRACH site to get methylated. - Potentially, these motifs are considered to be the recognition sequence of recruiter proteins such as RBM15
-

## Methods

### Data

- There is a dataset named m6A-Atlas.
- As a tumor cell, we chose HeLa.
- the number of sites that include m6A was 2,417.
- Each sequence has 101 nt length, with the DRACH site in the center.
- However, since this is just the positive sample, we prepared a candidate-negative sample (DRACH sites absent from the downloaded m6A-Atlas table, with their flanking nucleotides — not assay-confirmed unmethylated) following the procedure below:
  - For every positive site, search GRCh38 for DRACH 5-mers that match it on: same Ensembl gene, same strand, same GENCODE region class (5' UTR, 3' UTR, exon, or intron), and the exact same DRACH 5-mer.
  - A candidate must also be absent from every record in the downloaded m6A-Atlas table (any cell line/technique, not just HeLa CLIP), and not already matched to another positive.
  - Among the remaining candidates, pick the one nearest in genomic position to the positive. Matching is greedy and strictly one-to-one (no candidate reuse), in sorted positive-site order.
  - Extract its ±50 nt flanking window the same way as for positives, giving a 101 nt sequence centered on the candidate DRACH.
  - Positives with no unique region class, a non-DRACH center, or no available matched candidate are excluded from the matched set and logged separately with a reason.
  - On the current Atlas download: 2,417 positives → 1,917 strict one-to-one matched pairs (3,834 rows), 500 positives unmatched and excluded.
  - Implementation: `src/extract_candidate_negatives.py`; design rationale and the labeling caveat: `docs/project_roadmap.md` (Q3, Q6 step 2).

### Applying ML methods

- The training task is formulated as binary classification of the input nucleotide sequence on either presence or absence of the central m6A modification
- So far we have experimented with the following combinations of nucleotide sequence representation and predictor:
  - (A) One-hot embedding + linear model
  - (B) One-hot embedding + random forest classifier
  - (C) One-hot embedding + 1D Convolution Neural Network
  - (D) Pre-trained Nucleotide Transformer with frozen weights + Multilayer Perceptron downstream classifier
- In order to perform evaluation of the models' performance, group 5-fold cross validation was utilized
  - Every split was ensured to contain similar distribution of gene, chromosome and gene region labels
  - Pipeline was executed in 5 steps. At each step one of the folds is left out as the evaluation fold, while training is performed on the remaining 4
  - After all the steps are performed, evaluation results across the 5 steps are averaged
- In a hypothetical scenario of retrieving a model, that performs classification on high enough level, it could further be utilized for identification of the flanking nucleotide sub-sequences that have the highest impact on prediction result
  - For linear model, nucleotide positions with highest coefficients could be considered
  - For convolution network, gradient class activation map could be considered
  - For transformer, attention-based transformer explainability approaches could be considered

## Preliminary Results

- We evaluated four models by AUROC score the table below.

| Model                                                     |    AUROC ↑ | Average precision ↑ |
| --------------------------------------------------------- | ---------: | ------------------: |
| (A) One-hot + logistic regression                         |     0.5645 |              0.5566 |
| (B) One-hot + Random Forest                               |     0.5678 |          **0.5588** |
| (C) One-hot + convolutional neural network                |     0.5557 |              0.5411 |
| (D) Nucleotide Transformer (frozen) + token attention MLP | **0.5734** |              0.5523 |

- Although The model (D) showed relatively better performance than the others (AUROC = 0.5734), it is slightly better than random guessing (AUROC = 0.5), which is not enough to be considered as a reliable model.
- Interestingly, the average precision did not show much difference between those models, (A) 0.5566, (B) 0.5588, (C) 0.5411, (D) 0.5523.
- In order to know the contributions of the flanking nucleotides to the prediction, we tried to visualize the coefficients magnitudes of model (A) as shown below.

![figure1](../slides/beyond_drach/assets/positional_coefficients_notebook04.png)
![figure2](../slides/beyond_drach/assets/positional_coefficient_codes.png)

## Preliminary Conclusion and the next step

- Our goal itself is to identify the flanking motifs that contribute the most to the probability of the DRACH site to get methylated.
- Unless we have a model that performs classification on high enough level, it is not possible to identify the flanking nucleotide sub-sequences that have the highest impact on prediction result.
- Therefore, in order to improve the performance of the model, we are planning to include RNA-secondary structure information as an additional feature to the model.
- Alternatively, we are also planning to applying Motif-Discovery methods to the positive samples to identify the flanking motifs.
