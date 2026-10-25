# Report

## Abstract

The methylation of mRNA has an important role in regulating gene expression and is known to be associated with cancer.
However, aside from the fact that the writer complex prefers the ambiguous DRACH motif, not much is known about the upstream steps of the methylation process, such as how the recruiter proteins bind to the target RNA region.

Our study aims to identify motifs flanking DRACH sites that contribute the most to the probability of the DRACH site being methylated. We utilized a dataset from m6A-Atlas-2.0, focusing on HeLa cells, and prepared a candidate of negative sample for comparison. We applied various machine learning methods, including one-hot embedding with linear models, random forest classifiers, convolutional neural networks, and pre-trained nucleotide transformers with downstream classifiers.

To ensure that models have enough classification capabilities, we will add RNA secondary structure information as an additional feature to the model. Alternatively, we will also apply motif discovery methods to the positive samples to identify the flanking motifs.

## Introduction

Epigenetic modifications happen on histones and the genome, but modification also happens on transcriptomes such as tRNA, mRNA, and lncRNA. Among those, our focus here is mRNA. m6A on mRNA is one of the most abundant and well-studied RNA modifications in eukaryotic cells, and the system that methylates it is only now being worked out. A protein named RBM15 binds a region enriched in uracil (though no explicit motif has been detected there) and recruits other proteins such as WTAP and ZC3H13, which in turn recruit the writer complex METTL3-METTL14 to methylate the target RNA. This complex generally methylates the adenosine at the center of a motif called DRACH. DRACH is an ambiguous motif: D, for example, can be A, G, or U, and so on, giving eighteen possible patterns in total.

Not every DRACH site is methylated, though. Depending on the reader, methylated DRACH sites can lead to several different outcomes for the mRNA, such as a change in stability or being broken down (a specific reader name, the supporting literature, and a worked example of one such outcome still need to be added here).

One of the most remarkable, but also most notorious, roles of m6A is in proliferating cancer cells. Cancer medicine in general tries to intervene on the METTL3-METTL14 complex, but this might have unexpected, harmful effects on the organism, since m6A is a fundamental modification for normal cells as well. One potential way to get around this problem is to design an antigen that would prevent RBM15 from binding to the target RNA region. Since the actual binding sites of these recruiter proteins (like RBM15) are not well known, revealing the binding motif associated with DRACH sites is a helpful first step toward designing such antigens.

In short, the goal of this study is to identify the motifs flanking DRACH sites that contribute the most to the probability of a DRACH site getting methylated. Potentially, these motifs are the recognition sequences of recruiter proteins such as RBM15.

## Methods

### Data

We use a dataset called m6A-Atlas as our source of positive sites. As the tumor cell line, we chose HeLa, and the number of HeLa sites that include m6A was 2,417. Each sequence has a length of 101 nt, with the DRACH site at its center.

However, since this is just the positive sample, we prepared a candidate of negative sample (DRACH sites absent from the downloaded m6A-Atlas table, with their flanking nucleotides; these are not assay-confirmed unmethylated sites) following the procedure below.

1. For every positive site, we search GRCh38 for DRACH 5-mers that match it on the same Ensembl gene, the same strand, the same GENCODE region class (5' UTR, 3' UTR, exon, or intron), and the exact same DRACH 5-mer.
2. A candidate must also be absent from every record in the downloaded m6A-Atlas table (any cell line or technique, not just HeLa CLIP), and must not already be matched to another positive.
3. Among the remaining candidates, we pick the one nearest in genomic position to the positive; matching is greedy and strictly one-to-one, with no candidate reuse, in sorted positive-site order.
4. We then extract its ±50 nt flanking window the same way as for the positives, giving a 101 nt sequence centered on the candidate DRACH.
5. Positives with no unique region class, a non-DRACH center, or no available matched candidate are excluded from the matched set and logged separately with a reason.

On the current Atlas download, this gave us 1,917 strict one-to-one matched pairs (3,834 rows) out of 2,417 positives, with 500 positives left unmatched and excluded.

### Applying ML methods

The training task is formulated as binary classification of the input nucleotide sequence on the presence or absence of the central m6A modification. So far we have experimented with four combinations of nucleotide sequence representation and predictor:

- (A) one-hot embedding with a linear model
- (B) one-hot embedding with a random forest classifier
- (C) one-hot embedding with a 1D convolutional neural network
- (D) a pre-trained Nucleotide Transformer with frozen weights and a multilayer perceptron downstream classifier

![figure3](../slides/beyond_drach/assets/model_pipeline_diagram.png)

To evaluate the models' performance, we used grouped five-fold cross validation, making sure every split contained a similar distribution of gene, chromosome, and gene-region labels. The pipeline ran in five steps: at each step, one fold was left out as the evaluation fold while training was performed on the remaining four, and after all five steps we averaged the evaluation results across the folds.

In a hypothetical scenario where we retrieve a model that classifies well enough, it could further be used to identify which flanking nucleotide subsequences have the highest impact on the prediction.

1. For the linear model, we could look at the nucleotide positions with the highest coefficients.
2. For the convolutional network, we could look at a gradient class activation map.
3. For the transformer, we could use explainability approaches that rely on its attention weights.

## Preliminary Results

The table below reports the AUROC score of the four models we evaluated.

| Model                                                       |      AUROC | Average precision |
| ------------------------------------------------------------ | ---------: | -----------------: |
| (A) One-hot + logistic regression                            |     0.5645 |             0.5566 |
| (B) One-hot + Random Forest                                  |     0.5678 |         **0.5588** |
| (C) One-hot + convolutional neural network                   |     0.5557 |             0.5411 |
| (D) Nucleotide Transformer (frozen) + token attention MLP    | **0.5734** |             0.5523 |

Model (D) performed relatively better than the others (AUROC = 0.5734), though this is only slightly better than random guessing (AUROC = 0.5) and not good enough to be considered a reliable model. Interestingly, the average precision did not differ much across the models either: (A) 0.5566, (B) 0.5588, (C) 0.5411, (D) 0.5523. To get a sense of how much the flanking nucleotides contribute to the prediction, we visualized the coefficient magnitudes of model (A), shown below.

![figure1](../slides/beyond_drach/assets/positional_coefficients_notebook04.png)
![figure2](../slides/beyond_drach/assets/positional_coefficient_codes.png)

## Preliminary Conclusion and the next step

Our goal is to identify the flanking motifs that contribute the most to the probability of a DRACH site getting methylated. Unless we have a model that classifies well enough, though, it is not possible to identify which flanking nucleotide subsequences have the highest impact on the prediction. So, to improve the model's performance, we are planning to include RNA secondary-structure information as an additional feature. Alternatively, we are also planning to apply motif discovery methods to the positive samples to identify the flanking motifs directly.
