# Analysis Q&A — 2026-10-01

This note helps a teammate catch up with the current implementation and provisional results. It describes the corrected 1,917-pair dataset and the saved runs available on 2026-10-01. Results may change when the dataset, representation, model, or validation target changes.

## What data are we modelling?

The source contains 2,417 Atlas-supported HeLa m6A-CLIP sites. Strict one-to-one matching produced 1,917 positive/candidate-negative pairs, or 3,834 modelling rows; 500 positives remain unmatched.

A candidate negative is a genomic DRACH site absent from every record in the downloaded m6A-Atlas table. It is not an assay-confirmed unmethylated site. Within each pair, the two sites share Ensembl gene, strand, unique GENCODE region class, and exact DRACH 5-mer. The closest currently available candidate is selected without reuse.

The 101-nt windows are contiguous GRCh38 genomic windows oriented to the annotated strand. Atlas `U` is converted to `T`, and every model input uses `A/C/G/T`. These windows do not reconstruct mature transcripts across splice junctions.

## How are folds constructed?

We report two five-fold strategies:

- Ordinary `StratifiedKFold` balances only the positive/candidate-negative label. Genes and members of matched pairs may cross a train/validation boundary.
- `StratifiedGroupKFold` balances the label approximately and groups by Ensembl `gene_id`. Every gene and its matched pairs remain in one fold. The saved grouped folds contain zero shared genes and zero separated pairs at every boundary.

The splitter does not force equal numbers of genes or explicitly stratify region, strand, chromosome, or DRACH 5-mer. Those variables are post-split balance diagnostics. Gene grouping and sequence-similarity grouping address different dependencies; highly similar sequences and overlapping genomic windows across different genes have not yet been assessed.

## What representations have been tested?

One-hot encoding produces a `3,834 × 101 × 4` tensor, flattened to `3,834 × 404` for classical models. The channel order is `A, C, G, T`, and round-trip decoding recovers the original sequences.

The pinned Nucleotide Transformer v2 50M tokenizer converts each 101-nt sequence into 22 attended tokens: one `<cls>` token, sixteen non-overlapping 6-mers, and five remaining single-base tokens. The complete frozen encoder produces a `22 × 512` contextual representation per sequence. The masked-language-model logits are computed by `AutoModelForMaskedLM` but discarded; downstream analyses use the final encoder hidden state.

The mean-pooled baseline averages the 22 encoder vectors to one 512-dimensional vector. Notebook 03 applies PCA to this pooled encoder matrix only for visualization. The token-aware model retains `22 × 512`, projects tokens from 512 to 128 dimensions, applies learned positional information and attention pooling, then classifies through a `128 → 64 → 1` MLP. Transformer parameters remain frozen.

## What validation metrics mean

- Pooled out-of-fold AUROC ranks all held-out predictions after combining the folds; 0.5 represents random ranking.
- Mean-fold AUROC calculates AUROC in each fold and averages the five values.
- Average precision summarizes the precision-recall ranking; positive prevalence is its simple reference level.
- Accuracy is the fraction correct at threshold 0.5. Balanced accuracy averages positive sensitivity and negative specificity.
- Log loss and Brier score evaluate probability quality; lower values are better.

## What are the current results?

Pooled out-of-fold AUROC:

| Model | Ordinary folds | Gene-grouped folds |
|---|---:|---:|
| One-hot logistic regression | 0.5461 | 0.5645 |
| One-hot Random Forest | **0.5535** | 0.5678 |
| One-hot CNN | 0.5444 | 0.5557 |
| Mean-pooled NT + logistic | 0.5371 | 0.5504 |
| NT token-attention MLP | 0.5501 | **0.5734** |

The Random Forest has the highest ordinary-fold AUROC. The token-attention MLP has the highest gene-grouped AUROC by 0.0056, but its gene-grouped average precision is lower than the Random Forest's. These differences are small and depend on the split and metric, so the current results do not establish a clear best model or reliable classification.

Masking the central DRACH positions in the one-hot logistic baseline changed AUROC only slightly. This suggests that the matched central 5-mer is not the main source of that baseline's ranking signal.

## What did the memorization diagnostic establish?

The diagnostic trained the transformer token-attention MLP on the same 128 selected rows that it evaluated. With its diagnostic settings, it reached AUROC 0.9968 and accuracy 0.9531 after 15 epochs, and an identical rerun reproduced the saved files.

This establishes that the attention-MLP architecture can fit that small subset under those settings. It does not test the one-hot CNN, prove that the main attention-MLP run is optimally trained, or determine why held-out performance remains modest.

## What conclusions are currently justified?

The tested models show modest discrimination on this matched dataset. The results do not establish that local sequence lacks biological signal. Candidate-label uncertainty, the number of independent genes, contiguous genomic rather than spliced transcript context, missing structure or cellular features, and representation or optimization choices remain possible explanations.

Exact duplicate sequences across fold boundaries were checked and absent. Highly similar sequences, overlapping windows, and homology across genes remain unassessed. Repeated executions demonstrate byte-identical outputs in the current environment, not across every operating system or dependency version.

## Where are the executable details?

- `notebooks/02_dataset_and_split_qc.ipynb`: manifest integrity, fold coverage, category balance, and observed cross-boundary dependencies.
- `notebooks/03_embedding_qc.ipynb`: one-hot correctness and frozen-transformer embedding QC.
- `notebooks/04_baseline_model_comparison.ipynb`: metric verification, calibration, fold variation, architecture, and model comparison.
- `src/experiments/run_embedding_attention_mlp.py`: token-attention MLP implementation.
- `src/experiments/check_token_head_memorization.py`: bounded memorization diagnostic.

The next proposed diagnostic is a learning curve using increasing fractions of training genes. It can show whether performance is still rising with more training data, but a plateau alone cannot distinguish label noise, missing inputs, and model limitations.
