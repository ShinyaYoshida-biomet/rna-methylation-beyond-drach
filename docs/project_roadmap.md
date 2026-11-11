# Roadmap of CBIO7102: Aleksandr and Shinya

## Q1. Who are the members of your team?

- Aleksandr Matsun
- Shinya Yoshida

## Q2. What is the topic of your project and why did you choose it?

Our topic is finding complex sequence grammar for RNA methylation around the DRACH motif.
DRACH is the consensus motif for m6A methylation, but only a subset of transcriptomic DRACH sites are reported as methylated. The motif alone is therefore insufficient to explain site selection, and additional sequence context may be involved.
Finding patterns that distinguish Atlas-supported sites from carefully matched candidate controls may help us investigate RNA-modification mechanisms relevant to cancer biology.
RNA methylation was a shared interest of both teammates before starting this project.

## Q3. What is the data that you are planning to use for this project?

- For positive sequences: [m6A-Atlas](https://rnamd.org/m6a/), specifically exclusive HeLa m6A-CLIP-seq records. We treat these as Atlas-supported positive calls rather than direct measurements of methylation stoichiometry.
- For candidate-negative sequences: genomic DRACH sites from GRCh38 that are absent from every record in the downloaded m6A-Atlas table. These are candidate controls, not assay-confirmed unmethylated sites.

The current preparation contains 2,417 positive sites. Exact one-to-one matching found 1,917 positive/candidate-negative pairs (3,834 comparison rows), while 500 positives remain unmatched and are excluded from the matched comparison.

## Q4. What is the research question you would like to answer with this dataset?

Which surrounding nucleotide patterns within ±50 nucleotides best distinguish Atlas-supported HeLa m6A-CLIP sites from strictly matched candidate-negative DRACH sites?

## Q5. What are the specific types of analysis that you want to perform in order to answer your research question?

We compute contextual embeddings from the flanking sequences of mRNA DRACH motifs to predict site specific m6A methylation states. After we obtain the weights or coefficients of each base position, we visualize positional contributions and decode the functional sub-sequences governing m6A methylated states. We then validate those highlighted sub-sequences with motif enrichment analysis and check whether they match known RBP (RNA Binding Protein) motifs.

## Q6. What are the specific steps that you anticipate you will have to do in order to conduct your analysis?

1. Download the m6A-Atlas hg38 table and select exclusive HeLa m6A-CLIP-seq records as positive calls.
2. Candidate-negative samples are generated from GRCh38. Positive and candidate sites are assigned a unique region class from the same GENCODE annotation. For every positive, we search for the closest currently available DRACH site with the same Ensembl gene, strand, genomic region class, and exact DRACH 5-mer. A candidate must be absent from every downloaded m6A-Atlas record and must not already be assigned to another positive. Matching is greedy in sorted positive-site order and guarantees unique controls, but does not claim a globally optimal assignment across all pairs.
3. As our initial exploratory baseline, use scikit-learn's `StratifiedKFold` to preserve the positive/candidate-negative label ratio. Measure gene and sequence overlap and compare the result with gene-grouped validation. This first comparison is now complete, but a splitter running successfully does not establish that its estimate is free from leakage.
4. Train / Evaluate those models
   4-1. One-hot embedding + Logistic Regression
   4-2. One-hot embedding + Random Forest
   4-3. One-hot sequence + compact 1D CNN classifier
   4-4. DNA transformer (e.g. DNABERT, Nucleotide Transformer) based embedding + MLP Classifier
5. Visualize contribution scores (like the value of coefficients of regression result or Grad-CAM like scores) for each surrounding site of DRACH
6. Execute motif enrichment analysis and try to find if there are specific K-mers in these highlighted regions
7. Try to find a RBP that can bind enriched K-mers.

## Q7. How will we split the samples for validation?

### Current baseline decision

We will begin with `StratifiedKFold`, stratifying on the binary class label:

- positive: an exclusive HeLa m6A-CLIP-seq record in m6A-Atlas;
- candidate negative: a matched DRACH site absent from every record in the downloaded m6A-Atlas table, but not experimentally confirmed to be unmethylated.

This gives every fold approximately the same positive/candidate-negative ratio and provides a simple, reproducible exploratory baseline. It does not guarantee that sites from the same gene, or highly similar sequences from different genes, remain in one fold. We will treat its scores as preliminary. The initial diagnostics measure Ensembl-gene overlap and exact duplicate sequences across each boundary; highly similar sequences, overlapping windows, and homology require a separate later analysis.

The matched table contains additional categories that should be summarized for every fold:

- chromosome;
- strand;
- genomic region class: 5′ UTR, exon, intron, or 3′ UTR;
- exact DRACH 5-mer;
- Ensembl gene ID.

These variables should first be used as balance and leakage diagnostics rather than concatenated indiscriminately into one stratification label. Combining all categories can create sparse strata that are difficult or impossible to distribute across all folds.

`pair_id` is not a biological stratification category. It records which candidate negative was matched to each positive and is retained for traceability, paired analyses, and integrity checks.

### Why check whether matched pairs are separated?

We check pair separation because the two members of a pair deliberately share biological context: Ensembl gene, chromosome, strand, genomic region class, and exact DRACH 5-mer. They are also often close in genomic position. If one member is used for training and the other for validation, the validation observation is less independent of the training data. This can encourage an apparently strong result that depends on familiar genes, locations, or local sequence context rather than a transferable methylation grammar.

The opposite labels prevent a model from assigning both members correctly by memorizing only their pair identity. Nevertheless, their shared context still creates statistical dependence across the training/validation boundary, so pair separation should be measured and reported for the exploratory `StratifiedKFold` baseline.

The available strategies test different dependencies:

```text
StratifiedKFold
└── balances positive and candidate-negative labels
    but may separate matched pairs and genes

Group by pair_id
└── keeps both members of each pair in one fold
    but may split different pairs from the same gene

StratifiedGroupKFold grouped by gene_id
└── keeps each gene and its matched pairs in one fold
    but similar sequences from different genes may still cross folds

Group by sequence-similarity cluster
└── separates identical or highly similar sequences
    and tests transfer beyond familiar sequence contexts
```

For our first analysis, pair separation is a diagnostic for the agreed `StratifiedKFold` baseline. The completed gene-grouped comparison tests generalization beyond familiar genes; if needed, future sequence-clustered validation can test generalization beyond highly similar sequence contexts.

### Potential alternative strategies

1. **`StratifiedGroupKFold` grouped by Ensembl gene ID — preferred leakage-safe strategy.**

   Use the binary label for stratification and `gene_id` as the grouping variable. All sites from one gene remain in the same fold. Because both rows in a matched pair share the same gene, this also keeps each positive and its candidate negative together. This is currently the most appropriate alternative if ordinary `StratifiedKFold` gives optimistic or unstable results.

2. **Pair-aware grouped splitting.**

   Use `pair_id` as the grouping variable so that the positive and candidate-negative rows of one pair are assigned together—both to training or both to validation. The two members should not be separated across training and validation because their gene, strand, region class, and exact DRACH 5-mer are intentionally matched. Grouping only by `pair_id`, however, can still place different pairs from the same gene in different folds, so it is weaker protection against biological leakage than grouping by `gene_id`.

3. **Leave-one-category-out validation.**

   Hold out one biologically meaningful category at a time—for example one chromosome, region class, or exact DRACH 5-mer—and train on all remaining categories. This asks whether the learned sequence rule generalizes to a category not represented during training. It is a stricter distribution-shift test rather than a replacement for the primary cross-validation score. Each experiment must report the held-out sample count and class balance; very small held-out categories may give unreliable estimates.

### Criteria for replacing or supplementing the baseline

We will replace or supplement ordinary `StratifiedKFold` when one or more of the following occurs:

- the same Ensembl genes occur frequently in both training and validation;
- performance drops substantially under gene-grouped validation;
- fold distributions of chromosome, strand, region, or DRACH 5-mer are strongly imbalanced;
- results vary substantially across folds or random seeds;
- the interpretation appears to depend on gene-specific sequence identity instead of a transferable methylation grammar.

For fair model comparison, all candidate models must use the same saved fold assignments, evaluation metrics, and random seeds. Scaling, PCA, feature selection, learned embeddings, and other data-fitted transformations must be fitted using training data only and then applied to held-out data. A scikit-learn `Pipeline` should be used where applicable.

### Current validation checkpoint

The initial one-hot logistic-regression gate is complete. We compared the full 101-nt encoding with an encoding that masks the central five DRACH positions, using both ordinary five-fold `StratifiedKFold` and five-fold `StratifiedGroupKFold` grouped by `gene_id`.

| Encoding | Validation | Out-of-fold AUROC | Average precision |
|---|---|---:|---:|
| Full sequence | StratifiedKFold | 0.5461 | 0.5405 |
| Full sequence | Gene-grouped | 0.5645 | 0.5566 |
| Central DRACH masked | StratifiedKFold | 0.5502 | 0.5444 |
| Central DRACH masked | Gene-grouped | 0.5647 | 0.5565 |

The gene-grouped folds contain no observed matched-pair or gene overlap between training and validation. Performance does not collapse under this stronger split, and masking the central motif has negligible effect. Therefore, the current model shows only a slight improvement over chance and does not appear to obtain that improvement merely from the central DRACH identity. This does not rule out leakage through highly similar sequences across different genes; sequence-similarity clustering remains a possible stricter check.

The ordinary `StratifiedKFold` run remains the exploratory reference baseline, as agreed. The gene-grouped results are reported alongside it as the more biologically conservative estimate; neither result justifies a strong biological claim. Detailed figures and fold diagnostics are kept in `notebooks/04_baseline_model_comparison.ipynb` rather than duplicated here.

### Current nonlinear-baseline checkpoint

A fixed Random Forest has now been evaluated on the same full one-hot representation and exactly the same fold assignments. Before inspecting results, its settings were fixed at 500 trees, minimum leaf size 5, square-root feature sampling, balanced class weights, and seed 42. It uses single-process fitting because the reproducibility guard detected byte-level prediction differences during parallel fitting.

| Model | Validation | Out-of-fold AUROC | Average precision |
|---|---|---:|---:|
| Logistic regression | StratifiedKFold | 0.5461 | 0.5405 |
| Random Forest | StratifiedKFold | 0.5535 | 0.5385 |
| 1D CNN | StratifiedKFold | 0.5444 | 0.5309 |
| Logistic regression | Gene-grouped | 0.5645 | 0.5566 |
| Random Forest | Gene-grouped | 0.5678 | 0.5588 |
| 1D CNN | Gene-grouped | 0.5557 | 0.5411 |

The Random Forest improves pooled out-of-fold AUROC by 0.0074 under ordinary folds and 0.0033 under gene-grouped folds. The gains are small, and an AUROC of 0.568 remains weak. We will not tune hyperparameters against these same outer-fold results. Any later tuning must separate model selection from performance estimation as described below.

The first compact 1D CNN is also complete. Its architecture and optimization settings were fixed in advance, and each outer fold uses a gene-grouped inner split for early stopping so that the outer validation samples never select the checkpoint. Under gene grouping, its pooled AUROC is 0.5557 and its mean fold AUROC is 0.5694; the corresponding Random Forest values are 0.5678 and 0.5673. The ranking changes with aggregation and the differences are small, so neither model is a clear winner.

### Current pretrained-embedding checkpoint

Roadmap step 4-4 has begun with the 50M-parameter Nucleotide Transformer v2 multi-species checkpoint. The exact checkpoint revision is pinned, the encoder remains frozen, and its official 6-mer tokenizer converts each 101-nt sequence to 22 attended tokens. Attention-mask mean pooling produces one 512-dimensional vector per sequence. Embeddings are label-independent and cached locally with dataset, generator, package, model-revision, and content hashes.

| Representation and head | Validation | Out-of-fold AUROC | Average precision |
|---|---|---:|---:|
| Frozen NT-v2-50M + logistic | StratifiedKFold | 0.5371 | 0.5241 |
| Frozen NT-v2-50M + logistic | Gene-grouped | 0.5504 | 0.5369 |
| Frozen NT-v2-50M + attention MLP | StratifiedKFold | 0.5501 | 0.5369 |
| Frozen NT-v2-50M + attention MLP | Gene-grouped | 0.5734 | 0.5523 |

The transformer comparisons use exactly the same outer-fold assignments as the earlier models. Mean-pooled frozen embeddings with a linear head do not improve the one-hot baselines. Retaining token-level information raises gene-grouped pooled AUROC 0.0056 above the Random Forest, but lowers average precision and does not win under ordinary folds. This is preliminary evidence for a position-aware head, not a basis for tuning against the outer folds.

## Q8. How will we organize and reproduce experiments?

We will use Python modules for reusable computation and notebooks for explanation, quality control, visualization, and interpretation. A notebook may demonstrate or launch a procedure, but the authoritative data preparation, splitting, embedding, training, evaluation, and inference logic should be callable from Python modules.

The planned notebook sequence is:

1. `01_positive_negative_genome_browser.ipynb` — matched-site construction and genomic inspection;
2. `02_dataset_and_split_qc.ipynb` — dataset integrity, fold balance, and cross-boundary dependence;
3. `03_embedding_qc.ipynb` — encoding correctness and feature-level quality control;
4. `04_baseline_model_comparison.ipynb` — out-of-fold performance, calibration, and baseline comparison;
5. `05_hyperparameter_analysis.ipynb` — tuning results produced without using outer evaluation folds;
6. `06_sequence_interpretation.ipynb` — motif interpretation from saved STREME outputs; existing coefficient views remain in notebook 04;
7. `07_external_tissue_validation.ipynb` — transfer and independent external evaluation.

Notebooks 02 onward read explicit saved run artifacts and do not silently retrain models. Executed notebooks may embed aggregate tables and static figures for GitHub, while complete predictions, sequences, and fitted checkpoints remain local.

The RNA-structure experiment adds supplementary notebooks `03b_rna_structure_qc.ipynb`
and `04b_sequence_structure_comparison.ipynb`. A dedicated Pixi environment generates
101 x 101 RNAfold ensemble pairing matrices from the existing windows; uv trains
and evaluates L2 logistic models on sequence (404 features), unique pairing
probabilities (5,050), and their combination (5,454), and executes all notebooks.
The same saved gene-grouped outer folds are used for all three models. Three inner
gene-grouped folds select regularization by AP, with preprocessing fitted inside
training splits. The primary question is whether explicit pairing features help
explain site selection; coefficient maps and performance improvements remain
exploratory associations requiring independent biological validation.

The planned layout is:

```text
configs/                    committed experiment settings
docs/                       project decisions and roadmap
src/
├── data/                   data preparation and schema validation
├── splitting/              saved fold generation and diagnostics
├── embeddings/             one-hot, k-mer, and pretrained embeddings
├── models/                 model definitions
├── training/               fitting and hyperparameter search
├── evaluation/             metrics and subgroup analysis
└── inference/              external cell-line/tissue prediction
notebooks/                  QC, comparisons, figures, and interpretation
derived_data/
├── sites/                  canonical prepared tables
├── splits/                 saved fold assignments
├── embeddings/             cached fixed embeddings
└── external/               prepared external observations
artifacts/
└── runs/                   predictions, metrics, checkpoints, and figures
```

Large or reproducible artifacts—including downloaded data, embeddings, checkpoints, and full prediction tables—will remain outside Git. Git will contain code, configurations, manifests, split summaries, compact metrics, and selected figures. We will begin with lightweight local run manifests; MLflow or DVC can be introduced later if the number of runs and data dependencies becomes difficult to manage manually.

Each run must record its configuration, dataset manifest or checksum, saved split identifier, random seed, package environment, Git commit, fold-level metrics, aggregate metrics, and output paths. All models compared in one experiment must use the same saved folds.

### Stable identifiers and data schema

Every genomic location needs a stable `site_id`. A separate `observation_id` should identify a measurement of that site in a particular tissue, cell line, assay, and source. `pair_id` remains metadata for tracing the matched positive and candidate control; it is not a model feature or the primary cross-validation group.

This separation matters because one genomic site can have several biological or technical observations. Fold assignments, embeddings, predictions, and interpretation tables should join through stable identifiers rather than row order.

### Embeddings and preprocessing

Frozen, label-independent embeddings may be computed once and cached when the exact sequence preprocessing, tokenizer, checkpoint revision, pooling method, and embedding software version are recorded. One-hot and k-mer representations should record their alphabet, orientation, and window definition.

Any transformation learned from our samples—including scaling, PCA, feature selection, supervised representation learning, or encoder fine-tuning—must be fitted inside each training fold. A fine-tuned encoder is part of the trained model and cannot be cached globally across validation folds.

### Hyperparameter selection

Hyperparameters must be selected without using the outer evaluation fold. We will start with a small, predefined search space. When tuning is performed during cross-validation, the inner training/validation procedure and outer performance-estimation procedure form nested cross-validation. If computational cost makes nested evaluation impractical, we will reserve an untouched final test set and document every decision made before opening it.

Repeated inspection of an evaluation set can overfit team decisions to that set even if the model never trains directly on it. For this reason, model selection and final performance estimation must remain distinct.

## Q9. How will we evaluate other tissues, cell lines, and assays?

External data will use the same canonical site/observation schema and retain tissue, cell line, assay, source, genome build, and label-definition metadata. Coordinate conversion, sequence extraction, and feature generation must follow the same documented rules as the HeLa preparation.

We distinguish two uses:

1. **Inference:** train on HeLa and generate scores for another biological context. Without reliable external labels, these scores describe model transfer and cannot establish accuracy.
2. **External validation:** apply the frozen HeLa-trained model to an independently labelled dataset and report discrimination, calibration, and subgroup performance without retuning on that dataset.

A sequence-only model produces the same score for the same sequence regardless of tissue. Tissue-specific prediction therefore requires tissue-aware inputs or separately trained tissue-specific models. Differences between assays must also be considered because apparent tissue effects can arise from measurement technology.
