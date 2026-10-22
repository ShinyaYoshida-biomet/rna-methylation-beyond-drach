# Midterm presentation guide — 20 or 22 October 2026

The course requests a 3–5 minute presentation covering motivation, research question, exact data and inspection, proposed analyses, preliminary results, and next steps.

The deck contains 37 slides. Slides 1–22 form the main talk; slide 23 is the original Appendix divider. Slides 24–27 and 30–32 reuse seven saved notebook figures for questions; slides 28–29 add the full-network view and a classifier-neuron close-up. Slides 33–36 preserve the two “Where does the model look?” slides, the RNA attribution illustration, and “Which proteins recognize the pattern?” as backups. Slide 37 explains data splitting. “Could we block the signal?” and the old Roadmap slide are removed from this presentation. Slide 1 is the “Beyond DRACH” title slide with both authors and the course identifier. Slide 15 returns to the research question after the recruitment proposal, without names or the course identifier. Slides 12–14 give the writer-inhibition motivation. The permanent project roadmap document is unchanged.

## Main talk and timing

Use every main slide in order. The [speaker transcript](../../slides/beyond_drach/speaker_transcript.md) mirrors the deck notes.

Press Enter or left-click the slide/background to advance. Links, text selection, and speaker-note controls remain interactive. Navigation stops at the last slide instead of wrapping around.

The upper-right indicator follows seven narrative stages: 1-a Background (slides 2–9), 1-b Motivation (10–14), 2 Research question (15), 3 Data (16–17), 4 Analysis (18–19), 5 Preliminary results (20–21), and 6 Next steps (22). Only the current dot uses the accent color; the label and other dots stay muted. The title and appendix slides omit the indicator.

| Slides | Purpose |
|---|---|
| 1 | Project title and authors |
| 2 | Epigenetics with a dotted placeholder for the next reveal |
| 3 | Introduce epitranscriptomics with the unmarked comparison |
| 4 | Highlight mRNA in the full comparison figure |
| 5–7 | Introduce mRNA methylation, recruitment, and DRACH |
| 8 | Not every DRACH adenosine is methylated |
| 9 | Reader-dependent RNA fate |
| 10 | Disease relevance despite incomplete site-selection knowledge |
| 11 | Published cancer-relevant example |
| 12–14 | Writer inhibition, possible broad effects, and the local-recruitment hypothesis |
| 15 | Research question with four hypothetical peripheral-pattern examples |
| 16–18 | m6A-Atlas HeLa subset, candidate controls, and model workflow |
| 19 | Copy of slide 18 highlighting logistic regression before interpreting its coefficients |
| 20 | Original signed coefficient heatmap and magnitude-scaled ambiguity codes |
| 21 | Four-model comparison using AUROC and average precision |
| 22 | Proposed RNA structure representation |
| 23 | Original Appendix divider |
| 24–26 | Control construction, dataset composition, and observed base frequencies |
| 27–32 | Neural architecture overview, full network and neuron close-up, motif masking, full model comparison, and logistic probability quality |
| 33–37 | Original backups: attribution, protein-recognition hypotheses, and splitting |

The existing rehearsal recording predates the added logistic-regression transition: 21 main slides, 586 words, 258.972 seconds of speech plus twenty two-second pauses, totaling 298.972 seconds (4:59). The current main talk has 22 slides and 595 words and has not been re-timed or re-recorded. The added sentence and slide change may exceed the course’s five-minute limit; rehearse or shorten delivery before presenting. The Appendix divider and fourteen backups remain outside the timed main talk.

Run `scripts/time_presentation.py` to regenerate speech and per-slide timings from the current deck up to the Appendix divider. Audio stays in the ignored artifacts directory.

## Response to faculty feedback

The introduction connects epigenetics from Professor Aziz’s course to epitranscriptomics. New slide 2 copies the epigenetics panel and replaces the entire right panel with a dotted 760 × 535 rectangle at the original illustration position; slide 3 reveals the unmarked comparison, followed by slide 4 with an unfilled coral outline around the mRNA label and strand. The epigenetics and epitranscriptomics notes remain separate, with a short mRNA-identification note for slide 4; slide 2 includes the speaker’s description of histone/DNA modification regulating the transcriptome. Slide 3 separates DNA/histones and RNA with a dotted line. Both pictures sit closer to their headlines. The left side uses the NIH public-domain epigenetics PNG, cropped to the histone-modification panel and displayed in grayscale; the custom histone drawing is removed. The right side uses LadyofHats’s public-domain Wikimedia translation SVG (displayed in grayscale; source file unchanged). The extra RNA-and-tags schematic and arrow are removed; both pictures have visible linked source credits. Slide 5 is titled “What is mRNA methylation?” and labels the illustrated example “m6A”. It follows the user’s sketch: a single illustrative `C U A G C` sequence along the bottom with the central A’s N6-methylated base portion enlarged above it. Only the methyl group is highlighted. The chemical structure is lowered and slightly reduced to leave a clear gap below the headline. RNA lifetime and protein output are explained orally rather than through an on-slide definition. Slide 6 restores the original recruitment diagram from Git, renamed “How does mRNA get methylated?”, immediately before DRACH. Its diagram illustrates a recruitment route, not a mechanism established by this model. The dashed enlargement leader is not a chemical bond; ribose and phosphate details are omitted. Slide 18 restores the original one-hot encoding and neural-classifier illustration from Git, with current feature/model labels. Slide 19 copies it and adds a coral outline and stronger type only around “logistic regression”; its one-sentence note introduces that model’s weights before slide 20. Its network is schematic, and candidate controls are not confirmed unmethylated sites. The external illustration is documented in [asset sources](../../slides/beyond_drach/assets/SOURCES.md). Slides 12–14 match the earlier top-left headline style. Slides 12 and 13 use one healthy/tumor legend rather than labels below cells, with DRACH written on each RNA line. Slide 12 is titled “What current medicine does” and is qualified as investigational METTL3 inhibition. Slides 12 and 13 share the same crossed-out writer and cell positions, while slide 13 adds a red warning tint to healthy cells without depicting proven toxicity. Slide 14 reuses the complete slide-6 mechanism, including intermediate recruitment factors. Its headline is “Can we intervene locally, not globally?” and the bottom prompt is “What if we target recruitment instead?” A cross blocks the RBM15–U-rich RNA interaction; the writer remains intact and a question mark indicates the hypothesized methylation outcome. Slide 15 presents “Q:” and the research question above four RNA lines reused from slide 14’s component style. The U-rich example moves upstream or downstream while DRACH stays aligned; question marks indicate unknown methylation outcomes. The examples are hypothetical, not discovered motifs or measured sequences. Slide 1 adds the top-left project title and authors. Slide 17 keeps the candidate-control label separate from its Atlas explanation. Local targeting might offer greater selectivity, but shared targets in healthy cells and delivery remain concerns. Our HeLa comparison does not test intervention efficacy, safety, or cell proliferation.

The controls are explained directly: nearby sites matched on gene, strand, region, and exact motif, absent from the downloaded Atlas. Their true methylation status is unknown. There are 1,917 matched pairs after preparation.

The main talk retains sequence contributions as its research goal and the coefficient map as an initial inspection. Appendix slide 36 gives the interpretation path: check whether a model pattern repeats across held-out genes, compare with known binding motifs and independent protein-binding data, then propose a base-changing experiment with a methylation readout. These steps would test a mechanistic hypothesis; an attribution map or motif match alone would not prove it.

Published background examples (not findings from this dataset): [Patil et al., 2016](https://www.nature.com/articles/nature19342) demonstrated recruitment of the methylation complex by RNA-binding proteins; [Barbieri et al., 2017](https://www.nature.com/articles/nature24678) linked METTL3-dependent translation control to myeloid leukemia. A [site-directed modification-blocking study](https://www.nature.com/articles/s41551-026-01746-z) provides experimental precedent for local RNA targeting, not proof of our proposed RBM15 mechanism or cancer-specific safety.

## Figures and interpretation

Slide 10 bridges RNA-fate examples and cancer with “Not fully understood. Already important in disease.” A question mark over the RNA context represents incomplete site-selection knowledge; it does not imply all m6A mechanisms are unknown. The existing cancer-background image is displayed in grayscale as an illustration, not microscopy or patient data. The published disease example is supported by Huang et al., 2018; it is not a project result.

Slide 8 is titled “Not every DRACH site is methylated.” It restores the earlier DRACH illustration from Git and comes immediately before slide 9. Protein shapes and names are blurred and faded to emphasize three DRACH sites with only one methylation tag. These are illustrative states, not measured sites or confirmed negative controls. The closing question asks what being methylated means for the RNA, leading into slide 9’s reader-dependent outcomes.

Slide 11 duplicates the reader-outcomes diagram, uses a thick gold rectangle to highlight RNA persistence, and restores the former cancer-slide background (`cancer_cell_bg.jpg`) with its dark overlay. “Cancer can exploit this system” introduces published IGF2BP/MYC examples, not a universal cancer mechanism or a finding from this project. The original reader-outcomes slide 9 remains unchanged.

Slide 9 introduces reader-dependent outcomes before the writer-inhibition motivation. Stabilizing IGF2BP proteins ([Huang et al., 2018](https://www.nature.com/articles/s41556-018-0045-z)) and decay-promoting YTHDF2 ([Wang et al., 2014](https://www.nature.com/articles/nature12730)) are examples behind the two generic reader labels. Protein-output consequences are qualified, and the diagram is biological background, not a result of this project.

Slide 16 is titled “Data from m6A-Atlas”; its displayed counts describe the selected HeLa cohort, not all Atlas records. The source for current metrics is the corrected dataset, saved runs, and [analysis Q&A](2026-10-01_analysis_qa.md). Slide 21 reports pooled gene-grouped AUROC and average precision for four models. Balanced accuracy and the mean-pooled Nucleotide Transformer logistic probe are omitted for presentation clarity; the underlying results remain unchanged. The AUROC column is defined as the area under the receiver operating characteristic curve; random ranking gives 0.50. Pretrained Nucleotide Transformer weights stay unchanged while the downstream classifier trains.

Slide 20, “Which nearby bases influence the model?”, reuses the original notebook-04 heatmap unchanged. The ambiguity-code panel summarizes signs of the same mean ordinary-fold logistic coefficients at −10 through +10. Positive and negative rows are separate, and the central DRACH letters are the known reference. Each code’s font size is proportional to its strongest absolute mean coefficient, on one common linear scale across both rows and all flanking positions. Central DRACH stays fixed-size. Individual base magnitudes within a group are still lost. The panel is labeled “Signed model weights—not a discovered motif”; neither size nor sign implies statistical significance, an inferred consensus motif, or causal inhibition. Check fold consistency and correlated features before biological claims. Regenerate the image assets with `scripts/render_presentation_assets.py`.

Slide 22 uses the user-provided Jmol image as an illustration. [RNAfold](https://viennarna.readthedocs.io/en/latest/man/RNAfold.html) can provide secondary structure and pairing probabilities. Per-base unpaired probabilities follow from these, while regional accessibility requires the appropriate calculation. [RNAComposer](https://rnacomposer.cs.put.poznan.pl/help) builds three-dimensional models using secondary-structure information. Predicted structure is a representation derived from sequence, not independent experimental evidence. Transcript/isoform choice and input context must be chosen carefully because the current genomic windows do not all represent mature RNA.

## Notebook figures in the appendix

The seven added backups reuse the original embedded notebook PNGs without rerunning analysis, cropping, recoloring, or changing results. Each has one takeaway and a short speaker note. All fourteen appendix backups use potential faculty questions as headlines; the navigation links and transcript headings use the same questions for quick lookup during discussion. The appendix backups do not extend the timed talk. Main slide 19 is a newly added transition copy of slide 18; its highlighted logistic-regression label leads to the coefficient map on slide 20.

| Slide | Figure source | Reading boundary |
|---|---|---|
| 24 | Notebook 01: construction and nearest eligible control | Candidate controls are not confirmed unmethylated; matching is greedy, not a global optimum. |
| 25 | Notebook 01: strand, region, exact DRACH, and pairs per gene | Counts describe matched pairs; categories are not additional stratification labels. |
| 26 | Notebook 03: nucleotide frequencies and their difference | Full-dataset descriptive inspection, not an independently validated functional motif. |
| 27 | Notebook 04: transformer and attention-classifier forward path | The complete pretrained encoder is used with fixed weights; downstream layers train. |
| 28 | Presentation-native vector diagram checked against the embedding and training code | Complete pretrained encoder plus our trainable classifier; not tokenizer-only inference. |
| 29 | Presentation-native connected-neuron diagram with actual PyTorch layer labels | Circles and lines are schematic; dimensions and operation order match the trained classifier. |
| 30 | Notebook 04: full vs. central-DRACH-masked runs | Logistic regression only, with matched folds; not a conclusion about every model. |
| 31 | Notebook 04: five model families under two split strategies | Ranking and probability quality differ; no established clear winner. |
| 32 | Notebook 04: ranking, calibration, and probability distributions | Ordinary-fold one-hot logistic run `onehot_logreg__skf5_seed42__420cbc3e`, not the best neural model. |

Slide 28 expands the same network without replacing notebook 04’s original overview on slide 27. Arrows run left-to-right across the top, then right-to-left across the bottom. The official tokenizer produces 22 IDs for a 101-base sequence. The full encoder’s final hidden states—not its vocabulary-prediction logits—supply the 22 × 512 vectors. The added head applies learned positions, layer normalization, a 512 → 128 projection with GELU and dropout, masked softmax attention and weighted summation, then layer normalization and a 128 → 64 → 1 multilayer perceptron with GELU and dropout. Sigmoid converts the logit to a label probability. Dropout is 0.2 during training and disabled for inference. Only the added head trains, with checkpoint selection inside each outer-training fold; the encoder remains fixed. Dimensions omit the batch axis. This diagram explains the gene-grouped model reporting AUROC 0.5734 and average precision 0.5523; it is not a new experiment or biological attribution result.

Slide 29 enlarges the classifier as a connected-neuron diagram: the normalized 128-feature input feeds `nn.Linear(128, 64)`, then GELU and dropout, then `nn.Linear(64, 1)` and sigmoid. The compact left-hand path retains the preceding position, projection and attention operations. Circles and connections illustrate dense layers, not literal neuron counts, learned weight magnitudes or biological importance. Dropout is disabled at inference. It explains the existing model; no training code, data or scores changed.

Notebook-cell/output locations and PNG hashes are recorded in [asset sources](../../slides/beyond_drach/assets/SOURCES.md). The original notebook plot labels and colors are preserved. In the saved model-comparison plot, “NT” means Nucleotide Transformer, “CNN” means convolutional neural network, and “MLP” means multilayer perceptron; the attention model is the downstream trainable classifier, not a fine-tuned encoder. The saved probability plots give AUROC about 0.546 and average precision about 0.540. Their calibration describes reported-positive versus candidate-control labels, not confirmed methylation probabilities in a population.

## Questions and deliverables

Use appendix slide 37 to explain label stratification and gene grouping. Region distributions are checked afterward, and gene counts are not forced equal.

The separate progress report is due 24 October: 3–5 pages, at most 1,500 words and five figures excluding references. It requires title, abstract, introduction, methods, preliminary results, conclusion/next steps, and references. This slide update does not create that report or the later 500–1,000-word peer reviews.
