# Midterm speaker transcript — 19 October 2026

Presentation: [Beyond DRACH](index.html).

Plain-English rehearsal script for main slides 1–21, in deck order. The same text appears in the speaker-note toggles. Slide 22 is the Appendix divider; slides 23–26 and 28–30 reuse seven saved notebook figures. Slide 27 expands the complete transformer-to-classifier network. Slides 31–34 retain the attribution and protein-recognition explanations, and slide 35 explains data splitting. Appendix notes are for questions, not the timed main talk. Pronunciation is shown as “m6A (m-six A)”; read it once as “m-six A.”

## Measured complete recording

The 586-word main talk was synthesized with macOS Samantha at 145 words per minute. Speech totals 258.972 seconds (4 minutes 19 seconds). With twenty recorded two-second slide-change pauses, the complete recording measures 298.972 seconds (4 minutes 59 seconds). All 21 main slides are included; the Appendix divider and thirteen backup slides are excluded. This is within the course’s 3–5 minute range, but about nineteen seconds beyond the preferred 4-minute-40-second limit. This leaves only about one second under the five-minute ceiling. Actual delivery may differ. The existing rehearsal recording uses the earlier order of slides 19–20.

The complete audio is `artifacts/presentation_rehearsal/2026-10-19/rehearsal_with_pauses.wav`; the speech-only audio is `speech.wav` in the same directory. Per-slide timing is recorded in `timing.json`.

```bash
.venv/bin/python scripts/time_presentation.py
afinfo artifacts/presentation_rehearsal/2026-10-19/rehearsal_with_pauses.wav
afplay artifacts/presentation_rehearsal/2026-10-19/rehearsal_with_pauses.wav
```

## Slide 1

We are Aleksandr and Shinya. Our project is Beyond DRACH.

## Slide 2

You’re familiar with epigenetics from Professor Aziz’s course. Epigenetics is basically modification of histones or DNA to regulate the transcriptome.

## Slide 3

Epitranscriptomics helps control how the resulting RNA is used. Chemical tags on RNA can affect its lifetime and protein production.

## Slide 4

Here is the mRNA passing through the ribosome.

## Slide 5

One example is m6A (m-six A): a methyl group on adenosine’s N6 nitrogen.

## Slide 6

RNA-binding proteins such as RBM15 can help recruit the writer complex. METTL3 adds the methyl group. This is one possible route to site selection, not a mechanism established by our model.

## Slide 7

First, what is DRACH? It is a five-base pattern. D, R, and H each allow several bases. So DRACH represents eighteen possible sequences.

## Slide 8

Not every DRACH site is methylated. What does being methylated mean for the RNA?

## Slide 9

After the mark is added, different reader proteins can lead to different outcomes. Some help RNA persist; others promote its breakdown. This may change protein output. These are context-dependent examples, not results of our analysis.

## Slide 10

We don’t yet understand all the rules, but m6A already has documented roles in disease. Cancer is one example.

## Slide 11

Some cancers exploit this pathway to maintain growth-promoting RNAs. For example, IGF2BP proteins can support MYC RNA stability and protein production. This is published background, not a result of our analysis.

## Slide 12

Here, we mean investigational METTL3 inhibitors, not all cancer medicines. Their target functions in both healthy and tumor cells.

## Slide 13

Blocking METTL3 could affect methylation in both cell types. This creates a potential safety concern, but it does not mean every inhibitor necessarily harms healthy cells.

## Slide 14

Here is the same mechanism, but with RNA binding blocked at the U-rich region. The writer itself remains intact. This could reduce recruitment locally, but selectivity and safety need testing. Our first question is which surrounding bases contribute to site selection.

## Slide 15

Which surrounding bases help explain m6A site selection? These are hypothetical examples, not discovered motifs.

## Slide 16

We use m6A (m-six A) Atlas. We selected two thousand four hundred and seventeen reported sites from HeLa cells, measured by m6A (m-six A) CLIP. Each site has a sequence of one hundred and one nucleotides.

## Slide 17

We also need controls. We chose nearby sites with the same gene, strand, region, and exact motif. These sites are absent from the downloaded Atlas table, but may still be methylated. We obtained one thousand nine hundred and seventeen matched pairs.

## Slide 18

Next, we turn sequences into numbers, using one-hot encoding or the pretrained Nucleotide Transformer. We train models to predict the label. Then we examine which nearby bases contribute, to suggest possible regulatory mechanisms.

## Slide 19

In the heatmap, red pushes toward reported positives; blue toward controls. Below, ambiguity codes group bases by the sign of their mean weights. Larger codes indicate a stronger coefficient among the included bases, using one shared scale. DRACH stays fixed as a reference. These are model associations, not a discovered motif or proof that a base prevents methylation.

## Slide 20

Here are four models evaluated using the same held-out genes. An AUROC of zero point five is chance; our best is about zero point five seven. Random Forest has higher average precision, so there is no clear winner.

## Slide 21

Next, we want to add predicted RNA structure. This image is an illustration. RNAfold can estimate whether bases are paired or exposed. We will compare sequence alone with sequence plus structure using the same folds. RNAComposer could provide three-dimensional examples. These predictions may help the model, but they are not new experimental evidence. Thank you.

## Slide 22 — Appendix divider, not spoken

Backup slides.

## Slide 23 — How did you select the controls? (Appendix, questions only)

We started with 2,417 positives and found controls for 1,917 of them. For each positive, we chose the nearest available site with the same gene, strand, region, and exact DRACH sequence, excluding every site in the downloaded Atlas table. A control is used only once. This is a candidate control, not a site proven to be unmethylated.

## Slide 24 — Are regions and motifs balanced? (Appendix, questions only)

Our dataset covers different regions, strands, and exact DRACH sequences, but their counts are not equal. These plots count matched pairs; each pair has one positive and one candidate control. Some genes contribute more pairs than others. We check these categories, but they are not additional stratification labels.

## Slide 25 — Do positives and controls differ? (Appendix, questions only)

The first two panels show how often each base appears around positive and control sites. The bottom panel shows their difference. The central motif is matched by construction, and T represents U in our encoding. These are descriptive patterns across the dataset, not proof of a functional motif or an independent prediction test.

## Slide 26 — Did you train the whole transformer? (Appendix, questions only)

We use the complete pretrained Nucleotide Transformer encoder, not just its input embeddings. It gives one contextual vector per token. Its weights stay fixed; the position and projection layers, attention pooling, and downstream multilayer perceptron train within each training fold. Attention pooling learns how to combine the token vectors, rather than simply averaging them.

## Slide 27 — How does the transformer predict m6A? (Appendix, questions only)

We use more than the tokenizer. The full pretrained Nucleotide Transformer turns each sequence into 22 contextual token vectors, with 512 values each. Its weights stay unchanged. Follow the arrows: our added network learns positions, projects the vectors, and combines them using learned attention. A separate multilayer perceptron then gives one score, converted to a probability. Only the added network learns from our labels. The probability separates reported positives from candidate controls; attention weights alone are not a biological explanation.

## Slide 28 — Does prediction rely on DRACH alone? (Appendix, questions only)

Here we compare logistic regression with and without the central five bases, using the same folds. The ranking scores change only slightly. This does not prove that surrounding bases control methylation, or that other models behave the same way. Gene grouping also removes shared genes and separated pairs across training and validation; similar sequences still need a separate check.

## Slide 29 — Which model performs best? (Appendix, questions only)

This is the full comparison, including the simpler transformer model omitted from the main table. All models use the same outer folds for a given splitting strategy. The transformer with a neural classifier has the highest gene-grouped AUROC, while random forest has the highest average precision. The differences are modest, so we do not yet claim a clear winner. The probability losses are compared with a constant prediction of one half.

## Slide 30 — Are the predicted probabilities reliable? (Appendix, questions only)

These plots are for ordinary-fold one-hot logistic regression, not the best neural model. Its ranking is slightly above chance, but its probability losses are worse than always predicting one half. The calibration panel compares predicted probabilities with observed positive fractions. These are probabilities for our reported-positive versus candidate-control labels, not confirmed biological methylation probabilities.

## Slide 31 — How can you explain a prediction? (Appendix, questions only)

After prediction, we want to understand what the model looks at. Here is an example with a giraffe.

## Slide 32 — What can a highlight map show? (Appendix, questions only)

A highlight map can show which image regions affect the model's prediction. We want to ask a similar question about RNA.

## Slide 33 — How would you explain RNA predictions? (Appendix, questions only)

For sequences, we can look for positions that affect the prediction. These colors are an illustration, not our result. We still need to test whether the surrounding regions carry useful information.

## Slide 34 — How can we test the mechanism? (Appendix, questions only)

If a pattern repeats across held-out genes, we can compare it with known binding motifs and independent protein-binding data. This could suggest which protein helps select the site. A later experiment could change the nearby bases and measure methylation again. That would test the mechanism; a model highlight alone cannot prove it.

## Slide 35 — Can a gene appear in both sets? (Appendix, questions only)

Both methods balance positive and candidate-negative labels. Ordinary stratified validation may put sites from the same gene into training and validation. Gene-grouped validation keeps each gene and its pairs together. Region is checked afterward, not used for stratification. Gene counts are not forced to be equal.

## Figure reference — not spoken

Slide 10 bridges reader-dependent RNA fate and the cancer example: “Not fully understood. Already important in disease.” The question mark refers to incomplete site-selection rules, not ignorance of all m6A mechanisms. The existing cancer-background image is reused in grayscale as an illustration, not microscopy or patient data; Huang et al., 2018 supports the published disease example, not our project results.

Slide 8 is titled “Not every DRACH site is methylated.” It restores the earlier DRACH illustration and comes before slide 9. Protein shapes and names are blurred and faded, while three DRACH sites and one methylation tag stay clear. The labels illustrate possible methylation states, not measured sites or proof that our candidate controls lack m6A. The closing question, “What does being methylated mean for the RNA?”, leads into the reader-outcomes slide.

Slide 4 copies the full comparison, rather than the blank placeholder slide 2, so that the mRNA illustration can be highlighted. A coral, unfilled SVG rectangle overlays the mRNA label and exposed strand without changing the source SVG; slide 3 retains the unmarked comparison.

The “Beyond DRACH” title slide opens the talk, followed by an epigenetics-only build at slide 2, the full comparison at slide 3, and the mRNA highlight at slide 4. The dotted rectangle on slide 2 uses the same position and 760 × 535 dimensions as the revealed illustration; the right-hand heading and credit appear on slides 3 and 4. Slide 15 states “Q: Which surrounding bases help explain m6A site selection?”, directly after the recruitment proposal. Four hypothetical RNA lines reuse slide 14’s backbone, nucleotide ticks, U-rich capsule, and DRACH styling. DRACH remains aligned while the capsule moves upstream or downstream; question marks indicate unknown methylation outcomes. These positions are illustrative, not measured distances or discovered motifs. Slide 1 presents the question with a top-left “Beyond DRACH” title, both authors, and the course identifier; slide 15 omits those identifiers. Slide 16 is “Data from m6A-Atlas.” The displayed counts describe our HeLa subset, not the entire Atlas. Slide 20 shows four models and two metrics; the mean-pooled transformer probe and balanced accuracy are omitted from the presentation, not deleted from the experimental results.

Slide 11 duplicates slide 9, encloses the RNA-persistence branch with a thick gold rectangle, and reuses `assets/cancer_cell_bg.jpg` from the former cancer slide under the same dark overlay. The title “Cancer can exploit this system” refers to published examples of IGF2BP-dependent support for growth-promoting RNAs such as MYC, not a universal effect of m6A or a result of our model. See [Huang et al., 2018](https://www.nature.com/articles/s41556-018-0045-z).

Slide 9 follows the reader-outcomes sketch. Reader 1 represents a stabilizing example such as IGF2BP proteins ([Huang et al., 2018](https://www.nature.com/articles/s41556-018-0045-z)); Reader 2 represents a decay-promoting example such as YTHDF2 ([Wang et al., 2014](https://www.nature.com/articles/nature12730)). These are alternatives across reader/cellular contexts, not an experiment comparing two readers at this project's sites. Potential changes in protein output are not guaranteed consequences of methylation alone.

Slides 12–14 use top-left headlines. Slides 12 and 13 use a healthy/tumor legend and DRACH written on each RNA line. Slides 12 and 13 share writer/cell positions and the cross over METTL3/14; slide 13 additionally uses a red warning tint for possible effects on healthy cells, not demonstrated damage. Slide 14 reuses the complete slide-6 recruitment diagram, including intermediate factors. A cross interrupts the RBM15–U-rich RNA interaction rather than the writer. A question mark marks the proposed effect on methylation. It does not establish tumor-specific targeting, absence of effects in healthy cells, or a mechanism inferred by our models.

Slide 18 restores the original one-hot encoding and neural-classifier illustration from Git. The network is schematic, not the exact architecture of every compared model. RNA U is shown for readability; the analysis normalizes U to T. Candidate controls have unknown methylation status.

The epigenetics side of slide 3 uses the NIH public-domain *Epigenetic mechanisms* illustration, cropped to its histone-modification panel and displayed in grayscale. The downloaded PNG is retained unchanged; it is not a vector image. This is a background example, not evidence that every histone modification activates transcription.

Slide 3 uses LadyofHats’s public-domain Wikimedia translation SVG, displayed in grayscale; the source file is unchanged. It illustrates translation, not m6A-dependent effects. Slide 5 follows the user’s sketch: `C U A G C` across the bottom, with a dashed callout enlarging the central A’s N6-methylated base portion above it. The leader is not a chemical bond. Ribose and phosphate are omitted; these letters are not a measured sample or inferred motif. Sources and display changes are recorded in [assets/SOURCES.md](assets/SOURCES.md).

The coefficient heatmap is copied unchanged from notebook 04's embedded PNG and shows mean one-hot logistic regression coefficients across five ordinary folds. The ambiguity-code panel summarizes signs of those mean coefficients at positions −10 through +10. Its positive row includes bases whose mean coefficient exceeds 1e-10, and its negative row includes bases below −1e-10; this tolerance only removes numerical zero. Code font sizes are proportional to the strongest absolute mean coefficient among their included bases, using one shared linear scale across both sign rows and all displayed flanking positions. The central DRACH remains fixed-size. This aggregation loses the individual weights of other included bases; it does not select significant effects, establish consistency across folds, or define enriched motif frequencies. The central DRACH letters are a reference, not an inferred pattern.

The heatmap retains T; the code panel uses U. RNA ambiguity codes: R=A/G, Y=C/U, S=C/G, W=A/U, K=G/U, M=A/C, B=C/G/U, D=A/G/U, H=A/C/U, V=A/C/G, N=A/C/G/U. A dot denotes no base with that coefficient sign. Negative coefficients move this fitted model toward the control label relative to its fitted reference; they do not establish a causal inhibitory effect. One-hot coefficients must also be understood relative to other bases at the same position and the correlated sequence features.
