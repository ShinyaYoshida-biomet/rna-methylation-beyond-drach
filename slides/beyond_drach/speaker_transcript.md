# Midterm speaker transcript — 19 October 2026

Presentation: [Beyond DRACH](index.html).

Plain-English rehearsal script for main slides 1–14, in deck order. The same text appears in the speaker-note toggles. Slide 15 is the Appendix divider; slides 16–19 retain the attribution and protein-recognition explanations, and slide 20 explains data splitting. Appendix notes are for questions, not the timed main talk. Pronunciation is shown as “m6A (m-six A)”; read it once as “m-six A.”

## Measured complete recording

The 477-word main talk was synthesized with macOS Samantha at 145 words per minute. Speech totals 206.795 seconds (3 minutes 27 seconds). With thirteen recorded two-second slide-change pauses, the complete recording measures 232.795 seconds (3 minutes 53 seconds). All 14 main slides are included; the Appendix divider and five backup slides are excluded. This is within both the course’s 3–5 minute range and the preferred 4-minute-40-second limit. Actual delivery may differ.

The complete audio is `artifacts/presentation_rehearsal/2026-10-19/rehearsal_with_pauses.wav`; the speech-only audio is `speech.wav` in the same directory. Per-slide timing is recorded in `timing.json`.

```bash
.venv/bin/python scripts/time_presentation.py
afinfo artifacts/presentation_rehearsal/2026-10-19/rehearsal_with_pauses.wav
afplay artifacts/presentation_rehearsal/2026-10-19/rehearsal_with_pauses.wav
```

## Slide 1

Hello, everyone. We are Shinya and Aleksandr. Our project is Beyond DRACH. We want to understand whether the sequence around a site helps explain where RNA methylation happens.

## Slide 2

You’re familiar with epigenetics from Professor Aziz’s course. RNA has chemical tags too: epitranscriptomics. They can affect RNA lifetime and protein production.

## Slide 3

One example is m6A (m-six A): a methyl group on adenosine’s N6 nitrogen.

## Slide 4

RNA-binding proteins such as RBM15 can help recruit the writer complex. METTL3 adds the methyl group. This is one possible route to site selection, not a mechanism established by our model.

## Slide 5

First, what is DRACH? It is a five-base pattern. D, R, and H each allow several bases. So DRACH represents eighteen possible sequences.

## Slide 6

The METTL3/14 writer complex functions in both healthy and tumor cells. Its role is not restricted to cancer.

## Slide 7

Blocking METTL3 could affect methylation in both cell types. This creates a potential safety concern, but it does not mean every inhibitor necessarily harms healthy cells.

## Slide 8

Instead, could we block recruitment at one cancer-relevant RNA region? The blocker would interrupt the interaction between RBM15 and RNA, rather than inhibit the writer everywhere. This is a hypothesis. The same region may occur in healthy cells, so selectivity and safety still need testing. We first ask which bases around DRACH contribute to site selection.

## Slide 9

We use m6A (m-six A) Atlas. We selected two thousand four hundred and seventeen reported sites from HeLa cells, measured by m6A (m-six A) CLIP. Each site has a sequence of one hundred and one nucleotides.

## Slide 10

We also need controls. We chose nearby sites with the same gene, strand, region, and exact motif. These sites are absent from the downloaded Atlas table, but may still be methylated. We obtained one thousand nine hundred and seventeen matched pairs.

## Slide 11

Next, we turn sequences into numbers, using one-hot encoding or the pretrained Nucleotide Transformer. We train models to predict the label. Then we examine which nearby bases contribute, to suggest possible regulatory mechanisms.

## Slide 12

We compared five models using the same held-out genes. An AUROC of zero point five is chance; our best is about zero point five seven. Random Forest has higher average precision, so there is no clear winner.

## Slide 13

Red pushes toward a reported positive; blue pushes toward a control. Below, ambiguity codes summarize which bases have positive or negative mean weights. They show the sign, not the size. DRACH is the known reference. This gives us a hypothesis about nearby bases, not a confirmed longer motif. Negative weights do not prove that a base prevents methylation.

## Slide 14

Next, we want to add predicted RNA structure. This image is an illustration. RNAfold can estimate whether bases are paired or exposed. We will compare sequence alone with sequence plus structure using the same folds. RNAComposer could provide three-dimensional examples. These predictions may help the model, but they are not new experimental evidence. Thank you.

## Slide 15 — Appendix divider, not spoken

Backup slides.

## Slide 16 — Appendix, questions only

After prediction, we want to understand what the model looks at. Here is an example with a giraffe.

## Slide 17 — Appendix, questions only

A highlight map can show which image regions affect the model's prediction. We want to ask a similar question about RNA.

## Slide 18 — Appendix, questions only

For sequences, we can look for positions that affect the prediction. These colors are an illustration, not our result. We still need to test whether the surrounding regions carry useful information.

## Slide 19 — Appendix, questions only

If a pattern repeats across held-out genes, we can compare it with known binding motifs and independent protein-binding data. This could suggest which protein helps select the site. A later experiment could change the nearby bases and measure methylation again. That would test the mechanism; a model highlight alone cannot prove it.

## Slide 20 — Appendix, questions only

Both methods balance positive and candidate-negative labels. Ordinary stratified validation may put sites from the same gene into training and validation. Gene-grouped validation keeps each gene and its pairs together. Region is checked afterward, not used for stratification. Gene counts are not forced to be equal.

## Figure reference — not spoken

Slides 6–8 follow the user’s motivation sketch. The first two use identical writer and cell positions, with the second adding a cross directly over METTL3/14. Cells are not depicted as dead. The third proposes blocking an RBM15–RNA interaction at a selected region, not inhibiting RBM15 globally. It does not establish tumor-specific targeting, absence of effects in healthy cells, or a mechanism inferred by our models.

The epigenetics side of slide 2 uses the NIH public-domain *Epigenetic mechanisms* illustration, cropped to its histone-modification panel and displayed in grayscale. The downloaded PNG is retained unchanged; it is not a vector image. This is a background example, not evidence that every histone modification activates transcription.

Slide 2 uses LadyofHats’s public-domain Wikimedia translation SVG, displayed in grayscale; the source file is unchanged. It illustrates translation, not m6A-dependent effects. Slide 3 follows the user’s sketch: `C U A G C` across the bottom, with a dashed callout enlarging the central A’s N6-methylated base portion above it. The leader is not a chemical bond. Ribose and phosphate are omitted; these letters are not a measured sample or inferred motif. Sources and display changes are recorded in [assets/SOURCES.md](assets/SOURCES.md).

The coefficient heatmap is copied unchanged from notebook 04's embedded PNG and shows mean one-hot logistic regression coefficients across five ordinary folds. The ambiguity-code panel summarizes signs of those mean coefficients at positions −10 through +10. Its positive row includes bases whose coefficient exceeds 1e-10, and its negative row includes bases below −1e-10; this tolerance only removes numerical zero. Codes do not preserve magnitudes, select significant effects, establish consistency across folds, or define enriched motif frequencies. The central DRACH letters are a reference, not an inferred pattern.

The heatmap retains T; the code panel uses U. RNA ambiguity codes: R=A/G, Y=C/U, S=C/G, W=A/U, K=G/U, M=A/C, B=C/G/U, D=A/G/U, H=A/C/U, V=A/C/G, N=A/C/G/U. A dot denotes no base with that coefficient sign. Negative coefficients move this fitted model toward the control label relative to its fitted reference; they do not establish a causal inhibitory effect. One-hot coefficients must also be understood relative to other bases at the same position and the correlated sequence features.
