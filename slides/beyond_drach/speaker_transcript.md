# Midterm speaker transcript — 19 October 2026

Presentation: [Beyond DRACH](index.html).

Plain-English rehearsal script for every main slide, 1–16, in deck order. The same text appears in the speaker-note toggles. Slide 17 is the Appendix divider; slide 18 explains data splitting for questions. Pronunciation is shown as “m6A (m-six A)”; read it once as “m-six A.”

## Measured complete recording

The 588-word main talk was synthesized with macOS Samantha at 145 words per minute. Speech totals 240.781 seconds (4 minutes 1 second). The complete recording includes fifteen two-second slide-change pauses and measures 270.781 seconds (4 minutes 31 seconds), leaving about nine seconds within the 4-minute-40-second limit. This covers every slide before the Appendix divider; no main slides are skipped. Real delivery and handoff can differ.

The complete audio is `artifacts/presentation_rehearsal/2026-10-19/rehearsal_with_pauses.wav`; the speech-only audio is `speech.wav` in the same directory. Per-slide timing is recorded in `timing.json`.

```bash
.venv/bin/python scripts/time_presentation.py
afinfo artifacts/presentation_rehearsal/2026-10-19/rehearsal_with_pauses.wav
afplay artifacts/presentation_rehearsal/2026-10-19/rehearsal_with_pauses.wav
```

## Slide 1

Hello, everyone. We are Shinya and Aleksandr. Our project is Beyond DRACH. We want to understand whether the sequence around a site helps explain where RNA methylation happens.

## Slide 2

First, what is DRACH? It is a five-base pattern. D, R, and H each allow several bases. So DRACH represents eighteen possible sequences.

## Slide 3

Messenger RNA carries instructions for making proteins. RNA methylation adds a small chemical tag to one base. Here, we study m6A (m-six A), a tag on adenosine. RNA-binding proteins can help bring the writer enzyme to RNA. This is one way the surrounding sequence may help select a site.

## Slide 4

But the same motif can have different outcomes. Some sites are reported as methylated, while others are not. Our question is: can the surrounding sequence help us tell them apart?

## Slide 5

Before explaining our approach, why do we care about this?

## Slide 6

These tags can change how long RNA lasts or how much protein it produces. In some cancers, altered methylation helps cells grow. We use HeLa, a cervical cancer cell line, but this project does not directly test cancer growth.

## Slide 7

We use m6A (m-six A) Atlas. We selected two thousand four hundred and seventeen reported sites from HeLa cells, measured by m6A (m-six A) CLIP. Each site has a sequence of one hundred and one nucleotides.

## Slide 8

We also need controls. We chose nearby sites with the same gene, strand, region, and exact motif. These sites are absent from the downloaded Atlas table, but may still be methylated. We obtained one thousand nine hundred and seventeen matched pairs.

## Slide 9

Next, we turn sequences into numbers. We tried one-hot encoding, a convolutional neural network, and the pretrained Nucleotide Transformer. Each model predicts whether a site belongs to our positive group.

## Slide 10

After prediction, we want to understand what the model looks at. Here is an example with a giraffe.

## Slide 11

A highlight map can show which image regions affect the model's prediction. We want to ask a similar question about RNA.

## Slide 12

For sequences, we can look for positions that affect the prediction. These colors are an illustration, not our result. We still need to test whether the surrounding regions carry useful information.

## Slide 13

If a pattern repeats across held-out genes, we can compare it with known binding motifs and independent protein-binding data. This could suggest which protein helps select the site. A later experiment could change the nearby bases and measure methylation again. That would test the mechanism; a model highlight alone cannot prove it.

## Slide 14

We compared five models using the same held-out genes. The ranking score is the area under the receiver operating characteristic curve. Random ranking gives zero point five; our best score is about zero point five seven. The Nucleotide Transformer keeps its pretrained weights unchanged, while we train the classifier. Random Forest has higher average precision, so there is no clear winner.

## Slide 15

This is the original coefficient map. Red pushes toward a reported positive; blue pushes toward a control. Below, ambiguity codes summarize which bases have positive or negative mean weights. They show the sign, not the size. DRACH is the known reference. This gives us a hypothesis about nearby bases, not a confirmed longer motif. Negative weights do not prove that a base prevents methylation.

## Slide 16

Next, we want to add predicted RNA structure. This image is an illustration. RNAfold can estimate whether bases are paired or exposed. We will compare sequence alone with sequence plus structure using the same folds. RNAComposer could provide three-dimensional examples. These predictions may help the model, but they are not new experimental evidence. Thank you.

## Slide 17 — Appendix divider, not spoken

Backup slides.

## Slide 18 — data splitting, questions only

Both methods balance positive and candidate-negative labels. Ordinary stratified validation may put sites from the same gene into training and validation. Gene-grouped validation keeps each gene and its pairs together. Region is checked afterward, not used for stratification. Gene counts are not forced to be equal.

## Figure reference — not spoken

The coefficient heatmap is copied unchanged from notebook 04's embedded PNG and shows mean one-hot logistic regression coefficients across five ordinary folds. The ambiguity-code panel summarizes signs of those mean coefficients at positions −10 through +10. Its positive row includes bases whose coefficient exceeds 1e-10, and its negative row includes bases below −1e-10; this tolerance only removes numerical zero. Codes do not preserve magnitudes, select significant effects, establish consistency across folds, or define enriched motif frequencies. The central DRACH letters are a reference, not an inferred pattern.

The heatmap retains T; the code panel uses U. RNA ambiguity codes: R=A/G, Y=C/U, S=C/G, W=A/U, K=G/U, M=A/C, B=C/G/U, D=A/G/U, H=A/C/U, V=A/C/G, N=A/C/G/U. A dot denotes no base with that coefficient sign. Negative coefficients move this fitted model toward the control label relative to its fitted reference; they do not establish a causal inhibitory effect. One-hot coefficients must also be understood relative to other bases at the same position and the correlated sequence features.
