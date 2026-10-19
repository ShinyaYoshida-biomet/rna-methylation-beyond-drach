# Midterm speaker transcript — 19 October 2026

Presentation: [Beyond DRACH](index.html).

Plain-English rehearsal script for every main slide, 1–19, in deck order. The same text appears in the speaker-note toggles. Slide 20 is the Appendix divider; slide 21 explains data splitting for questions. Pronunciation is shown as “m6A (m-six A)”; read it once as “m-six A.”

## Measured complete recording

With the restored recruitment slide, the 613-word main talk was synthesized with macOS Samantha at 145 words per minute. Speech totals 256.097 seconds (4 minutes 16 seconds). With eighteen recorded two-second slide-change pauses, the complete recording measures 292.097 seconds (4 minutes 52 seconds). All 19 main slides are included; both appendix slides are excluded. This is within the course’s five-minute limit but about twelve seconds over the preferred 4-minute-40-second limit. No further cuts have been made.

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

But the same motif can have different outcomes. Some sites are reported as methylated, while others are not. Our question is: can the surrounding sequence help us tell them apart?

## Slide 7

Before explaining our approach, why do we care about this?

## Slide 8

These tags can change how long RNA lasts or how much protein it produces. In some cancers, altered methylation helps cells grow. We use HeLa, a cervical cancer cell line, but this project does not directly test cancer growth.

## Slide 9

We use m6A (m-six A) Atlas. We selected two thousand four hundred and seventeen reported sites from HeLa cells, measured by m6A (m-six A) CLIP. Each site has a sequence of one hundred and one nucleotides.

## Slide 10

We also need controls. We chose nearby sites with the same gene, strand, region, and exact motif. These sites are absent from the downloaded Atlas table, but may still be methylated. We obtained one thousand nine hundred and seventeen matched pairs.

## Slide 11

Next, we turn sequences into numbers, using one-hot encoding or the pretrained Nucleotide Transformer. We train models to predict the label. Then we examine which nearby bases contribute, to suggest possible regulatory mechanisms.

## Slide 12

After prediction, we want to understand what the model looks at. Here is an example with a giraffe.

## Slide 13

A highlight map can show which image regions affect the model's prediction. We want to ask a similar question about RNA.

## Slide 14

For sequences, we can look for positions that affect the prediction. These colors are an illustration, not our result. We still need to test whether the surrounding regions carry useful information.

## Slide 15

If a pattern repeats across held-out genes, we can compare it with known binding motifs and independent protein-binding data. This could suggest which protein helps select the site. A later experiment could change the nearby bases and measure methylation again. That would test the mechanism; a model highlight alone cannot prove it.

## Slide 16

We compared five models using the same held-out genes. Random ranking gives zero point five; our best score is about zero point five seven. Random Forest has higher average precision, so there is no clear winner.

## Slide 17

Red pushes toward a reported positive; blue pushes toward a control. Below, ambiguity codes summarize which bases have positive or negative mean weights. They show the sign, not the size. DRACH is the known reference. This gives us a hypothesis about nearby bases, not a confirmed longer motif. Negative weights do not prove that a base prevents methylation.

## Slide 18

Next, we want to add predicted RNA structure. This image is an illustration. RNAfold can estimate whether bases are paired or exposed. We will compare sequence alone with sequence plus structure using the same folds. RNAComposer could provide three-dimensional examples. These predictions may help the model, but they are not new experimental evidence.

## Slide 19

If nearby bases help control methylation, an antisense oligonucleotide could bind that region. We would first test methylation, then RNA function and tumor-cell growth. This is a possible future direction, not a result of our project. Thank you.

## Slide 20 — Appendix divider, not spoken

Backup slides.

## Slide 21 — data splitting, questions only

Both methods balance positive and candidate-negative labels. Ordinary stratified validation may put sites from the same gene into training and validation. Gene-grouped validation keeps each gene and its pairs together. Region is checked afterward, not used for stratification. Gene counts are not forced to be equal.

## Figure reference — not spoken

The coefficient heatmap is copied unchanged from notebook 04's embedded PNG and shows mean one-hot logistic regression coefficients across five ordinary folds. The ambiguity-code panel summarizes signs of those mean coefficients at positions −10 through +10. Its positive row includes bases whose coefficient exceeds 1e-10, and its negative row includes bases below −1e-10; this tolerance only removes numerical zero. Codes do not preserve magnitudes, select significant effects, establish consistency across folds, or define enriched motif frequencies. The central DRACH letters are a reference, not an inferred pattern.

The heatmap retains T; the code panel uses U. RNA ambiguity codes: R=A/G, Y=C/U, S=C/G, W=A/U, K=G/U, M=A/C, B=C/G/U, D=A/G/U, H=A/C/U, V=A/C/G, N=A/C/G/U. A dot denotes no base with that coefficient sign. Negative coefficients move this fitted model toward the control label relative to its fitted reference; they do not establish a causal inhibitory effect. One-hot coefficients must also be understood relative to other bases at the same position and the correlated sequence features.

## Long-term application — not spoken

The new slide presents a hypothesis rather than a therapeutic result. Establish a causal effect on methylation first, then distinguish consequences for RNA function and cell growth from direct effects of oligonucleotide binding. A 2026 [RModBlock study](https://www.nature.com/articles/s41551-026-01746-z) provides experimental precedent for targeted RNA modification blocking, including m6A. This project has not performed those experiments.
