# Midterm presentation guide — 20 or 22 October 2026

The course requests a 3–5 minute presentation covering motivation, research question, exact data and inspection, proposed analyses, preliminary results, and next steps.

The deck contains 21 slides. The old Roadmap slide has been removed from this presentation. Slides 1–19 form the complete main talk; slide 20 is the original Appendix divider and slide 21 explains the folding strategies. The permanent project roadmap document is unchanged.

## Main talk and timing

Use every main slide in order. The [speaker transcript](../../slides/beyond_drach/speaker_transcript.md) mirrors the deck notes.

| Slides | Purpose |
|---|---|
| 1–8 | Link familiar epigenetics to epitranscriptomics, introduce m6A and DRACH, then the research question and cancer relevance |
| 9–11 | Specify the data, explain candidate controls, and introduce the models |
| 12–15 | Explain how prediction could lead to biological interpretation and later mechanistic tests |
| 16 | Compare model metrics on held-out genes |
| 17 | Show the original coefficient map and positive/negative ambiguity codes |
| 18 | Propose predicted RNA structure as an additional representation |
| 19 | Present targeted RNA modification blocking as a long-term hypothesis |

With the restored recruitment slide, native Mac speech measures all main-slide notes at 256.097 seconds (4:16). The complete recording, with eighteen two-second pauses, measures 292.097 seconds (4:52). All 19 main slides are included and both appendix slides are excluded. This is within the course’s five-minute limit but about twelve seconds over the preferred 4:40 limit. No further cuts have been made.

Run `scripts/time_presentation.py` to regenerate speech and per-slide timings from the current deck up to the Appendix divider. Audio stays in the ignored artifacts directory.

## Response to faculty feedback

The introduction connects epigenetics from Professor Aziz’s course to epitranscriptomics. Slide 2 separates DNA/histones and RNA with a dotted line, highlights only chemical tags, and illustrates variable protein output. Slide 3 introduces m6A with a large schematic showing the methyl group on N6 and the ribose connection to RNA. RNA lifetime and protein output are explained orally rather than through an on-slide definition. Slide 4 restores the original recruitment diagram from Git, renamed “How does mRNA get methylated?”, immediately before DRACH. Its diagram illustrates a recruitment route, not a mechanism established by this model. The m6A close-up places ribose within a continuous schematic sugar–phosphate backbone, rather than above a separate RNA line. Slide 11 connects prediction to base contributions and regulatory hypotheses. The cancer example provides motivation; the HeLa comparison does not test cell proliferation.

The controls are explained directly: nearby sites matched on gene, strand, region, and exact motif, absent from the downloaded Atlas. Their true methylation status is unknown. There are 1,917 matched pairs after preparation.

The interpretation path is explicit: check whether a model pattern repeats across held-out genes, compare with known binding motifs and independent protein-binding data, then propose a base-changing experiment with a methylation readout. These steps would test a mechanistic hypothesis; an attribution map or motif match alone would not prove it.

Published background examples: [Patil et al., 2016](https://www.nature.com/articles/nature19342) demonstrated recruitment of the methylation complex by RNA-binding proteins; [Barbieri et al., 2017](https://www.nature.com/articles/nature24678) linked METTL3-dependent translation control to myeloid leukemia. These motivate the project and are not findings from this dataset.

## Figures and interpretation

The source for current metrics is the corrected dataset, saved runs, and [analysis Q&A](2026-10-01_analysis_qa.md). Slide 16 reports pooled gene-grouped metrics. Pretrained Nucleotide Transformer weights stay unchanged while the downstream classifier trains.

Slide 17 reuses the original notebook-04 heatmap unchanged. The ambiguity-code panel summarizes signs of the same mean ordinary-fold logistic coefficients at −10 through +10. Positive and negative rows are separate, and the central DRACH letters are the known reference. Codes lose magnitude and do not imply statistical significance, an inferred consensus motif, or causal inhibition by negative-weight bases. Check fold consistency and correlated features before biological claims. Regenerate the image assets with `scripts/render_presentation_assets.py`.

Slide 18 uses the user-provided Jmol image as an illustration. [RNAfold](https://viennarna.readthedocs.io/en/latest/man/RNAfold.html) can provide secondary structure and pairing probabilities. Per-base unpaired probabilities follow from these, while regional accessibility requires the appropriate calculation. [RNAComposer](https://rnacomposer.cs.put.poznan.pl/help) builds three-dimensional models using secondary-structure information. Predicted structure is a representation derived from sequence, not independent experimental evidence. Transcript/isoform choice and input context must be chosen carefully because the current genomic windows do not all represent mature RNA.

## Questions and deliverables

Use appendix slide 21 to explain label stratification and gene grouping. Region distributions are checked afterward, and gene counts are not forced equal.

The separate progress report is due 24 October: 3–5 pages, at most 1,500 words and five figures excluding references. It requires title, abstract, introduction, methods, preliminary results, conclusion/next steps, and references. This slide update does not create that report or the later 500–1,000-word peer reviews.

Slide 19 proposes identifying an RNA region, binding it with an antisense oligonucleotide, and testing methylation, RNA function, and cell-growth effects. The schematic and proposed intervention are not experimental results. [RModBlock](https://www.nature.com/articles/s41551-026-01746-z) provides published precedent, rather than evidence that our coefficient patterns identify suitable targets.
