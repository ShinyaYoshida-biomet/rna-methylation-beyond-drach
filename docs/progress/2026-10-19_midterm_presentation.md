# Midterm presentation guide — 20 or 22 October 2026

The course requests a 3–5 minute presentation covering motivation, research question, exact data and inspection, proposed analyses, preliminary results, and next steps.

The deck contains 18 slides. The old Roadmap slide has been removed from this presentation. Slides 1–16 form the complete main talk; slide 17 is the original Appendix divider and slide 18 explains the folding strategies. The permanent project roadmap document is unchanged.

## Main talk and timing

Use every main slide in order. The [speaker transcript](../../slides/beyond_drach/speaker_transcript.md) mirrors the deck notes.

| Slides | Purpose |
|---|---|
| 1–6 | Introduce messenger RNA, the methylation tag, DRACH, the research question, and cancer relevance |
| 7–9 | Specify the data, explain candidate controls, and introduce the models |
| 10–13 | Explain how prediction could lead to biological interpretation and later mechanistic tests |
| 14 | Compare model metrics on held-out genes |
| 15 | Show the original coefficient map and positive/negative ambiguity codes |
| 16 | Propose predicted RNA structure as an additional representation |

Native Mac speech measured all main-slide notes at 240.781 seconds (4:01). The complete generated recording, including fifteen two-second pauses, measures 270.781 seconds (4:31). Both appendix slides are excluded. The nine-second margin is small, so rehearse the actual handoff and delivery. The 4:31 is a recorded duration, not a word-count estimate.

Run `scripts/time_presentation.py` to regenerate speech and per-slide timings from the current deck up to the Appendix divider. Audio stays in the ignored artifacts directory.

## Response to faculty feedback

The introduction now explains that messenger RNA carries protein-making instructions and methylation adds a chemical tag to adenosine. The cancer example provides motivation; the HeLa comparison does not test cell proliferation.

The controls are explained directly: nearby sites matched on gene, strand, region, and exact motif, absent from the downloaded Atlas. Their true methylation status is unknown. There are 1,917 matched pairs after preparation.

The interpretation path is explicit: check whether a model pattern repeats across held-out genes, compare with known binding motifs and independent protein-binding data, then propose a base-changing experiment with a methylation readout. These steps would test a mechanistic hypothesis; an attribution map or motif match alone would not prove it.

Published background examples: [Patil et al., 2016](https://www.nature.com/articles/nature19342) demonstrated recruitment of the methylation complex by RNA-binding proteins; [Barbieri et al., 2017](https://www.nature.com/articles/nature24678) linked METTL3-dependent translation control to myeloid leukemia. These motivate the project and are not findings from this dataset.

## Figures and interpretation

The source for current metrics is the corrected dataset, saved runs, and [analysis Q&A](2026-10-01_analysis_qa.md). Slide 14 reports pooled gene-grouped metrics. Pretrained Nucleotide Transformer weights stay unchanged while the downstream classifier trains.

Slide 15 reuses the original notebook-04 heatmap unchanged. The ambiguity-code panel summarizes signs of the same mean ordinary-fold logistic coefficients at −10 through +10. Positive and negative rows are separate, and the central DRACH letters are the known reference. Codes lose magnitude and do not imply statistical significance, an inferred consensus motif, or causal inhibition by negative-weight bases. Check fold consistency and correlated features before biological claims. Regenerate the image assets with `scripts/render_presentation_assets.py`.

Slide 16 uses the user-provided Jmol image as an illustration. [RNAfold](https://viennarna.readthedocs.io/en/latest/man/RNAfold.html) can provide secondary structure and pairing probabilities. Per-base unpaired probabilities follow from these, while regional accessibility requires the appropriate calculation. [RNAComposer](https://rnacomposer.cs.put.poznan.pl/help) builds three-dimensional models using secondary-structure information. Predicted structure is a representation derived from sequence, not independent experimental evidence. Transcript/isoform choice and input context must be chosen carefully because the current genomic windows do not all represent mature RNA.

## Questions and deliverables

Use appendix slide 18 to explain label stratification and gene grouping. Region distributions are checked afterward, and gene counts are not forced equal.

The separate progress report is due 24 October: 3–5 pages, at most 1,500 words and five figures excluding references. It requires title, abstract, introduction, methods, preliminary results, conclusion/next steps, and references. This slide update does not create that report or the later 500–1,000-word peer reviews.
