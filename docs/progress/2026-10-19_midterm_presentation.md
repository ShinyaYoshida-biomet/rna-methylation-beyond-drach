# Midterm presentation guide — 20 or 22 October 2026

The course requests a 3–5 minute presentation covering motivation, research question, exact data and inspection, proposed analyses, preliminary results, and next steps.

The deck contains 22 slides. Slides 1–16 form the main talk; slide 17 is the original Appendix divider. Slides 18–21 preserve the two “Where does the model look?” slides, the RNA attribution illustration, and “Which proteins recognize the pattern?” as backups. Slide 22 explains data splitting. “Could we block the signal?” and the old Roadmap slide are removed from this presentation. Slides 8–10 replace the former same-motif, motivation-question, and cancer-example slides with the shared writer → writer blockade → local recruitment hypothesis sequence. The permanent project roadmap document is unchanged.

## Main talk and timing

Use every main slide in order. The [speaker transcript](../../slides/beyond_drach/speaker_transcript.md) mirrors the deck notes.

| Slides | Purpose |
|---|---|
| 1–5 | Link familiar epigenetics to epitranscriptomics, then introduce m6A, recruitment, and DRACH |
| 6 | Show how different readers can favor RNA persistence or breakdown, with context-dependent protein output |
| 7 | Highlight the persistence branch as a published cancer-relevant example, reusing the former cancer background |
| 8–10 | Show the shared writer in healthy/tumor cells, potential broad effects of inhibition, and the hypothesis of site-directed recruitment blockade |
| 11–13 | Specify the data, explain candidate controls, and introduce the models |
| 14 | Compare AUROC, average precision, and balanced accuracy on held-out genes |
| 15 | Show the original coefficient map and positive/negative ambiguity codes |
| 16 | Propose predicted RNA structure as an additional representation |
| 17–22 | Appendix: attribution examples, protein-recognition hypotheses, and data splitting |

Native Mac speech measures all main-slide notes at 238.590 seconds (3:59). The complete recording, with fifteen two-second pauses, measures 268.590 seconds (4:29). All 16 main slides are included; the Appendix divider and five backup slides are excluded. This is within the course’s 3–5 minute range and the preferred 4:40 limit. Actual delivery may differ.

Run `scripts/time_presentation.py` to regenerate speech and per-slide timings from the current deck up to the Appendix divider. Audio stays in the ignored artifacts directory.

## Response to faculty feedback

The introduction connects epigenetics from Professor Aziz’s course to epitranscriptomics. Slide 2 separates DNA/histones and RNA with a dotted line. The left side uses the NIH public-domain epigenetics PNG, cropped to the histone-modification panel and displayed in grayscale; the custom histone drawing is removed. The right side uses LadyofHats’s public-domain Wikimedia translation SVG (displayed in grayscale; source file unchanged). The extra RNA-and-tags schematic and arrow are removed; both pictures have visible linked source credits. Slide 3 follows the user’s sketch: a single illustrative `C U A G C` sequence along the bottom with the central A’s N6-methylated base portion enlarged above it. Only the methyl group is highlighted. RNA lifetime and protein output are explained orally rather than through an on-slide definition. Slide 4 restores the original recruitment diagram from Git, renamed “How does mRNA get methylated?”, immediately before DRACH. Its diagram illustrates a recruitment route, not a mechanism established by this model. The dashed enlargement leader is not a chemical bond; ribose and phosphate details are omitted. Slide 13 connects prediction to base contributions and regulatory hypotheses. The external illustration is documented in [asset sources](../../slides/beyond_drach/assets/SOURCES.md). Slides 8–10 match the earlier top-left headline style and use one healthy/tumor legend rather than labels below cells, with DRACH written on each RNA line. Slides 8 and 7 preserve identical cell and writer positions; the second adds a cross over METTL3/14 without showing dead cells. Slide 10 retains all three cells and places a proposed blocker on the RBM15–RNA interaction. Local targeting might offer greater selectivity, but shared targets in healthy cells and delivery remain concerns. Our HeLa comparison does not test intervention efficacy, safety, or cell proliferation.

The controls are explained directly: nearby sites matched on gene, strand, region, and exact motif, absent from the downloaded Atlas. Their true methylation status is unknown. There are 1,917 matched pairs after preparation.

The main talk retains sequence contributions as its research goal and the coefficient map as an initial inspection. Appendix slide 21 gives the interpretation path: check whether a model pattern repeats across held-out genes, compare with known binding motifs and independent protein-binding data, then propose a base-changing experiment with a methylation readout. These steps would test a mechanistic hypothesis; an attribution map or motif match alone would not prove it.

Published background examples (not findings from this dataset): [Patil et al., 2016](https://www.nature.com/articles/nature19342) demonstrated recruitment of the methylation complex by RNA-binding proteins; [Barbieri et al., 2017](https://www.nature.com/articles/nature24678) linked METTL3-dependent translation control to myeloid leukemia. A [site-directed modification-blocking study](https://www.nature.com/articles/s41551-026-01746-z) provides experimental precedent for local RNA targeting, not proof of our proposed RBM15 mechanism or cancer-specific safety.

## Figures and interpretation

Slide 7 duplicates the reader-outcomes diagram, uses a teal rectangle to highlight RNA persistence, and restores the former cancer-slide background (`cancer_cell_bg.jpg`) with its dark overlay. “Cancer can exploit this system” introduces published IGF2BP/MYC examples, not a universal cancer mechanism or a finding from this project. The original reader-outcomes slide 6 remains unchanged.

Slide 6 introduces reader-dependent outcomes before the writer-inhibition motivation. Stabilizing IGF2BP proteins ([Huang et al., 2018](https://www.nature.com/articles/s41556-018-0045-z)) and decay-promoting YTHDF2 ([Wang et al., 2014](https://www.nature.com/articles/nature12730)) are examples behind the two generic reader labels. Protein-output consequences are qualified, and the diagram is biological background, not a result of this project.

The source for current metrics is the corrected dataset, saved runs, and [analysis Q&A](2026-10-01_analysis_qa.md). Slide 14 reports pooled gene-grouped metrics. The AUROC column is defined as the area under the receiver operating characteristic curve; random ranking gives 0.50. Pretrained Nucleotide Transformer weights stay unchanged while the downstream classifier trains.

Slide 15 reuses the original notebook-04 heatmap unchanged. The ambiguity-code panel summarizes signs of the same mean ordinary-fold logistic coefficients at −10 through +10. Positive and negative rows are separate, and the central DRACH letters are the known reference. Codes lose magnitude and do not imply statistical significance, an inferred consensus motif, or causal inhibition by negative-weight bases. Check fold consistency and correlated features before biological claims. Regenerate the image assets with `scripts/render_presentation_assets.py`.

Slide 16 uses the user-provided Jmol image as an illustration. [RNAfold](https://viennarna.readthedocs.io/en/latest/man/RNAfold.html) can provide secondary structure and pairing probabilities. Per-base unpaired probabilities follow from these, while regional accessibility requires the appropriate calculation. [RNAComposer](https://rnacomposer.cs.put.poznan.pl/help) builds three-dimensional models using secondary-structure information. Predicted structure is a representation derived from sequence, not independent experimental evidence. Transcript/isoform choice and input context must be chosen carefully because the current genomic windows do not all represent mature RNA.

## Questions and deliverables

Use appendix slide 22 to explain label stratification and gene grouping. Region distributions are checked afterward, and gene counts are not forced equal.

The separate progress report is due 24 October: 3–5 pages, at most 1,500 words and five figures excluding references. It requires title, abstract, introduction, methods, preliminary results, conclusion/next steps, and references. This slide update does not create that report or the later 500–1,000-word peer reviews.
