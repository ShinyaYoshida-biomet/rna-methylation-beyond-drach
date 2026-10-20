# Midterm presentation guide — 20 or 22 October 2026

The course requests a 3–5 minute presentation covering motivation, research question, exact data and inspection, proposed analyses, preliminary results, and next steps.

The deck contains 22 slides. Slides 1–16 form the main talk; slide 17 is the original Appendix divider. Slides 18–21 preserve the two “Where does the model look?” slides, the RNA attribution illustration, and “Which proteins recognize the pattern?” as backups. Slide 22 explains data splitting. “Could we block the signal?” and the old Roadmap slide are removed from this presentation. The research question is revealed at slide 10 after the motivation and recruitment proposal, rather than opening the talk. Slides 7–9 give the writer-inhibition motivation. The permanent project roadmap document is unchanged.

## Main talk and timing

Use every main slide in order. The [speaker transcript](../../slides/beyond_drach/speaker_transcript.md) mirrors the deck notes.

| Slides | Purpose |
|---|---|
| 1–4 | Introduce epitranscriptomics, mRNA methylation, recruitment, and DRACH |
| 5–6 | Reader-dependent RNA fate and a published cancer-relevant example |
| 7–9 | Writer inhibition, possible broad effects, and the local-recruitment hypothesis |
| 10 | State the research question |
| 11–13 | m6A-Atlas HeLa subset, candidate controls, and model workflow |
| 14 | Four-model comparison using AUROC and average precision |
| 15 | Original signed coefficient heatmap and magnitude-scaled ambiguity codes |
| 16 | Proposed RNA structure representation |
| 17–22 | Appendix: attribution, protein-recognition hypotheses, and splitting |

Native Mac speech measures all main-slide notes at 227.953 seconds (3:48). The complete recording, with fifteen two-second pauses, measures 257.953 seconds (4:18). All 16 main slides are included; the Appendix divider and five backup slides are excluded. This is within the course’s 3–5 minute range and the preferred 4:40 limit. Actual delivery may differ.

Run `scripts/time_presentation.py` to regenerate speech and per-slide timings from the current deck up to the Appendix divider. Audio stays in the ignored artifacts directory.

## Response to faculty feedback

The introduction connects epigenetics from Professor Aziz’s course to epitranscriptomics. Slide 1 separates DNA/histones and RNA with a dotted line. The left side uses the NIH public-domain epigenetics PNG, cropped to the histone-modification panel and displayed in grayscale; the custom histone drawing is removed. The right side uses LadyofHats’s public-domain Wikimedia translation SVG (displayed in grayscale; source file unchanged). The extra RNA-and-tags schematic and arrow are removed; both pictures have visible linked source credits. Slide 2 is titled “What is mRNA methylation?” and labels the illustrated example “m6A”. It follows the user’s sketch: a single illustrative `C U A G C` sequence along the bottom with the central A’s N6-methylated base portion enlarged above it. Only the methyl group is highlighted. RNA lifetime and protein output are explained orally rather than through an on-slide definition. Slide 3 restores the original recruitment diagram from Git, renamed “How does mRNA get methylated?”, immediately before DRACH. Its diagram illustrates a recruitment route, not a mechanism established by this model. The dashed enlargement leader is not a chemical bond; ribose and phosphate details are omitted. Slide 13 restores the original one-hot encoding and neural-classifier illustration from Git, with current feature/model labels. Its network is schematic, and candidate controls are not confirmed unmethylated sites. The external illustration is documented in [asset sources](../../slides/beyond_drach/assets/SOURCES.md). Slides 7–9 match the earlier top-left headline style. Slides 7 and 8 use one healthy/tumor legend rather than labels below cells, with DRACH written on each RNA line. Slide 7 is titled “What current medicine does” and is qualified as investigational METTL3 inhibition. Slides 7 and 8 share the same crossed-out writer and cell positions, while slide 8 adds a red warning tint to healthy cells without depicting proven toxicity. Slide 9 reuses the complete slide-3 mechanism, including intermediate recruitment factors. A cross blocks the RBM15–U-rich RNA interaction; the writer remains intact and a question mark indicates the hypothesized methylation outcome. Slide 10 presents “Q:” and the research question without repeating the chemical definition. Slide 12 keeps the candidate-control label separate from its Atlas explanation. Local targeting might offer greater selectivity, but shared targets in healthy cells and delivery remain concerns. Our HeLa comparison does not test intervention efficacy, safety, or cell proliferation.

The controls are explained directly: nearby sites matched on gene, strand, region, and exact motif, absent from the downloaded Atlas. Their true methylation status is unknown. There are 1,917 matched pairs after preparation.

The main talk retains sequence contributions as its research goal and the coefficient map as an initial inspection. Appendix slide 21 gives the interpretation path: check whether a model pattern repeats across held-out genes, compare with known binding motifs and independent protein-binding data, then propose a base-changing experiment with a methylation readout. These steps would test a mechanistic hypothesis; an attribution map or motif match alone would not prove it.

Published background examples (not findings from this dataset): [Patil et al., 2016](https://www.nature.com/articles/nature19342) demonstrated recruitment of the methylation complex by RNA-binding proteins; [Barbieri et al., 2017](https://www.nature.com/articles/nature24678) linked METTL3-dependent translation control to myeloid leukemia. A [site-directed modification-blocking study](https://www.nature.com/articles/s41551-026-01746-z) provides experimental precedent for local RNA targeting, not proof of our proposed RBM15 mechanism or cancer-specific safety.

## Figures and interpretation

Slide 6 duplicates the reader-outcomes diagram, uses a thick gold rectangle to highlight RNA persistence, and restores the former cancer-slide background (`cancer_cell_bg.jpg`) with its dark overlay. “Cancer can exploit this system” introduces published IGF2BP/MYC examples, not a universal cancer mechanism or a finding from this project. The original reader-outcomes slide 5 remains unchanged.

Slide 5 introduces reader-dependent outcomes before the writer-inhibition motivation. Stabilizing IGF2BP proteins ([Huang et al., 2018](https://www.nature.com/articles/s41556-018-0045-z)) and decay-promoting YTHDF2 ([Wang et al., 2014](https://www.nature.com/articles/nature12730)) are examples behind the two generic reader labels. Protein-output consequences are qualified, and the diagram is biological background, not a result of this project.

Slide 11 is titled “Data from m6A-Atlas”; its displayed counts describe the selected HeLa cohort, not all Atlas records. The source for current metrics is the corrected dataset, saved runs, and [analysis Q&A](2026-10-01_analysis_qa.md). Slide 14 reports pooled gene-grouped AUROC and average precision for four models. Balanced accuracy and the mean-pooled Nucleotide Transformer logistic probe are omitted for presentation clarity; the underlying results remain unchanged. The AUROC column is defined as the area under the receiver operating characteristic curve; random ranking gives 0.50. Pretrained Nucleotide Transformer weights stay unchanged while the downstream classifier trains.

Slide 15, “Which nearby bases influence the model?”, reuses the original notebook-04 heatmap unchanged. The ambiguity-code panel summarizes signs of the same mean ordinary-fold logistic coefficients at −10 through +10. Positive and negative rows are separate, and the central DRACH letters are the known reference. Each code’s font size is proportional to its strongest absolute mean coefficient, on one common linear scale across both rows and all flanking positions. Central DRACH stays fixed-size. Individual base magnitudes within a group are still lost. The panel is labeled “Signed model weights—not a discovered motif”; neither size nor sign implies statistical significance, an inferred consensus motif, or causal inhibition. Check fold consistency and correlated features before biological claims. Regenerate the image assets with `scripts/render_presentation_assets.py`.

Slide 16 uses the user-provided Jmol image as an illustration. [RNAfold](https://viennarna.readthedocs.io/en/latest/man/RNAfold.html) can provide secondary structure and pairing probabilities. Per-base unpaired probabilities follow from these, while regional accessibility requires the appropriate calculation. [RNAComposer](https://rnacomposer.cs.put.poznan.pl/help) builds three-dimensional models using secondary-structure information. Predicted structure is a representation derived from sequence, not independent experimental evidence. Transcript/isoform choice and input context must be chosen carefully because the current genomic windows do not all represent mature RNA.

## Questions and deliverables

Use appendix slide 22 to explain label stratification and gene grouping. Region distributions are checked afterward, and gene counts are not forced equal.

The separate progress report is due 24 October: 3–5 pages, at most 1,500 words and five figures excluding references. It requires title, abstract, introduction, methods, preliminary results, conclusion/next steps, and references. This slide update does not create that report or the later 500–1,000-word peer reviews.
