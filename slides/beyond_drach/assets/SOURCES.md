# Presentation asset sources

## Epigenetics / histone modification

- Local original: `epigenetic_mechanisms_nih.png` (2187 × 1488 pixels).
- Title: *Epigenetic mechanisms*.
- Author: National Institutes of Health.
- Source: https://commons.wikimedia.org/wiki/File:Epigenetic_mechanisms.png
- Download: https://upload.wikimedia.org/wikipedia/commons/f/fc/Epigenetic_mechanisms.png
- License: public domain (US federal government work), as documented on the source page.
- Retrieved: 2026-10-19.
- The source PNG is unchanged. Slides 2–4 use an SVG viewport to crop its histone-modification panel (`1340 765 780 465`) and display it in grayscale. This is a raster source, not vector artwork; an SVG container does not make the image vector.
- The panel is a background illustration of histone modification, not a result from this project or a universal rule that any histone modification activates transcription.

### Reviewed but not used

`histone_modifications_mariuswalter_arrow303.svg`: *Histone modifications.svg*, Mariuswalter / Arrow303, https://commons.wikimedia.org/wiki/File:Histone_modifications.svg, CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/). Original downloaded unchanged for inspection; not displayed in the deck because the residue map is too dense for the introduction. Attribution and license apply to this source SVG; no adaptation was made.

## Ribosome translation

- Local original: `ribosome_mrna_translation_ladyofhats.svg`
- Title: *Ribosome mRNA translation en.svg*
- Author: LadyofHats, with subsequent Wikimedia contributors.
- Source: https://commons.wikimedia.org/wiki/File:Ribosome_mRNA_translation_en.svg
- Download: https://upload.wikimedia.org/wikipedia/commons/b/b1/Ribosome_mRNA_translation_en.svg
- License: public domain, released by the author; see the source page.
- Retrieved: 2026-10-19.
- The downloaded SVG is retained unchanged. The presentation displays it with a CSS grayscale filter on white to reserve accent color for chemical modifications. It is a source illustration, not an original drawing by this project.
- Slide 4 overlays an unfilled coral SVG rectangle on the mRNA label and exposed strand, using source viewBox coordinates `x=5, y=278, width=255, height=99`. This is a presentation overlay, not a source-image edit. Slide 3 retains the unmarked image.
- This diagram illustrates translation, not m6A-dependent changes or experimental results. The extra tagged-RNA schematic and arrow have been removed. Both source illustrations have visible, linked author/title/public-domain credits on slides 3 and 4.

## Sequence context on the m6A slide

Slide 5 follows the user’s hand-drawn layout: one `C U A G C` sequence runs along the bottom, with an enlargement of the central A’s N6-methylated base portion above it. Only the methyl group is highlighted. The dashed leader is an enlargement callout, not a chemical bond; ribose and phosphate are omitted. This is an illustrative sequence, not a measured sample, inferred motif, or modification of the sourced translation SVG. The chemical-base diagram is presentation-native SVG, not a downloaded image.

## Signed coefficient summary

Slide 19 retains notebook 04’s original heatmap unchanged (SHA256 `4371c9d9f798a33b4b5f614a77cfcba8c77bede11a3892fc54395f74eadb2db6`). `positional_coefficient_codes.png` groups flanking bases by the sign of the mean ordinary-fold logistic coefficient. For each position and sign group, font size is `32 × max(abs(mean coefficient)) / global_max`, where `global_max` is shared across all displayed flanking positions and both signs. Empty groups use a small dot; central DRACH remains a fixed-size reference. Group membership uses a 1e-10 numerical-zero tolerance, not a significance threshold. Codes do not preserve the weights of every included base or establish biological motifs or causal effects. The local renderer is `scripts/render_presentation_assets.py`.

## Disease-relevance transition

Slide 10 reuses the existing `cancer_cell_bg.jpg` asset in grayscale beside presentation-native RNA/question-mark SVG. It is a biological illustration, not microscopy or patient data. The original deck attributed the background to `g-cg.jp`; this reuse does not establish a new license or a more specific image source. The cited Huang et al., 2018 paper supports a published disease-relevant example, not findings from this project.

## Saved notebook figures — appendix slides 23–26 and 28–30

Extracted on 2026-10-20 directly from the notebooks’ embedded `image/png` outputs. Files are byte-identical to those outputs; no plotting code, training, or notebook execution was rerun. Cell and output indices below are **zero-based**, counting every cell/output, including Markdown cells and non-image outputs. These are project figures, not external illustrations. They preserve the notebooks’ original colors, labels, and resolution. Figure-specific interpretation limits are in the [presentation guide](../../../docs/progress/2026-10-19_midterm_presentation.md).

| Slide | PNG asset | Notebook | Cell | Output | SHA256 |
|---|---|---|---:|---:|---|
| 23 | `appendix_control_matching.png` | `01_positive_negative_genome_browser.ipynb` | 3 | 0 | `4b9c6890c335e545be994003c693237e74ec1980c522d133014cf586000598fc` |
| 24 | `appendix_dataset_profile.png` | `01_positive_negative_genome_browser.ipynb` | 9 | 2 | `d5835f016221e76fa977fb079628ef08185ab37e70c346b6655c22f7df70ca2f` |
| 25 | `appendix_base_frequencies.png` | `03_embedding_qc.ipynb` | 6 | 0 | `6a5db4d7c0183c6b02adece2c0405cd2d9252d79a965b9e22a12cf7b5109f01f` |
| 26 | `appendix_transformer_architecture.png` | `04_baseline_model_comparison.ipynb` | 3 | 0 | `a22fed59b4d0c5ebeeebee47000ca97c36405818f0313df1deb4a3a3c22dcd6b` |
| 28 | `appendix_motif_sensitivity.png` | `04_baseline_model_comparison.ipynb` | 9 | 1 | `3a6f6bb9ffe1242d33f594377f88e78b1274ec78d90cac4808bd672bf54cb4a0` |
| 29 | `appendix_model_comparison.png` | `04_baseline_model_comparison.ipynb` | 5 | 2 | `581c3b2feb972617e3e1d27efedb3b7f086a637040197f8294b609a08deed90c` |
| 30 | `appendix_probability_quality.png` | `04_baseline_model_comparison.ipynb` | 12 | 0 | `0c85a433114b8c2391ba196436708e25f520da9ba764f3555c910e5d544ccb25` |

## Complete neural-network diagram — appendix slide 27

Presentation-native SVG in `index.html`, created on 2026-10-20 from the actual implementation, not from an external illustration or a newly run experiment. The notebook’s original overview remains on slide 26. Sources: `src/embeddings/create_nucleotide_transformer_embeddings.py` (official tokenizer, full model, final encoder hidden states), `src/experiments/run_embedding_attention_mlp.py` (`TokenAttentionMLP`), `configs/embeddings/nucleotide_transformer_v2_50m_tokens.toml`, and `configs/experiments/nt_v2_50m_attention_mlp_group_gene.toml`. The saved embedding manifest confirms 22 × 512 vectors per sequence. The metrics refer to `nt_v2_50m_attention_mlp__sgkf_gene5_seed42__23f0ef3c`: AUROC 0.5733728284 and average precision 0.5522707912, rounded on the slide. Encoder weights stay fixed; position vectors, normalization, projection, attention, and the classification multilayer perceptron train. Activation, normalization and dropout details are documented in the guide; no learned attention weights are presented as causal biological explanations.
