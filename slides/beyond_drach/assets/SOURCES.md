# External illustration sources

## Epigenetics / histone modification

- Local original: `epigenetic_mechanisms_nih.png` (2187 × 1488 pixels).
- Title: *Epigenetic mechanisms*.
- Author: National Institutes of Health.
- Source: https://commons.wikimedia.org/wiki/File:Epigenetic_mechanisms.png
- Download: https://upload.wikimedia.org/wikipedia/commons/f/fc/Epigenetic_mechanisms.png
- License: public domain (US federal government work), as documented on the source page.
- Retrieved: 2026-10-19.
- The source PNG is unchanged. Slides 2 and 3 use an SVG viewport to crop its histone-modification panel (`1340 765 780 465`) and display it in grayscale. This is a raster source, not vector artwork; an SVG container does not make the image vector.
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
- This diagram illustrates translation, not m6A-dependent changes or experimental results. The extra tagged-RNA schematic and arrow have been removed. Both source illustrations have visible, linked author/title/public-domain credits on slide 3.

## Sequence context on the m6A slide

Slide 4 follows the user’s hand-drawn layout: one `C U A G C` sequence runs along the bottom, with an enlargement of the central A’s N6-methylated base portion above it. Only the methyl group is highlighted. The dashed leader is an enlargement callout, not a chemical bond; ribose and phosphate are omitted. This is an illustrative sequence, not a measured sample, inferred motif, or modification of the sourced translation SVG. The chemical-base diagram is presentation-native SVG, not a downloaded image.

## Signed coefficient summary

Slide 18 retains notebook 04’s original heatmap unchanged (SHA256 `4371c9d9f798a33b4b5f614a77cfcba8c77bede11a3892fc54395f74eadb2db6`). `positional_coefficient_codes.png` groups flanking bases by the sign of the mean ordinary-fold logistic coefficient. For each position and sign group, font size is `32 × max(abs(mean coefficient)) / global_max`, where `global_max` is shared across all displayed flanking positions and both signs. Empty groups use a small dot; central DRACH remains a fixed-size reference. Group membership uses a 1e-10 numerical-zero tolerance, not a significance threshold. Codes do not preserve the weights of every included base or establish biological motifs or causal effects. The local renderer is `scripts/render_presentation_assets.py`.
