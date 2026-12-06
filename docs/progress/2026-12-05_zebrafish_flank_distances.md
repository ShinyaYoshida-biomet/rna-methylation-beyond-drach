# Distances and CNN contributions of four zebrafish DRACH-flanking motifs

On the released DeepM6ASeq zebrafish test split, four motif matrices previously
showed higher hit rates in positive windows after Holm correction. We used the
same 1,243 positive/control pairs matched by DRACH five-mer and window position.
The positive anchor comes from the FASTA header and the control anchor is a
matched DRACH candidate. The CNN predicts whether a 101-nt window contains m6A.

| Side | Matrix consensus | Positive hits / windows | Gap in nt, median [Q1, Q3] | Median hit center relative to A | Mean logit drop, positive / control | Positive windows with a drop |
|---|---|---:|---:|---:|---:|---:|
| 5′ | ACAA | 169 / 156 | 6 [2, 12] | −10.5 | 0.334 / 0.271 | 88.5% |
| 3′ | AUGA | 186 / 162 | 8.5 [4, 12] | +13 | 0.183 / 0.166 | 77.8% |
| 3′ | CAAA | 196 / 176 | 7 [4, 12.25] | +11.5 | 0.302 / 0.089 | 81.2% |
| 3′ | ACCC | 152 / 140 | 8 [4.75, 13] | +12.5 | 0.333 / 0.216 | 89.3% |

The gap counts bases between the nearest edges of DRACH and the matrix hit.
Adjacent motifs have a gap of zero. A four-base hit inside a 20-base flank
permits gaps from 0 to 16 nt. These descriptive distances span broad ranges.
A claim of preferred spacing would require a positional null comparison.

We rescanned the two flanks with the original training-control background,
motif matrices and cutoffs. The number of hit windows reproduced every saved
positive and control hit rate. Distances include all qualifying occurrences.
For each hit, we replaced its four bases with every four-mer below that
matrix's cutoff at the same position, leaving the rest of the sequence fixed.
We subtracted the mean replacement logit from the observed logit, then averaged
within each window before averaging across windows. The effect measures model
sensitivity to those substitutions. Other overlapping sequence features can
also change. These test windows previously informed the selection of the four
motifs, so this follow-up is descriptive.

## Protein interpretation

The midterm presentation used **RBP** for RNA-binding protein and discussed
**RBM15**, which can recruit the m6A writer. Human iCLIP found U-rich sequences
at RBM15/RBM15B binding sites. The four consensus sequences here show little
resemblance to that preference. Protein occupancy at the zebrafish sites
remains unknown. [Patil et al., Nature (2016)](https://www.nature.com/articles/nature19342)

**ACCC** supplies a specific lead for **PCBP2**. A crystal structure of the
human PCBP2 KH1 domain used RNA containing AACCCU repeats, which include the
ACCC sequence. Direct binding at our zebrafish hits and a role in methylation
would each require independent evidence. ACAA, AUGA and CAAA also remain
unassigned. [Du et al., RNA (2007)](https://pmc.ncbi.nlm.nih.gov/articles/PMC1894928/)

## Reproducing the follow-up

Export the matched anchor table from the zebrafish anchor audit, the enrichment
table and both raw ChIPMunk outputs from the flank enrichment run, and the
saved checkpoint from the zebrafish CNN benchmark. In an empty output folder
with those files, set the environment variable `rna_repo` to the absolute
repository path and run:

```bash
PYTHONPATH="$rna_repo" uv run --locked --project "$rna_repo" python \
  -m src.motifs.zebrafish_hit_distances anchors.tsv flank_enrichment.tsv \
  five.txt three.txt model.pt
```

The command writes per-occurrence distances and logit differences to
`hits.tsv` and per-class summaries to `summary.tsv`. The input tables
and checkpoint are local research artifacts.
