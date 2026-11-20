# First day only: motif-filtered tree and alignment

[Joined tree + alignment PNG](first_day_motif.tree.png) · [A3M](first_day_motif.a3m) · [Newick](first_day_motif.tree.nwk) · [Full selected sequences](first_day_motif.full_proteins.faa)

**1,836 first-day proteins plus S_fiordicum_EVE**. Second-day-only additions
and I_unifasciatus_EVE are excluded. Proteins shared between days remain because
they were present on the first day. The current xD[DN]x filter at first-query
positions 116–119 is retained.

The first-day proteins retain their uniform DIAMOND alignments from the combined
analysis, byte for byte. FastTree 2.1.4 was rerun with the original JTT+CAT20
settings and seed 42. This is a fresh inference on the smaller set, not a pruned
copy of the combined tree. No FastTree parameter-test variant was substituted.

The 186-column alignment is the last column of the tree PNG, with matching row
centers. R/D/C/N source flags, family colors, protein names, conserved residues
and normalized bit-score bars are retained. The query is highlighted at row 486
and assigned strength 1.0. Consensus is recalculated over the 1,836 proteins,
excluding the query. Lowercase insertions remain in the A3M but are omitted from
the displayed query columns and tree input. The joined image is 4,187 × 36,275
pixels. No separate alignment PNG is generated.

The earlier 1,838-protein motif result used native BLAST projections for some
NCBI proteins. This rerun uses the subsequently approved uniform DIAMOND
projections, retaining 1,836; the difference is documented in the
[combined analysis](combined_days_motif.README.md).

## Files

All files below use the `first_day_motif.` prefix.

| Suffix | Contents |
|---|---|
| `tree.png` | Joined tree, labels/source/score columns and conserved alignment. |
| `tree.nwk`, `tree.log` | New FastTree topology and inference log. |
| `a3m` | Selected pairwise projections, ordered by the new tree. |
| `full_proteins.faa` | Full sequences of the selected 1,836 proteins and query. |
| `membership.tsv`, `scores.tsv` | First-day membership and existing uniform DIAMOND scores. |
| `conservation.tsv` | Recomputed consensus, coverage and highlighted positions. |
| `plot_data.json` | Labels, source memberships, family colors and scores used for rendering. |
| `complete.json` | Inputs, checksums, method, counts and validation. |
| `README.md` | This guide. |

The scoped procedure is [provenance/first_day_motif_build.py](provenance/first_day_motif_build.py)
with [explicit configuration](provenance/first_day_motif.config.json). It reuses
the existing tree/alignment renderers, now supporting either one or two queries.
Run it with `python first_day_motif_build.py --config CONFIG`.
