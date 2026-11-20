# xD[DN]x motif alignment and tree

[Tree PNG](query_anchored.tree.png) · [Alignment PNG](query_columns.conserved.png) · [A3M](query_anchored.a3m) · [Newick](query_anchored.tree.nwk) · [Full results](../README.md)

The current filter is **xD[DN]x at query positions 116–119**, replacing exact
GDNQ. Here x means any non-gap residue: position 117 must be D and position 118
must be D or N. The directory name is retained so the existing URLs keep working.
Matching concerns the four query-aligned columns; original lowercase insertions
remain in A3M.

Retains **1,838 proteins plus S_fiordicum_EVE**, adding **106** to the 1,732
exact-GDNQ proteins without removing any of them. Added motifs are **ADNQ: 101;
GDNV: 2; GDNH: 2; GDNI: 1**. No xDDx matches were observed at these positions.
Of the original 1,978 proteins, 140 are excluded: 127 have a gap in the motif
columns and 13 have a gap-free sequence that does not match the pattern.

All **186 query positions**, original headers and retained sequence strings
are preserved. FastTree 2.1.4 was rerun on the 1,839 rows using JTT+CAT20 and
seed 42, omitting lowercase insertions from inference. This is an independently
inferred, unrooted tree. The alignment and PNG follow this subset’s own tree
order; the query is row **492 of 1,839**. Conservation is recalculated across 1,838 proteins, excluding the query;
conservation at motif positions is affected by this selection rule.

## Files

| File | Contents |
|---|---|
| README.md | Current motif rule, added counts, inference method and this inventory. |
| query_anchored.a3m | Current xD[DN]x subset; retained A3M characters/headers unchanged, rows ordered by its tree. |
| query_columns.conserved.png | Current subset alignment PNG with query and conserved residues highlighted. |
| query_anchored.tree.nwk | Fresh topology, branch lengths and local support for 1,839 tips. |
| query_anchored.tree.png | Current motif tree with family colors, names, source squares, score bars and highlighted query. |
| tree.log | FastTree inference and convergence diagnostics. |
| query_position_conservation.tsv | Recomputed counts/frequencies for all 186 query positions. |
| plot_config.json | Explicit own-tree path, exact-membership check and current filter caption. |
| complete.json | Counts, checksums, command, validation and additions relative to the previous exact-GDNQ subset. |

[Filter decisions](../gdnq_covered/filter_decisions.tsv) list every original
protein with its four residues and all selection flags. `added_by_pattern`
identifies the 106 additions; `exact_motif` still means exact GDNQ.
[Procedure and configuration](../provenance/README.md#gdnq-subsets) document
reproduction. Hit-strength bars use min–max scaling across selected proteins,
with the query fixed at 1.0. Full-set and gap-free-subset figures are preserved.
