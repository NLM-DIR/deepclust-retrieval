# Exact-GDNQ alignment and tree

[Tree PNG](query_anchored.tree.png) · [Alignment PNG](query_columns.conserved.png) · [A3M](query_anchored.a3m) · [Newick](query_anchored.tree.nwk) · [Full results](../README.md)

Retains **1,732 proteins plus S_fiordicum_EVE** whose four aligned residues at
query positions **116–119 are exactly GDNQ**. It excludes 246 original proteins:
127 have a gap at one or more positions, and 119 have substitutions without
gaps. Exact matching concerns these four query-aligned columns; all original
lowercase insertion residues remain in A3M.

The alignment retains all **186 query positions**, original headers and retained
sequence strings. FastTree 2.1.4 was rerun on these 1,733 rows using JTT+CAT20 and seed 42,
with lowercase insertions omitted from inference. This is an independently
inferred, unrooted tree, not a pruning of either larger tree. The alignment
and its PNG follow this exact subset’s own tree order. The query is row
**437 of 1,733**. Conservation is recalculated across 1,732
proteins, excluding the query. The four motif positions are 100% conserved
by the selection rule, not independent evidence of conservation.

## Files

| File | Contents |
|---|---|
| README.md | Exact-match rule, inference/ordering method and this inventory. |
| query_anchored.a3m | Exact-GDNQ subset; all retained A3M characters and headers unchanged. |
| query_columns.conserved.png | Separate alignment PNG in its own tree order; query and conserved residues highlighted. |
| query_anchored.tree.nwk | Independently inferred topology, branch lengths and local support for 1,733 tips. |
| query_anchored.tree.png | Exact-GDNQ tree with family colors, names, source-membership squares, hit-strength bars and highlighted query. |
| tree.log | FastTree inference and convergence diagnostics. |
| query_position_conservation.tsv | Recomputed counts/frequencies at every query position. |
| plot_config.json | Explicit own-tree path, exact-membership check and filter caption. |
| complete.json | Counts, input/output hashes, ordering-tree fingerprint and retained-row validation. |

The complete filter decisions are in
[filter_decisions.tsv](../gdnq_covered/filter_decisions.tsv). The one-time
procedure and its configuration are [documented here](../provenance/README.md#gdnq-subsets).

Hit-strength bars retain min–max scaling across the selected proteins, with
the query fixed at 1.0. Full-set and gap-free-subset figures remain unchanged.
