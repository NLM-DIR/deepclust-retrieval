# Exact-GDNQ alignment

[Alignment PNG](query_columns.conserved.png) · [A3M](query_anchored.a3m) · [Gap-free subset tree](../gdnq_covered/query_anchored.tree.png) · [Full results](../README.md)

Retains **1,732 proteins plus S_fiordicum_EVE** whose four aligned residues at
query positions **116–119 are exactly GDNQ**. It excludes 246 original proteins:
127 have a gap at one or more positions, and 119 have substitutions without
gaps. Exact matching concerns these four query-aligned columns; all original
lowercase insertion residues remain in A3M.

The alignment retains all **186 query positions**, original headers and retained
sequence strings. It follows the relative order in the newly inferred gap-free
GDNQ tree; no separate tree inference was requested for this exact subset.
The query is row **460 of 1,733**. Conservation is recalculated across 1,732
proteins, excluding the query. The four motif positions are 100% conserved
by the selection rule, not independent evidence of conservation.

## Files

| File | Contents |
|---|---|
| README.md | Exact-match rule, ordering method and this inventory. |
| query_anchored.a3m | Exact-GDNQ subset; all retained A3M characters and headers unchanged. |
| query_columns.conserved.png | Separate alignment PNG in relative gap-free-tree order; query and conserved residues highlighted. |
| query_position_conservation.tsv | Recomputed counts/frequencies at every query position. |
| plot_config.json | Explicit ordering-tree path, subset-order flag and filter caption. |
| complete.json | Counts, input/output hashes, ordering-tree fingerprint and retained-row validation. |

The complete filter decisions are in
[filter_decisions.tsv](../gdnq_covered/filter_decisions.tsv). The one-time
procedure and its configuration are [documented here](../provenance/README.md#gdnq-subsets).
