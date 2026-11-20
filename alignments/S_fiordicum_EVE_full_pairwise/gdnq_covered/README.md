# Gap-free GDNQ-region subset

[Tree PNG](query_anchored.tree.png) · [Alignment PNG](query_columns.conserved.png) · [A3M](query_anchored.a3m) · [Newick](query_anchored.tree.nwk) · [xD[DN]x alignment and tree](../gdnq_exact/README.md) · [Full results](../README.md)

Retains **1,851 proteins plus S_fiordicum_EVE**, removing 127 of the original
1,978 proteins. Every retained protein has a non-gap residue at each query
position **116–119**, where the query is GDNQ. Substitutions are allowed; 119
retained proteins differ from GDNQ. This is coverage filtering of the existing
pairwise alignment, not a new sequence search or realignment.

All **186 query columns**, original headers and A3M lowercase insertions remain.
FastTree 2.1.4 was rerun from these retained rows (JTT+CAT20, seed 42; unrooted,
SH-like local supports). The tree is newly inferred, not pruned from the full
result. Lowercase insertion residues are excluded from tree inference and PNG
display, as in the full analysis. Both PNGs follow the new tree order; the query
is row **568 of 1,852**. Conservation is recalculated across the 1,851 proteins,
excluding the query. Gaps elsewhere are allowed.

Tree colors, R/D/C/N membership squares, protein names and highlighted query
follow the full-set figure. Hit-strength bars use the retained proteins' native
bit scores, min–max normalized to 0–1; the query is fixed at 1.0 as a reference.
All full-set figures and source observations remain unchanged.

## Files

| File | Contents |
|---|---|
| README.md | Selection rule, methods and this inventory. |
| query_anchored.a3m | Gap-free subset in the newly inferred tree order; unchanged retained sequence strings and headers. |
| query_anchored.tree.nwk | Fresh FastTree topology, branch lengths and local supports for 1,852 tips. |
| query_anchored.tree.png | New subset tree with family/source annotations and hit-strength bars. |
| query_columns.conserved.png | Separate subset alignment, conserved residues highlighted, ordered by the new tree. |
| query_position_conservation.tsv | Recomputed counts and frequencies for all 186 query positions. |
| filter_decisions.tsv | Every original protein, source membership/name, its residues at 116–119, and gap-free/exact-GDNQ/xD[DN]x filter flags; also identifies every excluded protein. |
| tree.log | FastTree model, likelihood and convergence diagnostics. |
| plot_config.json | Explicit alignment-rendering paths and subset caption; external paths identify the original rendering location. |
| complete.json | Counts, checksums, command, score scale and validation that retained rows and the full-set artifacts were unchanged. |

Procedure: [filter_gdnq.py](../provenance/filter_gdnq.py), with explicit
[gdnq_filter.json](../provenance/gdnq_filter.json). It reuses the documented tree
and alignment renderers. Original score and taxonomy tables stay in the parent
directory instead of being duplicated here.
