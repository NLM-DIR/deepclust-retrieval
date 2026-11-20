# S_fiordicum_EVE results

[Alignment PNG](../alignments/S_fiordicum_EVE_full_pairwise/query_columns.conserved.png) · [Intersection PNG](../alignments/S_fiordicum_EVE_full_pairwise/source_intersections.png) · [Final tree PNG](../alignments/S_fiordicum_EVE_full_pairwise/query_anchored.tree.png) · [Scientific report PDF](../reports/S_fiordicum_EVE_report.pdf)

Only the final combined tree is retained. It includes the query and all selected
proteins from representative-expanded DeepClust (R), full DeepClust (D),
ClusteredNR (C) and full NR (N). The 331 R proteins remain in this combined
alignment and in its membership table; a separate R-only tree is unnecessary.

| Directory | Contents |
|---|---|
| [Final results](../alignments/S_fiordicum_EVE_full_pairwise/README.md) | Combined A3M, Newick, tree, full-alignment and intersection PNGs; per-protein memberships, scores, lineages and validation. Its README describes every immediate file. |
| [Provenance](../alignments/S_fiordicum_EVE_full_pairwise/provenance/README.md) | Analysis, plotting and report scripts, explicit configuration and NCBI search/validation records. Its README describes every file, required external inputs and publication instructions. |

## Report files

| File | Contents |
|---|---|
| [S_fiordicum_EVE_results.md](S_fiordicum_EVE_results.md) | This directory guide. |
| [S_fiordicum_EVE_report.md](S_fiordicum_EVE_report.md) | Concise scientific report in editable Markdown. |
| [S_fiordicum_EVE_report.pdf](../reports/S_fiordicum_EVE_report.pdf) | Rendered report, intersection diagram, full alignment and final tree. The tall tree spans consecutive plates so accession labels remain readable. |

A3M preserves the query-projected sequence alignment; Newick is for tree software;
PNG is for viewing. TSV files retain the underlying observations, while JSON
records validation and provenance. These formats have different uses rather than
representing multiple result versions. Full protein sequences and raw search
inputs remain in the external analysis storage identified by the receipt.

The superseded 331-protein tree, 70-member example alignment, duplicate text
views and one-time redraw migration were removed from the current repository.
Git history retains the earlier versions. Source caches and farm outputs were
not deleted by this repository cleanup.
