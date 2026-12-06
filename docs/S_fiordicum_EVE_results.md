# S_fiordicum_EVE results

[Alignment PNG](../alignments/S_fiordicum_EVE_full_pairwise/query_columns.conserved.png) · [Intersection PNG](../alignments/S_fiordicum_EVE_full_pairwise/source_intersections.png) · [Final tree PNG](../alignments/S_fiordicum_EVE_full_pairwise/query_anchored.tree.png) · [Scientific report PDF](../reports/S_fiordicum_EVE_report.pdf)

The full-set combined tree includes the query and all selected
proteins from representative-expanded DeepClust (R), full DeepClust (D),
ClusteredNR (C) and full NR (N). The 331 R proteins remain in this combined
alignment and in its membership table; a separate R-only tree is unnecessary.

Additional GDNQ subsets preserve these full-set results: a gap-free coverage
subset and an xD[DN]x motif subset, each with its own newly inferred tree. The existing
scientific PDF describes the full set; subset methods and validation are in
the linked subset directory guides.

| Directory | Contents |
|---|---|
| [Final results](../alignments/S_fiordicum_EVE_full_pairwise/README.md) | Combined A3M, Newick, tree, full-alignment and intersection PNGs; per-protein memberships, scores, lineages and validation. Its README describes every immediate file. |
| [MGnify extension](../alignments/S_fiordicum_EVE_full_pairwise/mgnify/README.md) | Motif-filtered full tree and alignment with two newly added MGnify proteins, motif decisions, positions and the two retained protein/contig FASTAs. |
| [Gap-free GDNQ subset](../alignments/S_fiordicum_EVE_full_pairwise/gdnq_covered/README.md) | 1,851 proteins plus query; new FastTree and separate alignment/tree PNGs. |
| [xD[DN]x motif subset](../alignments/S_fiordicum_EVE_full_pairwise/gdnq_exact/README.md) | 1,838 proteins plus query; updated in place from exact GDNQ, adding 106 proteins, with its own alignment/tree PNGs. |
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
