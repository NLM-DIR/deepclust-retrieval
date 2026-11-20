[Results directory guide](../../docs/S_fiordicum_EVE_results.md) · [Full report PDF](../../reports/S_fiordicum_EVE_report.pdf)

# Query-anchored union alignment and tree

[Alignment PNG](query_columns.conserved.png) · [Intersection PNG](source_intersections.png) · [Tree PNG](query_anchored.tree.png) · [A3M](query_anchored.a3m) · [Newick](query_anchored.tree.nwk) · [Every protein's source membership](protein_source_membership.tsv) · [NR lineages and overlap](nr_overlap_and_lineage.tsv) · [Intersection counts](source_intersections.json)

Each shaded row connects a branch endpoint, four square-marker columns, a 0–1 hit-strength bar, accession, taxonomy and protein name. Every tip has four aligned square-marker columns: **R** representative-derived passing proteins, **D** full DeepClust search, **C** ClusteredNR, **N** full NR. Filled squares mean present; outlined squares mean absent. R is green, D blue, C orange and N purple; the figure includes a full legend. A3M headers retain explicit plus/minus flags. The tree contains **1978 unique proteins plus the query**. Full NR and full DeepClust share **760 accession/version identifiers**. Counts and all membership combinations are in the intersection JSON.

All NCBI search hits, including those already present in DeepClust, are labelled **GenBank**; their C/N squares show their NCBI search membership. This user-requested source label also includes NCBI RefSeq and PDB records. An accession present in several sets appears once with all membership flags. DeepClust-only full hits have D filled and the other relevant columns outlined; R-only discrepancies have R filled and D outlined. A star marks proteins outside R. The query has a full-width yellow highlight, a red star and a bold QUERY label; it is row 604 of 1979 in the tree. All 331 R proteins are present in D. The combined visualization does not modify the original full-search output.

Accession, taxonomy and protein name are displayed on one line. Viral lineages begin at the officially ranked family, obtained from NCBI Taxonomy; unassigned families are labelled explicitly. Nonviral labels show organism and broad group only. Full lineages remain in the TSV; protein names use cached NCBI Protein/product annotations, falling back to the record definition. Taxon IDs are not displayed. Raw definitions and the name source are retained in the lineage table.

The exact accession/version is compared after removing DeepClust's `NR_` prefix. Different versions remain distinct. Comparisons use primary BLAST subject accessions, not expansion of all alternate NR defline aliases, and do not deduplicate different accessions by sequence.

DeepClust hits retain independent DIAMOND pairwise alignments; R-only records retain their previously validated pairwise A3M rows. NCBI additions use the best native BLAST HSP at E-value strictly below 10. Every retained substring was checked against the full source protein. All rows project onto the same 186 query positions; no MSA algorithm was used. Unaligned flanks are omitted and lowercase insertions excluded from tree inference. Native E-values depend on engine and database size and are not interchangeable. [NCBI search rows](ncbi_search_alignments.tsv) preserve both searches separately; [DeepClust scores](protein_membership_and_scores.tsv) are unchanged.

FastTree 2.1.4, JTT+CAT20, seed 42, SH-like local supports; unrooted tree with arbitrary drawing origin. Short, partial local alignments limit evolutionary interpretation. See complete.json for checksums and validation.

Family colors are keyed to the officially ranked NCBI family in `ncbi_family_lineages.tsv`. Accession/taxonomy labels, terminal branches and row guides use matching colors; the figure includes a family legend. Grey means family unassigned, unavailable or nonviral, not shared ancestry. Internal branches are neutral. R/D/C/N square colors retain their separate source meaning.

Hit-strength bars use `(bit score − minimum) / (maximum − minimum)` across all
1,978 non-query proteins. The query is fixed at **1.0** as a reference, not a
measured self-search score. D members use their recorded full-search DIAMOND bit
score; NCBI-only additions use the native BLAST HSP selected for their alignment.
One global scale preserves the existing tree order. These are native search
scores, not probabilities or common-engine rescoring.

## GDNQ-filtered results

[Gap-free GDNQ subset](gdnq_covered/README.md): 1,851 proteins plus the query,
with no gaps at positions 116–119, allowing substitutions. FastTree was rerun
on all 186 query columns. Separate alignment and tree PNGs preserve the full-set
figures above.

[xD[DN]x motif alignment and tree](gdnq_exact/README.md): **1,838 proteins plus
the query**, with x meaning any non-gap residue at positions 116–119. This
replaces the former exact-GDNQ subset at the same URLs, adding 106 proteins.
FastTree was rerun, and the alignment PNG follows its own tree order. Both
subsets retain original A3M residues and insertions; conservation is recalculated.

## Files in this directory

| File or directory | Contents and reason retained |
|---|---|
| [README.md](README.md) | Directory guide, interpretation of the combined tree, and this file inventory. |
| [query_anchored.tree.png](query_anchored.tree.png) | Final combined tree. Family-colored labels/terminal branches, R/D/C/N membership squares, normalized bit-score bars, and highlighted query. |
| [query_anchored.tree.nwk](query_anchored.tree.nwk) | Machine-readable topology, branch lengths and local support for the same 1,979 tips. Retained for tree software. |
| [query_columns.conserved.png](query_columns.conserved.png) | Full monospaced query-position alignment in the exact tree row order, with accessions on the right. Teal consensus-match shading, gold top-ten columns, and the query highlighted at row 604. |
| [query_position_conservation.tsv](query_position_conservation.tsv) | Per-position consensus, coverage, gaps, unknown counts and top-ten flags across all 1,978 proteins, excluding the query. |
| [query_anchored.a3m](query_anchored.a3m) | 1,978 proteins plus the query, projected onto 186 query positions; lowercase insertions and source flags preserved; rows follow the displayed tree order. This is a local-alignment projection, not full protein FASTA. |
| [protein_source_membership.tsv](protein_source_membership.tsv) | One row per union protein; exact ID, R/D/C/N presence, NCBI-source flag and display taxonomy and protein name. Convenient complete membership list. |
| [protein_membership_and_scores.tsv](protein_membership_and_scores.tsv) | 1,638 DeepClust hits; original full-search columns plus independently recomputed pairwise traceback fields. Distinguishes search scores from alignment-export scores. |
| [ncbi_search_alignments.tsv](ncbi_search_alignments.tsv) | All 1,300 retained native BLAST rows: 249 ClusteredNR and 1,051 full NR. Shared accessions can occur in both searches; source column distinguishes them. |
| [nr_added_alignment_scores.tsv](nr_added_alignment_scores.tsv) | The 340 selected native HSPs used for NCBI-only additions to the union, with tree-tip IDs and subject coverage. Records the exact choice when both NCBI searches matched. |
| [nr_overlap_and_lineage.tsv](nr_overlap_and_lineage.tsv) | 1,100 distinct NCBI-hit accessions, their tree-tip IDs, source membership, full/display lineages, official protein names, raw definitions, name sources and search E-values. Includes overlaps with DeepClust. |
| [ncbi_family_lineages.tsv](ncbi_family_lineages.tsv) | Official ranked family and family-onward lineage for 1,061 viral accessions. Empty family means unassigned; colors must not be inferred for other records. |
| [source_intersections.png](source_intersections.png) | Four-set Venn/Euler diagram. Numbers are exclusive region counts; R is nested in D. All counts are checked against the per-protein memberships; areas are schematic. |
| [source_intersections.json](source_intersections.json) | Compact source counts and all nine membership combinations. Deliberately retained as the directly linked, easy-to-read summary of the detailed receipt. |
| [complete.json](complete.json) | Canonical scientific validation, input/output fingerprints, DeepClust comparison, combined-set counts and plot settings. External input paths identify the original run. |
| [ncbi_shared_sequence_validation.json](ncbi_shared_sequence_validation.json) | Exact full-protein comparisons for 760 full-NR/DeepClust and 71 ClusteredNR/DeepClust shared accessions; no sequence conflicts. |
| [commands.json](commands.json) | Recorded DIAMOND traceback and FastTree commands. These are alignment-export commands, not the original 896-shard search launcher. |
| [tree.log](tree.log) | Final combined FastTree inference diagnostics, model and likelihood information; retained to audit the Newick, not as a progress report. |
| [report_validation.json](report_validation.json) | PDF checksum and inclusion/coverage checks for the intersection diagram, full alignment and final tree. The source commit identifies the result version embedded in the PDF. |
| [gdnq_covered/](gdnq_covered/README.md) | Gap-free motif coverage subset, new FastTree, alignment/tree PNGs and per-protein filter decisions. |
| [gdnq_exact/](gdnq_exact/README.md) | Current xD[DN]x motif alignment and independently inferred tree; retained directory name preserves existing links. |
| [provenance/](provenance/README.md) | [Scripts, configuration and NCBI validation records](provenance/README.md); its README describes every contained file and execution limits. |

## Scope of counts

`full_proteins` and `deepclust_comparison` in the receipt refer to the 1,638 D hits. `rows_including_query` and `outside_repr_set` refer to the 1,978-protein union plus query: 1,647 union proteins are outside R, whereas 1,307 D proteins are outside R. These are different sets. The zero missing-R count is stored directly in the receipt.


## Combined first- and second-day proteins

[New combined tree + alignment](combined_days_motif.tree.png) · [Methods, counts and file guide](combined_days_motif.README.md)

This separate analysis contains 3,050 motif-passing proteins plus both queries,
including 1,214 NEW second-day proteins. It uses the first query as the alignment
reference, one uniform DIAMOND parameter set, and xD[DN]x filtering afterward.
Both queries are retained regardless of motif. Existing results above remain
unchanged. Every `combined_days_motif.*` file is described in its linked guide.

## Full-hit protein-to-contig table

[Table, FASTA and mapping details](protein_contigs.README.md) cover all 1978 proteins with E-value ≤10, without motif filtering.

## First-day-only motif figure

[Joined tree + alignment](first_day_motif.tree.png) · [Methods and files](first_day_motif.README.md). Contains 1,836 proteins plus S_fiordicum_EVE, with no second-day-only additions or second query.
