# Query-anchored union alignment and tree

[Tree PNG](query_anchored.tree.png) · [A3M](query_anchored.a3m) · [Newick](query_anchored.tree.nwk) · [Every protein's source membership](protein_source_membership.tsv) · [NR lineages and overlap](nr_overlap_and_lineage.tsv) · [Intersection counts](source_intersections.json)

Every tip has four aligned square-marker columns: **R** representative-derived passing proteins, **D** full DeepClust search, **C** ClusteredNR, **N** full NR. Filled squares mean present; outlined squares mean absent. R is green, D blue, C orange and N purple; the figure includes a full legend. A3M headers retain explicit plus/minus flags. The tree contains **1978 unique proteins plus the query**. Full NR and full DeepClust share **760 accession/version identifiers**. Counts and all membership combinations are in the intersection JSON.

All NCBI search hits, including those already present in DeepClust, are labelled **GenBank**; their C/N squares show their NCBI search membership. This user-requested source label also includes NCBI RefSeq and PDB records. An accession present in several sets appears once with all membership flags. DeepClust-only full hits have D filled and the other relevant columns outlined; R-only discrepancies have R filled and D outlined. A star marks proteins outside R. The query is blue. R-only proteins are displayed in the union but **never added to the original full-search results**.

Viral lineage is visible next to the accession, omitting the common prefix **Viruses**. Nonviral labels show organism and broad group only. Full lineages remain in the TSV; no protein titles or taxon IDs are included in displayed labels or lineage tables.

The exact accession/version is compared after removing DeepClust's `NR_` prefix. Different versions remain distinct. Comparisons use primary BLAST subject accessions, not expansion of all alternate NR defline aliases, and do not deduplicate different accessions by sequence.

DeepClust hits retain independent DIAMOND pairwise alignments; R-only records retain their previously validated pairwise A3M rows. NCBI additions use the best native BLAST HSP at E-value strictly below 10. Every retained substring was checked against the full source protein. All rows project onto the same 186 query positions; no MSA algorithm was used. Unaligned flanks are omitted and lowercase insertions excluded from tree inference. Native E-values depend on engine and database size and are not interchangeable. [NCBI search rows](ncbi_search_alignments.tsv) preserve both searches separately; [DeepClust scores](protein_membership_and_scores.tsv) are unchanged.

FastTree 2.1.4, JTT+CAT20, seed 42, SH-like local supports; unrooted tree with arbitrary drawing origin. Short, partial local alignments limit evolutionary interpretation. See complete.json for checksums and validation.
