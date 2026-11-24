# I_unifasciatus_EVE: all-hit alignment and tree

[Tree PNG](query_anchored.tree.png) · [Alignment PNG](query_columns.conserved.png) · [A3M](query_anchored.a3m) · [Full protein FASTA](full_proteins.faa) · [Newick](query_anchored.tree.nwk)

**All 1,973 selected proteins plus the 87-aa query are included. No motif filter
was applied.** The query is highlighted in yellow with a red star, at row 414
of 1,974. Download the tall PNGs and zoom to read individual rows.

The four membership columns are R (163 representative-expanded, individually
confirmed hits), D (377 full DeepClust hits), C (200 ClusteredNR hits), and
N (1,553 full-NR hits), all with source-search E-value strictly below 10. Sets
overlap: a protein appears once by exact accession/version, with every applicable
colored square filled. Distinct accessions are retained even when sequences match.
All 163 R proteins are in D. The full-NR and DeepClust searches share 27 accessions;
their complete protein sequences agree. NCBI hits use the GenBank label, including
RefSeq and PDB records. A star beside a protein marks absence from R.

The D set is the **user-authorized amended result**: 375 original hits plus two
confirmed diagnostic seed-pattern recoveries. It is not a uniformly rerun
377-hit full search; [the amendment receipt](search_amendment.json) preserves
source rows and checksums. Figure construction makes no further search changes.

## Alignment and inference

Each DeepClust protein is aligned independently to the query using exhaustive
DIAMOND traceback. NCBI-only additions use their best native BLAST HSP. Every
retained subject segment was checked against its full protein sequence. Rows
are projected onto all 87 query positions; no multiple-sequence alignment was
performed. Unaligned flanks are omitted. Lowercase insertions remain in A3M;
the PNG and tree use query-position columns only. The full protein FASTA is
separate from these local alignments.

FastTree 2.1.4 uses JTT+CAT20, seed 42, and SH-like local supports. The displayed
tree is unrooted, with an arbitrary drawing origin. Its short, partially covered
87-position input limits evolutionary resolution. Alignment rows follow the
exact displayed tree order. Consensus shading excludes the query; gaps and
unknown residues count against conservation. Gold marks the ten strongest
consensus columns. No proteins were removed for gaps or motif substitutions.

Tree families use official ranked NCBI taxonomy and distinct colors. Labels
start at family for viruses; nonviral labels show organism and broad group.
Protein names follow the lineage. Missing taxonomy stays unassigned. Row bands
and guide lines connect labels, membership squares, score bars and branch tips.
Hit strength is `(bit score - minimum)/(maximum - minimum)` across all proteins;
the query is fixed at 1.0. D uses the original selected DIAMOND score and NCBI-only
rows use their selected native BLAST score. Scores are not probabilities or
common-engine rescoring.

## Files

| File | Contents |
|---|---|
| `query_anchored.tree.png` | Full tree, source squares, family colors, score bars and highlighted query. |
| `query_columns.conserved.png` | Full tree-ordered alignment and per-position coverage/conservation. |
| `query_anchored.a3m` | All independent pairwise projections, retaining insertions and source flags. |
| `query_anchored.tree.nwk` | Machine-readable topology, branch lengths and local support. |
| `full_proteins.faa` | Complete sequences for all 1,973 proteins, using the tree's IDs; excludes the query. |
| `query.faa` | Original 87-aa query. |
| `protein_source_membership.tsv` | R/D/C/N presence, display taxonomy and protein names for every protein. |
| `protein_membership_and_scores.tsv` | Original D search fields and separately labelled traceback fields. |
| `ncbi_search_alignments.tsv` | Both NCBI searches' retained HSPs and source labels. |
| `nr_added_alignment_scores.tsv` | Native HSP selected for each NCBI-only addition. |
| `nr_overlap_and_lineage.tsv` | Exact accession overlap, full/display lineages and name provenance. |
| `ncbi_family_lineages.tsv` | Official ranked families and family-onward lineages. |
| `query_position_conservation.tsv` | Coverage, consensus, gaps and highlighted positions. |
| `source_intersections.json` | Four source sizes and all exclusive membership combinations. |
| `ncbi_shared_sequence_validation.json` | Exact full-sequence checks for shared NCBI/DeepClust accessions. |
| `search_amendment.json` | Provenance of the explicitly authorized two-hit D amendment. |
| `commands.json` | Pairwise traceback and tree command provenance. |
| `tree.log` | FastTree model, likelihood and inference diagnostics. |
| `complete.json` | Input/output fingerprints, counts, scope and validation. |
| [provenance/](provenance/README.md) | Scripts and external configuration; its README explains every file. |

Native ID labels match yesterday's display convention: a shared NCBI/DeepClust
accession retains `NR_`; an NCBI-only addition uses `GenBank_`. The external
retrieval export preserves the combined retrieval list's `NR_` identifiers.
Raw NCBI XML, taxonomy responses, full source databases and diagnostic plots
remain in external analysis storage, referenced by the configuration/receipts.

## Full-hit protein-to-contig table

[Table, FASTA and mapping details](protein_contigs.README.md) cover all 1973 proteins with E-value ≤10, without motif filtering.

## Retrieved nucleotide records

[Nucleotide FASTA path and complete failure report](nucleotide_retrieval.README.md): 1,970 proteins recovered, three unmapped, zero mapped-record sequence failures.
