---
title: "S. fiordicum EVE: full-search comparison"
author: "DeepClust retrieval project"
date: "2026-11-20"
---

# Main result

The 186-residue `S_fiordicum_EVE` query, supplied as an RdRp-domain fragment,
found **1,638 DeepClust protein accessions** in the full search.
Searching representatives, expanding their clusters and rescoring their members
recovered **331 of these accessions (20.21%)**.
All 331 representative-derived hits were present in the full result; **1,307
additional accessions** were found only by the full search.

Adding ClusteredNR and full NR gives **1,978 unique
protein identifiers plus the query** in the final alignment and tree.

# Representative versus full DeepClust

| Measure | Result |
|---|---:|
| Selected representative clusters | 42 |
| Proteins recovered from those clusters | 4,816 |
| Expanded proteins passing individual E-value <10 | 331 |
| Direct full-search accessions | 1,638 |
| Accessions shared by both approaches | 331 |
| Full-search only / representative-derived only | 1,307 / 0 |
| Accession recall relative to full search | 20.21% |
| Distinct full-search protein sequences | 1,223 |
| Distinct representative-derived sequences, all shared | 331 |
| Additional full-search sequences | 892 |
| Exact-sequence recall | 27.06% |

All 1,307 full-only accessions fall outside the 42 selected clusters; none is
explained by failure to retain a passing member of a selected cluster. Thirteen
of these additional accessions encode a sequence already represented in the
331-protein set. Full sequences were retrieved and compared exactly for all
1,638 direct hits, with no sequence-retrieval issues.

A short domain can match a cluster member even when the representative does not
pass the search threshold. If the representative is missed, that cluster is
never expanded. This is a plausible explanation for the loss here, not a
verified diagnosis for every omitted cluster. “Full-only” means found by the
all-protein database search, not full-length alignment coverage. The full search
is a comparison reference; a permissive E-value threshold does not establish
RdRp function for every hit.

# Overlap with NCBI searches

| Search | Hit accessions | Shared with full DeepClust | Shared with representative-derived hits |
|---|---:|---:|---:|
| ClusteredNR | 249 | 71 | 18 |
| Full NR | 1,051 | 760 | 24 |

Full NR contributes **291 accessions absent from the DeepClust hit list**;
**878 DeepClust hits are absent from the full-NR hit list**. All 760 shared
full-NR/DeepClust accessions and all 71 shared ClusteredNR/DeepClust accessions
have identical complete protein sequences in the two sources.

Matching uses exact primary accession/version, removing only DeepClust's `NR_`
source prefix. Alternate identifiers in NR deflines are not expanded; identical
sequences with different accessions remain separate tips. Differences in source
release dates may contribute to the non-overlap, but the exact acquisition date
of DeepClust's NR component has not been established here. Absence from a search
hit list does not establish absence from the entire database.

The four source flags describe search membership: **R** representative-derived
DeepClust, **D** direct full DeepClust, **C** ClusteredNR, **N** full NR.

The intersection diagram shows the exclusive count in each overlap region.
Those counts sum to 1,978 distinct identifiers; R is entirely contained in D.

# Search and tree interpretation

DeepClust searches used DIAMOND 2.2.8 in ultra-sensitive
mode, E-value 10, no coverage filtering, unlimited target/HSP reporting and
ranking disabled. Representative search covered 53 shards and full search 896;
the full database has 22,788,145,167 sequence records.
Expanded members were individually rescored with exhaustive DIAMOND and the
full DeepClust residue count. Remote BLASTP 2.17.0+ searches used `nr_cluster_seq`
(ClusteredNR) and `nr`, retaining E-values strictly below 10. E-values from
different engines or search spaces are not interchangeable.

The combined alignment projects each best pairwise HSP onto the query's 186
positions; it is **not a multiple-sequence alignment**. Lowercase insertions and
unaligned protein flanks are excluded from tree inference. Retained substrings
were checked against source sequences. FastTree 2.1.4 used JTT+CAT20 and seed 42.
The tree is unrooted, with an arbitrary drawing origin; short partial alignments
limit evolutionary interpretation.

The alignment PNG and A3M use the exact displayed tree row order. Teal marks
consensus residues, with intensity proportional to their count among all 1,978
proteins; the query is excluded. Gaps and unknown symbols reduce this frequency.
Gold marks the ten strongest positions, with ties resolved by query position.
Lowercase insertions remain in A3M but are hidden in the PNG so query columns
align vertically.

In the tree figure, each shaded row links a branch to its four membership squares,
a horizontal hit-strength bar, accession, lineage and protein name. Family colors apply to labels and terminal branches;
the R/D/C/N square colors encode sources independently. Viral lineage starts at
the officially ranked family. Grey means family unassigned, unavailable or
nonviral, not a shared taxonomic group. Nonviral labels show organism and broad
group. Official protein names follow the lineage on the same row, using cached
NCBI product annotations or the record definition; names are not inferred for
records without an annotation. The query has a yellow row and red star. “GenBank” is the requested NCBI
source label and includes RefSeq/PDB records. Each accession occurs only once.

Hit-strength bars use **(bit score − minimum) / (maximum − minimum)** across all
1,978 non-query proteins, with one global 0–1 scale. The query is fixed at **1.0**
as a reference, not a measured self-search score. D members use their recorded
full-search DIAMOND bit score; NCBI-only additions use the native BLAST HSP
selected for their alignment. The bars summarize native search scores, not
probabilities or a separate common-engine rescoring. Tree row order is preserved.

# Nucleotide retrieval

Nucleotide records were recovered through verified source relationships for **1,953 proteins**, including 409 Metaclust proteins. Two additional Metaclust source records were accepted by the user despite small amino-acid annotation disagreements. Five MERC/SRC proteins have same-run LOGAN candidates. Thus **1,960 of 1,978 input proteins** have nucleotide records or candidates; **18 remain unresolved**. The export contains **4,832 distinct records**, with provenance retained for each relationship.

LOGAN's 405 candidate contigs were found by TBLASTN at E-value 0.01. They remain similarity-supported candidates rather than authoritative original catalogue parents. Recovery means at least one documented record; this is not a census of every possible occurrence.

## UniParc follow-up

All **411 UPI-linked proteins** in this query now have nucleotide records: 409 retrieved mappings and two explicitly accepted source variants. The eight previously unresolved records needed references outside the original RefSeq/EMBL-only route:

| UniParc ID | Recovered nucleotide record | Length (nt) | Evidence/context |
|---|---|---:|---|
| UPI000004E7E2 | NC_001796.2 | 15,462 | Patent-cited human parainfluenza virus 3 genome; fragment has one I/L disagreement, accepted by user |
| UPI000014D586 | Z12132.1 | 19,104 | Patent comparison fragment, exactly matching Marburg polymerase residues 450–938 |
| UPI0000601522 | M92834.1 | 7,818 | PRF paper's original L-gene record; two substitutions accepted; not a complete viral genome |
| UPI000187FCCD | NC_001796.2 | 15,462 | Patent-cited genome; exact polymerase fragment, residues 653–876 |
| UPI0006017176 | scaffold90 (WBPS8) | 315,787 | Exact historical WormBase protein and GFF relationship |
| UPI000602A2EA | scaffold133 (WBPS8) | 201,528 | Exact historical WormBase protein and GFF relationship |
| UPI000607B61A | scaffold61 (WBPS8) | 390,655 | Inactive protein reference recovered from archived annotation |
| UPI00060A698A | scaffold261 (WBPS8) | 67,140 | Exact historical WormBase protein and GFF relationship |

The three proteins other than UPI000607B61A also have exact current Ensembl protein occurrences on **TMUE_LG2 (36,441,705 nt)**, recovered from WBPS19. Both historical and current release contexts are preserved. Original scaffold names remain unchanged; exported FASTA identifiers include release/project to avoid name collisions.

For UPI000004E7E2, protein position 198 is I, while the cited genome's annotation has L (polymerase position 850). For UPI0000601522, positions 869 and 1117 are N/E in PRF and M/R in the original deposited protein annotation. These differences are retained, not repaired. Seven of the eight proteins have full scaffold or viral genomic context; the PRF case has a complete submitted gene record only. The separate complete Marburg genome has additional annotation differences and was not silently substituted for that PRF source.

Evidence follows the [UniParc source references](https://www.uniprot.org/help/uniparc), [WormBase release archive](https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/), [parainfluenza patent source](https://patents.google.com/patent/US8715922B2/en), [Marburg comparison in the Borna patent](https://patents.google.com/patent/US6113905A/en), and [original PRF-linked paper](https://pubmed.ncbi.nlm.nih.gov/1546452/). A patent's subject virus does not necessarily identify every comparison sequence it contains.

Exact sequence identifiers, available full lengths and nucleotide alphabets were checked. All 925 original NCBI records containing N matched independently fetched public records. Provider-annotated amino-acid sequences were compared for the UPI investigation; **no nucleotide translation, trimming, or replacement of sequence symbols** was performed. Common metadata and nucleotide caches retain the results independently of the batch.

Configurations, input fingerprints, output checksums and unresolved IDs are retained in `S_fiordicum_full_nucleotide_retrieval_20261120` and `S_fiordicum_UPI_investigation_20261120` in consolidated evidence. Source-specific patent/historical investigation is documented separately from automated routes.

# Data and reproducibility

[Results and recursive file guide](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/S_fiordicum_EVE_results.md) ·
[Final result directory](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/alignments/S_fiordicum_EVE_full_pairwise/) ·
[Per-protein memberships](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/alignments/S_fiordicum_EVE_full_pairwise/protein_source_membership.tsv) ·
[Scores and validation](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/alignments/S_fiordicum_EVE_full_pairwise/README.md) ·
[Scripts and configuration](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/alignments/S_fiordicum_EVE_full_pairwise/provenance/README.md)

All 331 expected R hits are recovered in D, all 1,979 tree identifiers are
preserved, and every alignment row has 186 match columns. The full-search merge
contains no patched results. Detailed commands, input fingerprints and checks
are retained with the data rather than repeated here. Result version:
`7ce6088d69ca71fc4ce2a8e9f39225d12266c9b6`.

Sources: [NCBI ClusteredNR](https://blast.ncbi.nlm.nih.gov/doc/blast-news/2023-BLAST-News.html#clusterednr-database-on-blast);
[FastTree methods](https://morgannprice.github.io/fasttree/);
[Price et al., 2010](https://doi.org/10.1371/journal.pone.0009490).
NCBI sequence and ranked-family records were retrieved through EFetch.

# Figures

The intersection diagram summarizes source membership. The full alignment and
combined tree span consecutive readable plates; a small overlap at page boundaries does not represent
additional tips.

## Figure 1. Search-hit intersections

Exclusive counts for R, D, C and N; all 331 R hits are in D. Schematic regions are not area-proportional.

![Search-hit intersections](../alignments/S_fiordicum_EVE_full_pairwise/source_intersections.png)

## Figure 2. Full alignment in tree order: conserved query positions

All 1,979 rows in the same order as the tree. Query highlighted yellow; teal shows consensus matches, gold marks the ten strongest columns. Insertions are hidden only in this view.

![Full alignment in tree order: conserved query positions](../alignments/S_fiordicum_EVE_full_pairwise/query_columns.conserved.png)

## Figure 3. Combined tree: DeepClust, ClusteredNR and full NR

One accession per row; family-colored labels and terminal branches, four source-membership squares, a normalized 0–1 bit-score bar, and query highlighted in yellow/red. Filled squares mean present; outlined squares mean absent.

![Combined tree: DeepClust, ClusteredNR and full NR](../alignments/S_fiordicum_EVE_full_pairwise/query_anchored.tree.png)
