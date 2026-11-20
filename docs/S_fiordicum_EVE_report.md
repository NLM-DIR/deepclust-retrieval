---
title: "S. fiordicum EVE: representative and full-database searches"
author: "DeepClust retrieval project"
date: "2026-11-19"
---

# Scope and principal results

This report evaluates searching DeepClust representatives and expanding their clusters versus searching every protein directly, using the same 186-residue `S_fiordicum_EVE` query. The user identifies this query as an RdRp-domain fragment. Functional assignments are not established for every hit by this comparison.

The completed full DeepClust search found **1,638 accessions**. Representative search found **42 clusters**, expansion produced **4,816 proteins**, and individual rescoring retained **331 proteins**. The two filtered sets share **331 accessions**: accession recall relative to the full search is **20.21%**. There are **1,307 direct-search hits absent from the representative-derived set** and **0 representative-derived hits absent from the direct search**.

Additional searches found **249 ClusteredNR** and **1,051 full-NR accessions** at E-value strictly below 10. Full NR and full DeepClust share **760 primary accession/version identifiers**. The combined alignment and tree contain **1,978 unique protein identifiers plus the query**.

# Query and search design

```text
>S_fiordicum_EVE
GVTQHIDITKFNLNQCAASTKRLELLEGQVTGAGALFSNYWYSIQDAIMFCGTRYSSPPG
VTLDNRMDPPSSWCLWFDHDVGTEGHKNDEWSANSAMMIRLAMIDEGVKGTSNIMGDNQL
THTDCNTSDYAERITIGESVAKRVSDMCGDTGLTVKAEEILLEASEXCSLMTFVLLVFFV
FFCRVY
```

The original query is preserved, including its single X residue. SHA-256: `433222c6b805cca52ae16c73aea6f6aec15e2af32cae2ebfbdb8345595534c58`.

| Stage | Method and inclusion rule | Counting unit |
|---|---|---|
| Representative DeepClust search | DIAMOND 2.2.8, ultra-sensitive; E-value 10; 53 database shards | Unique representative accession / selected cluster |
| Cluster expansion | Parquet and cluster index; all members of all 42 selected clusters | 4,816 unique protein accessions |
| Member scoring | Exhaustive DIAMOND `--swipe`, ultra-sensitive; report at 1e20, select E-value <10 using the full DeepClust database size | Best HSP per member; 331 passing proteins |
| Full DeepClust search | Same query and seeded DIAMOND search settings; 896 shards; E-value 10 | Unique hit accession after validated merge |
| ClusteredNR | BLASTP 2.17.0+ remote, database `nr_cluster_seq`; retain E-value <10 | Primary subject accession/version |
| Full NR | BLASTP 2.17.0+ remote, database `nr`; retain E-value <10 | Primary subject accession/version |

DeepClust seeded searches used `--max-target-seqs 0`, `--max-hsps 0`, `--no-ranking`, block size 0.5 and four index chunks. The full database contains **22,788,145,167 sequence records** and **3,489,288,897,912 residue symbols**. Member rescoring used that full residue count for E-values. Original representative-search E-values use their representative search space; the same bit score can therefore have a different E-value after member rescoring.

Remote BLAST requested up to 1,000,000 targets, well above the observed counts. No coverage filter was imposed. Searches retain original scores and coordinates, query/subject lengths, and query/subject coverage. Subject coverage for exported NCBI HSPs is calculated from the subject coordinate span divided by full subject length. Native E-values from different database sizes and search engines are not interchangeable.

# Representative versus full DeepClust results

| Metric | Result |
|---|---:|
| Representative hits / selected original clusters | 42 |
| Expanded unique proteins | 4,816 |
| Expanded members passing E-value <10 | 331 |
| Direct full-search accessions | 1,638 |
| In both filtered sets | 331 |
| Full-search only | 1,307 |
| Representative-derived only | 0 |
| Full-search hits outside selected clusters | 1,307 |
| Full hits inside expanded clusters but not passing member rescoring | 0 |
| Accession recall: common / direct full hits | 20.21% |
| Fraction of representative-derived hits recovered by full search | 100.00% |

“Full-only” describes the **database search result**, not a full-length RdRp query: both approaches searched with the same short domain fragment. A full-only accession is found in the direct all-protein search but absent after representative selection, cluster expansion and individual filtering. The direct search is an operational reference, not experimentally established biological truth; these losses are not automatically a count of missed genuine RdRp proteins.

The expected inclusion check is that all 331 individually passing representative-derived proteins should also be recovered by the direct scan. There are **0 exceptions** in this completed comparison. Any exception in a future run must be investigated as a search/processing discrepancy. Exhaustive member rescoring and seeded full search use different candidate-discovery procedures. Such exceptions are reported separately and are never patched into the full-search output.

## Exact-sequence accounting

The comparison retrieved the full source sequence of every direct hit from its original BLAST volume, validated accession and length, and compared exact sequences without trimming or substituting symbols. This distinguishes accession-level disagreement from identical proteins recorded under different identifiers.

| Exact-sequence metric | Result |
|---|---:|
| Direct-search distinct sequences | 1,223 |
| Representative-derived distinct sequences | 331 |
| Shared sequences | 331 |
| Direct-search-only sequences | 892 |
| Representative-derived-only sequences | 0 |
| Direct-only accessions explained by an identical representative-derived sequence | 13 |
| Sequence recall relative to direct search | 27.06% |

# Interpretation for a short RdRp-domain query

Substantial representative-search loss is biologically plausible here. A cluster representative summarizes a protein cluster, but is not guaranteed to maximize similarity to every short region of every member. A member may retain a locally matching RdRp segment while the corresponding segment in its representative is more divergent, truncated, or otherwise poorly represented. If the representative does not pass the threshold, that cluster is never expanded. Rescoring expanded members can remove weak additions but cannot recover an entirely unselected cluster.

This explanation is consistent with the local nature of the search: the query has only 186 residues, the representative HSPs have median query coverage **61.8%**, and median subject coverage **10.35%**. The illustrated 70-member cluster contains proteins 1,514–2,028 residues long, much longer than the query region.

These observations establish a domain-versus-longer-protein context, **not the exact cause of every missed cluster**. Confirming that mechanism requires retrieving each missed member's cluster representative and comparing their alignments over the same query region. Database membership/version differences, alternate accessions, sequence duplicates and search heuristics must be distinguished from biological divergence. The present report does not attribute all losses to clustering or claim that all E-value <10 hits are authentic RdRp domains.

The threshold is permissive. Weak nonviral hits can be incidental; an organism annotated as a fungus or bacterium also does not establish the evolutionary origin of the matched segment. Candidate viral inserts, associated viruses, misannotation or contamination require separate investigation.

# NCBI NR overlap and taxonomy

| Comparison with full DeepClust | Count |
|---|---:|
| Full NR hits | 1,051 |
| Shared with full DeepClust | 760 |
| Full NR only relative to DeepClust | 291 |
| DeepClust only relative to full NR | 878 |
| ClusteredNR hits | 249 |
| ClusteredNR shared with full DeepClust | 71 |

The user notes that DeepClust's source data were collected roughly four years before the current NR search. Release age is a plausible contributor to NR-only hits: newer records, changed versions or historical removals can change overlap. This report has not established the exact acquisition date of the NR component, and does not attribute every NR-only hit to age. Search-hit absence is not proof of absence from the entire DeepClust database; that would require lookup in its complete accession index and sequence comparison when identifiers differ.

All **760 shared full-NR accessions** and **71 shared ClusteredNR accessions** were also checked by exact full protein sequence against DeepClust; no sequence conflicts were found. This verifies the equivalence of the observed shared accessions, without implying that every non-shared accession represents a novel sequence.

Deduplication compares exact primary accession/version, removing only DeepClust's `NR_` source prefix. Different versions remain distinct. Identical sequences with different accessions are not collapsed in this NR intersection, and alternate identifiers in a redundant NR defline are not expanded into additional hits. These boundaries are distinct from the exact-sequence audit of the two DeepClust strategies.

“GenBank” is the requested display label for the NCBI search source; it includes RefSeq and PDB records as well as GenBank submissions. An overlapping accession appears once, labelled GenBank, with all its source-membership columns filled. The four sets are **R** representative-derived, **D** direct full DeepClust, **C** ClusteredNR and **N** full NR. Filled squares mean present; outlined squares mean absent. Every observed membership combination is tabulated below.

| R | D | C | N | Proteins |
|---|---|---|---|---:|
| No | No | No | Yes | 162 |
| No | No | Yes | No | 49 |
| No | No | Yes | Yes | 129 |
| No | Yes | No | No | 571 |
| No | Yes | No | Yes | 683 |
| No | Yes | Yes | Yes | 53 |
| Yes | Yes | No | No | 307 |
| Yes | Yes | No | Yes | 6 |
| Yes | Yes | Yes | Yes | 18 |

| NCBI search | Viruses | Bacteria | Eukaryota | Other / artificial sequences |
|---|---:|---:|---:|---:|
| ClusteredNR | 227 | 12 | 7 | 3 |
| Full NR | 1,021 | 21 | 6 | 3 |

The tree displays each accession and its taxonomy on one line. Labels, terminal branches and row guides are colored by the officially ranked viral family, with a separate family legend. Grey denotes an unassigned or unavailable family or a nonviral record; it does not group these records taxonomically. Internal branches remain neutral. Source-membership square colors are independent of family colors. Viral lineages start at the officially ranked family, using NCBI Taxonomy records; proteins without an assigned family are explicitly labelled. Nonviral labels contain organism name and broad group, such as fungus or bacteria. Full lineages are retained in the accompanying table. Protein names and taxon IDs are omitted from displayed labels. All NCBI sequence segments were checked against retrieved source protein sequences.

# Reclustering and the illustrative long-protein cluster

The 4,816 expanded proteins were reclustered with MMseqs2 at 30% sequence identity and 80% coverage of both proteins, E-value 0.001. All original proteins were assigned exactly once, yielding **1,279 clusters**, including **649 singletons**. **74 clusters** contain at least one passing member; the other **1,205** contain none. Cluster membership alone is not evidence of a query match.

The largest new cluster has 70 proteins, of which 38 pass the query threshold. It includes 66 IMG proteins from 51 accession-derived project labels, three NR proteins and one Metaclust protein. Project labels are not verified independent samples. Its separate MAFFT L-INS-i full-length alignment has 71 rows including the query and 2,295 columns. This illustrative alignment is distinct from the query-anchored pairwise alignments used for the principal trees.

# Alignment, conservation and tree methods

The principal alignments use independent pairwise local alignments, **not an MSA algorithm**. The best HSP for each protein is projected onto the original query's 186 positions. Unaligned flanks are omitted; positions outside the HSP are gaps. Insertions relative to the query are lowercase in A3M and are not aligned against insertions from other proteins. The tree uses only the 186 uppercase/gap query-position columns. Original accessions and retained sequence substrings are preserved and verified.

For the 331-protein conservation figure, all proteins contribute equally and the query is excluded. Consensus frequency is the most frequent standard amino-acid count divided by 331, so gaps and unknown residues cannot inflate it. Query position 85 is G in all 331 proteins; position 91 is W in all 329 proteins covering it, with two gaps. These are unweighted observations within a selected related set.

Trees were inferred with FastTree 2.1.4, JTT + CAT20, seed 42. They are unrooted; the rectangular drawing origin is arbitrary. Newick internal labels are SH-like local support, not conventional whole-tree bootstrap proportions. The 331-protein alignment plus query contains 197 distinct aligned strings, but all 332 identifiers remain visible. Short partial alignments and the permissive selection threshold limit evolutionary interpretation. The union tree shows source-membership squares and taxonomy next to each accession.

# Validation and reproducibility

All 42 representative clusters were recovered and every expanded accession was individually scored. The direct search is a validated merge of all 896 shards under one parameter set; no selectively replayed hits were patched into it. Accession and exact-sequence accounting are separate. Every alignment row has 186 match columns and every tree tip is checked against its input identifier exactly once. Source and output fingerprints accompany the results.

Canonical result commit: `7ce6088d69ca71fc4ce2a8e9f39225d12266c9b6`. Query fingerprint is given above. Full-search TSV SHA-256: `70e4752c29aefdd9b43627f6066a44057b1fd09a89bbead26d6bf7f784149084`. Representative-search TSV SHA-256: `977925b90b598494fc09c9b74dc972f9d86bcdc8cea5c4168dcbb796a63a890d`. Union evidence SHA-256: `951949ec47f89e1e553c31d1baddab9473188af8be1a8712328c755ce9d91085`.

[Result directory](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/alignments/S_fiordicum_EVE_full_pairwise/) · [Per-protein source membership](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/alignments/S_fiordicum_EVE_full_pairwise/protein_source_membership.tsv) · [NR lineage table](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/alignments/S_fiordicum_EVE_full_pairwise/nr_overlap_and_lineage.tsv) · [Evidence and hashes](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/alignments/S_fiordicum_EVE_full_pairwise/complete.json) · [Full-cluster example](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/alignments/S_fiordicum_EVE_cluster_Ga0228688_1000152/README.md)

Sources: [NCBI ClusteredNR documentation](https://blast.ncbi.nlm.nih.gov/doc/blast-news/2023-BLAST-News.html#clusterednr-database-on-blast); [FastTree methods](https://morgannprice.github.io/fasttree/); [Price et al., 2010](https://doi.org/10.1371/journal.pone.0009490). NCBI taxonomy and source sequences were obtained from the linked protein records through EFetch; raw provider records and accession-specific lineage tables are retained with the analysis.

# Figure appendix

All final PNGs associated with this query are included below. In the PDF, tall images are reproduced as consecutive large-format plates with a small overlap at page boundaries to preserve readability. Overlapping image strips do not represent additional protein records. Temporary layout previews are excluded.

## Figure 1. Conservation in the 331-protein query-anchored alignment

The 186 shared query positions. Teal shows consensus frequency among all 331 proteins; grey shows coverage; gold identifies the ten highest consensus counts.

![Conservation in the 331-protein query-anchored alignment](../alignments/S_fiordicum_EVE_passing331_pairwise/query_columns.conserved.png)

## Figure 2. Tree of the 331 representative-derived proteins plus the query

The original representative-derived tree. All 332 tips retained, including identical aligned sequences; query highlighted in red.

![Tree of the 331 representative-derived proteins plus the query](../alignments/S_fiordicum_EVE_passing331_pairwise/query_anchored.tree.png)

## Figure 3. Union tree with membership columns and visible taxonomy

The final R/D/C/N union. Filled squares mean present and outlined squares absent. R green; D blue; C orange; N purple. Each accession occurs once, with every source membership visible. Label and terminal-branch colors denote verified viral families; a separate family legend explains them.

![Union tree with membership columns and visible taxonomy](../alignments/S_fiordicum_EVE_full_pairwise/query_anchored.tree.png)
