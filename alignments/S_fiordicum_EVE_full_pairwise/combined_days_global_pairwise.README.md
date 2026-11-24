# Combined-day global pairwise alignment and tree

[Tree with alignment](combined_days_global_pairwise.tree.png) · [A3M alignment](combined_days_global_pairwise.a3m) · [Protein ID groups](combined_days_global_pairwise.protein_id_groups.tsv) · [Newick tree](combined_days_global_pairwise.tree.nwk)

The first-day S. fiordicum query was aligned individually against the union of both days’ full-hit protein sets. The union contained 3,678 protein IDs. Identical **full amino-acid sequences** were grouped, removing 842 duplicate rows and leaving 2,836 protein sequences plus the query. Within each group an `NR_`-labelled ID is preferred; otherwise the selection favors NR source membership, first-day membership, and then the ID in alphabetical order. The ID-groups table retains all original IDs, their sequence hashes, day membership, individual source flags and available descriptions.

Each protein was independently aligned to the 186-aa query with EMBOSS Needle 6.6.0, EBLOSUM62, gap-open 10, gap-extension 0.5, and enabled end penalties (end-open 10, end-extension 0.5). This is a collection of pairwise global alignments, not a multiple-sequence alignment. Each is projected onto all 186 query positions: uppercase residues and `-` occupy query columns, lowercase residues denote internal insertions relative to the query, and subject-only flanks outside query boundaries are omitted. Original stop symbols are preserved. The full input sequences and unprojected alignments remain in the search output directory below.

Before grouping, all 3,678 unprojected subject and query sequences were checked against the input FASTAs. Group members were checked for identical projected alignments. The A3M includes one selected ID per identical full-sequence group; the ID-groups table describes all members.

For the 1,978 first-day IDs before duplicate removal, mean query coverage was 96.38% with the global alignment versus 63.37% in the previous local alignment; coverage increased for 1,976 IDs and decreased for two. Global alignment can force weakly related residues into query columns, so coverage alone does not establish homology or improved accuracy.

The unrooted tree was inferred from the 186 projected query columns with FastTree 2.1.4, JTT+CAT20, seed 42, and SH-like local support. Its 2,837 tips have 1,407 distinct projected alignment patterns, which limits branch resolution. FastTree treats `B`, `X`, and `*` as unknown states during tree inference; the A3M retains the original characters. The figure uses R/D/C/N source markers, combined across every original ID in each identical-sequence group, and family colors. `NEW` marks a group with no first-day ID. The hit-strength bars are the earlier first-query DIAMOND bit scores, not Needle scores. Alignment rows follow tree-tip order and the ten most conserved query columns are highlighted. No motif filter was applied.

The calculations and complete input sequences are available on the server at:

```text
/netmnt/vast01/cbb01/tolstoy/deepclust/searches/S_fiordicum_EVE_full_ultra_e10_20261119_154212/full_hits_pairwise/global_pairwise/
```
