# Combined-day query-based MMseqs2 alignment and tree

[Tree with alignment](combined_days_global_pairwise.tree.png) · [Full A3M](combined_days_global_pairwise.a3m) · [Motif-filtered A3M](combined_days_global_pairwise.motif.a3m) · [Motif decisions](combined_days_global_pairwise.motif_decisions.tsv) · [Protein ID groups](combined_days_global_pairwise.protein_id_groups.tsv) · [Newick tree](combined_days_global_pairwise.tree.nwk)

The filenames retain `global_pairwise` for compatibility with the previous links. Their current contents are **MMseqs2 local alignments**, replacing the earlier Needle global alignments.

The first-day S. fiordicum query was compared with the union of both days’ full-hit protein sets. The union contained 3,678 protein IDs. Identical **full amino-acid sequences** were grouped, removing 842 duplicate rows and leaving 2,836 sequences plus the query. Within each group an `NR_`-labelled ID is preferred; otherwise selection favors NR source membership, first-day membership, and then alphabetical ID order. The ID-groups table retains all original IDs, sequence hashes, day membership, source flags and available descriptions. The figure combines R/D/C/N membership across all original IDs in each group; `NEW` marks a group with no first-day ID.

## Alignment

MMseqs2 version `b22d5f6d02cb27ebc2cd931d8d20fe92ff54b8a8` aligned each unique protein locally to the 186-aa query. The no-prefilter mode attempts every query–target pair. The very permissive E-value setting below retains all requested proteins for visualization; **inclusion in this alignment is not evidence of homology or of a significant search hit**. At E-value 10, 2,732 of the 2,836 local alignments passed; all 2,836 are present in the full A3M. `--filter-msa 0` prevents additional diversity filtering. MMseqs2 used BLOSUM62, gap-open 11 and gap-extension 1.

The following commands were run in the working directory below. `query.faa` denotes the original first-day query file, and `unique_proteins.faa` contains the selected full-sequence representatives.

```bash
mmseqs createdb query.faa queryDB
mmseqs createdb unique_proteins.faa targetDB
mmseqs search queryDB targetDB all_localDB all_local_work \
  -e 1e100 --max-seqs 2836 --prefilter-mode 2 -a 1 --threads 8
mmseqs result2msa queryDB targetDB all_localDB alignedDB \
  --msa-format-mode 5 --filter-msa 0 --threads 8
mmseqs unpackdb alignedDB a3m_out --unpack-name-mode 0 --unpack-suffix .a3m
```

`result2msa` produces the A3M directly from the MMseqs2 pairwise alignments. It contains one query row and one row per protein: uppercase residues and `-` occupy query columns, while lowercase residues are internal insertions relative to the query. Unaligned subject flanks are not shown. All 2,836 target IDs were verified against the input; every aligned target segment was checked against its original sequence, and every row has 186 query columns. The source full sequences are preserved separately.

## Motif selection, tree and figure

The tree and PNG use the same `xD[DN]x` motif rule previously applied to the DIAMOND alignments, checked at first-query positions 116–119 in the MMseqs2 alignment. Each `x` must be a non-gap residue. The query is retained. Of 2,836 unique proteins, 2,637 pass and 199 are excluded from the figure; the motif-decision table records the four aligned characters and decision for every protein. The full A3M remains available separately.

FastTree 2.1.4 inferred the unrooted tree from the 186 query columns of the motif-filtered A3M after excluding lowercase insertions (`-nopr -seed 42`, JTT+CAT20, SH-like local support). The 2,638 tips have 632 distinct projected patterns, limiting resolution. FastTree treats `B`, `X`, and `*` as unknown states during inference; the A3M preserves aligned residues. The PNG displays the motif-filtered alignment in tree-tip order, with the most conserved columns highlighted. Family colors and source flags describe the grouped proteins. Hit-strength bars are the earlier first-query DIAMOND bit scores, not MMseqs2 scores.

The filtered A3M and `fasttree_input.faa` were created by applying the motif rule to the full MMseqs2 A3M and projecting its retained rows onto query positions. The existing figure renderer and explicit motif `plot_config.json` were used:

```bash
FastTree -nopr -seed 42 fasttree_input.faa > combined_days_global_pairwise.tree.nwk
python alignments/S_fiordicum_EVE_full_pairwise/provenance/combined_days_plot_tree.py /netmnt/vast01/cbb01/tolstoy/deepclust/searches/S_fiordicum_EVE_full_ultra_e10_20261119_154212/full_hits_pairwise/global_pairwise/deduplicated/mmseqs/motif/plot_config.json
```

The MMseqs2 inputs, result database, local alignments with coordinates and working files are on the server:

```text
/netmnt/vast01/cbb01/tolstoy/deepclust/searches/S_fiordicum_EVE_full_ultra_e10_20261119_154212/full_hits_pairwise/global_pairwise/deduplicated/mmseqs/
```
