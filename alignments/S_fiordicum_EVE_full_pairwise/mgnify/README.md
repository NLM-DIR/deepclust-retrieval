# Combined S_EVE and I_EVE motif-filtered tree with MGnify proteins

The S_EVE master alignment contains the combined S_EVE and I_EVE search proteins, the two newly retained MGnify hits, and both query sequences. The combined-day source grouped identical full amino-acid sequences: its 3,678 accessions correspond to 2,836 distinct protein sequences. The [group table](../combined_days_global_pairwise.protein_id_groups.tsv) preserves all grouped IDs and source memberships.

Protein rows are retained only when query-projected S_EVE master positions 116–119 match `xD[DN]x`, where each `x` is a non-gap residue. Of the 2,836 previously aligned protein sequences, 2,637 pass. Both new MGnify proteins pass with `GDNQ`. S_EVE is retained as the master. I_EVE is retained explicitly as the second query even though its alignment to S_EVE does not cover the motif positions; this exception does not apply to protein hits. The resulting freshly inferred tree has **2,641 tips**: 2,637 existing protein sequences, two new MGnify proteins and the two queries.

The newly added MGnify proteins have `Mgnify_` identifiers and a NEW marker. Previously present proteins retain their existing labels. The figure shows only the NEW flag; S_EVE and I_EVE source memberships remain available in the group table. MGYP008632802743 had the same full protein sequence as a previously aligned protein and was not added as a duplicate.

| File | Contents |
|---|---|
| [query_anchored.tree.png](query_anchored.tree.png) | Full motif-filtered tree and master alignment. S_EVE is yellow; I_EVE is a purple diamond; the only flag column is NEW, marking the two added MGnify proteins with a square rather than a `[NEW]` label. |
| [query_anchored.a3m](query_anchored.a3m) | Motif-filtered combined protein alignment and both query rows projected onto the S_EVE master. |
| [query_anchored.tree.nwk](query_anchored.tree.nwk) | Freshly inferred 2,641-tip tree. |
| [query_positions.tsv](query_positions.tsv) | Tree rows, master-position spans and motif coverage for S_EVE and I_EVE. |
| [mgnify_positions.tsv](mgnify_positions.tsv) | New MGnify proteins, tree rows, aligned master-position spans and motif windows. |
| [motif_decisions.tsv](motif_decisions.tsv) | Motif window and retain/exclude decision for every pre-filter alignment row. |
| [hit_proteins.faa](hit_proteins.faa) | Two newly retrieved MGnify proteins retained by the motif filter. |
| [hit_contigs.fna](hit_contigs.fna) | Two original nucleotide contigs linked to those proteins; headers include protein and assembly. |

The combined-day proteins and I_EVE were previously aligned to the 186-residue S_EVE master with MMseqs2 local alignment. The new MGnify proteins were aligned with the same approach (`--prefilter-mode 2`, `-e 1e100`, `--filter-msa 0`, eight threads). This permissive threshold retains sequences for motif evaluation and does not establish homology. Existing rows were retained before applying the motif rule to all protein hits. Lowercase A3M insertions are removed when locating master positions and for tree inference. FastTree 2.1.4 inferred the complete unrooted filtered tree with `-nopr -seed 42`.

[combined_days_build.py](../provenance/combined_days_build.py) supports the `--mgnify` workflow, including motif filtering and an explicit second-query alignment. Supply a JSON configuration with `output`, `base_alignment`, `mgnify_proteins`, `mmseqs`, `threads`, `fasttree`, `seed`, `second_query_alignment` and `second_query_id`; see [build_config.example.json](build_config.example.json). Run it in a fresh output directory:

```sh
python combined_days_build.py --mgnify /path/to/build-config.json
```

The [existing tree and alignment plotting script](../provenance/combined_days_plot_tree.py) renders the tree and aligned master columns in tree order. Set `source_flags` to an empty list, `show_new_column` to true and `show_new_label` to false in its explicit configuration to display only the NEW square. The position tables report rows in that same ladderized order.
