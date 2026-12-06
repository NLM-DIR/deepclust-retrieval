# Motif-filtered S_EVE tree with MGnify proteins

The S. fiordicum EVE master alignment was extended with new MGnify hit proteins and the complete motif-filtered tree was inferred again. Protein rows are retained only when query-projected master positions 116–119 match `xD[DN]x`, where each `x` is a non-gap residue. The S_EVE master has `GDNQ` at those positions and is retained.

The resulting tree contains **1,838 previously aligned proteins, two new MGnify proteins, and the master**: 1,841 tips. Of the 61 new MGnify proteins examined, two have `GDNQ`; 57 do not cover those master positions and two have `STVV`. Absence of coverage is not proof that a sequence lacks the motif. The filter also excludes 140 previously aligned proteins. Six other hit accessions were already present in the original alignment. MGYP008632802743 has the same full amino-acid sequence as existing `Environmental_JGI_Aquatic_Ga0310342_1000940852` and was not added as a duplicate. Only the two newly added proteins in the tree have the `Mgnify_` prefix and NEW marker.

| File | Contents |
|---|---|
| [query_anchored.tree.png](query_anchored.tree.png) | Full motif-filtered tree and query-position alignment; NEW and MGnify labels identify the two added proteins. |
| [query_anchored.a3m](query_anchored.a3m) | Motif-filtered query-anchored alignment, including the 186-residue master. |
| [query_anchored.tree.nwk](query_anchored.tree.nwk) | Freshly inferred 1,841-tip tree. |
| [mgnify_positions.tsv](mgnify_positions.tsv) | New tree proteins, tree rows, aligned master-position spans and motif windows. |
| [motif_decisions.tsv](motif_decisions.tsv) | Motif window and retain/exclude decision for every pre-filter alignment row. |
| [hit_proteins.faa](hit_proteins.faa) | The two newly retrieved MGnify proteins retained by the motif filter. |
| [hit_contigs.fna](hit_contigs.fna) | Two original nucleotide contigs for the two retained proteins; headers include protein and assembly. |

The new proteins were aligned independently to the 186-residue S_EVE master with MMseqs2 local alignment, using the combined-day approach (`--prefilter-mode 2`, `-e 1e100`, `--filter-msa 0`, eight threads). This permissive threshold retains sequences for evaluation and does not establish homology. Existing alignment rows were retained before applying the motif rule to all proteins. Lowercase A3M insertions are removed when locating master positions and for tree inference. FastTree 2.1.4 inferred the complete unrooted filtered tree with `-nopr -seed 42`.

[combined_days_build.py](../provenance/combined_days_build.py) supports the `--mgnify` workflow, including motif filtering. Supply a JSON configuration with explicit `output`, `base_alignment`, `mgnify_proteins`, `mmseqs`, `threads`, `fasttree` and `seed` fields; see [build_config.example.json](build_config.example.json). Run it in a fresh output directory:

```sh
python combined_days_build.py --mgnify /path/to/build-config.json
```

The [existing tree and alignment plotting script](../provenance/combined_days_plot_tree.py) renders the tree and aligned query columns in tree order. `mgnify_positions.tsv` reports positions in that same ladderized order. The FASTA files contain only the two new proteins retained in the tree and their linked contigs.
