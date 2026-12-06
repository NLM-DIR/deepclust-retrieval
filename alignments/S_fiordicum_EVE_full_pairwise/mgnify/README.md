# S_EVE alignment with new MGnify proteins

The existing S. fiordicum EVE master alignment was extended with 61 newly found MGnify protein sequences and its complete tree was inferred again. Six other hit accessions were already present in the original alignment. A seventh, MGYP008632802743, has the same full amino-acid sequence as existing `Environmental_JGI_Aquatic_Ga0310342_1000940852` and was not added as a duplicate. Existing rows retain their original labels; only the new MGnify rows have the `Mgnify_` prefix and the NEW marker.

| File | Contents |
|---|---|
| [query_anchored.tree.png](query_anchored.tree.png) | Full tree and query-position alignment; NEW and MGnify labels identify the added proteins. |
| [query_anchored.a3m](query_anchored.a3m) | Existing master alignment plus 61 new query-anchored protein alignments. |
| [query_anchored.tree.nwk](query_anchored.tree.nwk) | Rebuilt full tree: 1,978 existing proteins, 61 new proteins and the master. |
| [mgnify_positions.tsv](mgnify_positions.tsv) | Each new MGnify accession, its tree row, and first and last aligned positions on the S_EVE master. |
| [hit_proteins.faa](hit_proteins.faa) | Full protein sequences of the 61 new accessions. |
| [hit_contigs.fna](hit_contigs.fna) | 64 original nucleotide contigs linked to the 61 new proteins; FASTA headers include the protein and assembly. |

New proteins were aligned independently to the 186-residue S_EVE master with MMseqs2 local alignment, the same approach used in the combined-day alignment (`--prefilter-mode 2`, `-e 1e100`, `--filter-msa 0`, eight threads). This permissive threshold retains sequences for display and does not establish homology. Existing alignment rows were retained. Lowercase A3M insertions are excluded from tree inference. FastTree 2.1.4 inferred the complete unrooted tree with `-nopr -seed 42`. Existing plotting procedures render the full tree and aligned query columns in tree order.

The tree-building steps are supported by [combined_days_build.py](../provenance/combined_days_build.py) in its `--mgnify` mode. Supply a JSON configuration with explicit `output`, `base_alignment`, `mgnify_proteins`, `mmseqs`, `threads`, `fasttree` and `seed` fields; see [build_config.example.json](build_config.example.json). Run it in a fresh output directory:

```sh
python combined_days_build.py --mgnify /path/to/build-config.json
```

The [tree and alignment plotting script](../provenance/combined_days_plot_tree.py) uses explicit plot configuration and membership/score data. `mgnify_positions.tsv` reports tree row numbers in the same ladderized order used by the renderer. The six previously present accession IDs and the one sequence-identical protein are not marked as new.
