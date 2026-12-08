# S_EVE and I_EVE tree with LOGAN proteins

## Tree rebuilt with revalidated LOGAN proteins

The tree was rebuilt from current-contig revalidation: 7 original LOGAN protein sequences were replaced, 14 unresolved or ambiguous proteins retained their original sequence, and 1 accession with an identical protein and full contig was excluded. Proteins with different or unverified nucleotide contexts are retained separately. After applying the same S_EVE motif rule, 268 LOGAN proteins remain in the tree. [Replacement decisions](revalidation_tree_changes.tsv) record each accession.

The following historical section describes the original tree and search.

For the LOGAN protein collection, its coverage, and the local representative
database size, see the [LOGAN database overview](../../../docs/representative-search-comparison.md#logan).

The LOGAN50 nonhuman representative search returned 168 alignment rows and
selected 139 clusters. Their indexed membership and protein frames yielded
3,545 proteins. Re-search against both queries returned 905 alignment rows for
803 protein IDs. These IDs contain 373 distinct complete protein sequences;
four sequences already occur in the earlier combined or MGnify data, leaving
369 new distinct candidates. Identical LOGAN sequences are represented by the
lexicographically first accession; the group table preserves every hit ID.

The existing master-alignment builder aligned the candidates to S_EVE with
MMseqs2, retained only proteins with `xD[DN]x` at master positions 116–119,
and rebuilt the full tree using FastTree 2.1.4 with `-nopr -seed 42`. Of the
369 candidates, 269 passed and 100 did not. The 2,910 tips comprise 2,637
previous proteins, two previously added MGnify proteins, 269 LOGAN proteins,
and both queries. I_EVE is explicitly retained as a query despite its lack of
motif coverage. The NEW square marks the two MGnify and 269 LOGAN additions.
The E-value 10 search cutoff is permissive and does not itself prove homology.

Green alignment cells mark residues matching the column consensus, including
both query rows. The consensus counts each distinct S_EVE-projected protein
line once, excludes both queries, and leaves all protein rows in the tree and
alignment. Lowercase A3M insertions are excluded when identifying identical
projected lines. Set `unique_alignment_consensus` to `true` in the plotting
configuration to reproduce this calculation.

- [Tree and master alignment figure](query_anchored.tree.png)
- [Query-anchored alignment](query_anchored.a3m)
- [Newick tree](query_anchored.tree.nwk)
- [LOGAN positions in tree order](logan_positions.tsv)
- [SRA run and sample metadata for all 269 proteins](logan_protein_sra_metadata.tsv)
- [Exact-sequence accession groups](logan_hit_sequence_groups.tsv)
- [Motif decisions](motif_decisions.tsv)

The 269 full LOGAN protein sequences and their full source contigs are saved
separately outside this repository. Contig retrieval streams the original c1.0
run archives and keeps a checkpoint and protein-to-contig mapping; its progress
and completion must be checked independently of this tree.

The metadata table links each protein to its run and the ENA run and sample
annotations. All 261 runs returned records; missing individual fields remain
blank or as supplied by ENA. Sample taxonomy does not establish the taxonomy
of an individual LOGAN protein. The figure and alignment label each of the 269
LOGAN proteins with the study title; the protein ID retains
the original SRA run accession. The tree was inferred again from the same
motif-filtered alignment with the same FastTree settings after annotation.
