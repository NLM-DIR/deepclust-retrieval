# COG1061 results

These are the COG1061 domain analyses. The interactive HTML files are self-contained: download one and open it in a browser. GitHub displays the file rather than running its interactive view.

- [Best-hit tree and neighborhoods](cog1061_domain_maximum_score_tree.html); [tree SVG](cog1061_domain_maximum_score_tree.svg), [edges](cog1061_domain_maximum_score_tree_edges.tsv), and [link stability](cog1061_domain_tree_link_stability.tsv).
- [FastME phylogram and neighborhoods](cog1061_domain_fastme_tree.html); [Newick tree](cog1061_domain_fastme_tree.nwk).
- [Five helicase neighborhoods](five_helicase_neighborhoods.md), [bacterial recombinase-neighbor pairs](recombinase_bacterial_only_pairs.tsv), and [integrase split comparison](integrase_split_comparison.png).

The [general COG workflow](../../docs/cog-mcp.md) describes how to retrieve membership and build comparable views for another COG.

## Input and trees

COG2024 provided 2,956 COG1061 domain assignments from 2,940 proteins; 16 proteins have two entries. The 315 discontinuous footprints were extracted by concatenating their annotated segments. MMseqs2 searched all domain entries against all others with `--prefilter-mode 2`, `-e 1e308`, `--max-seqs 2956` and 30 threads, yielding 8,737,936 directional comparisons.

The **best-hit tree** uses the mean of both directional bit scores. Edges were added from highest score downward only when joining separate components. The resulting tree has 2,955 links, total mean score 1,563,413.5 and minimum link score 35 bits. Graphviz `neato` with seed 42 positioned the nodes. The tree is an observed-similarity graph, not the original COG-construction links or a phylogeny.

The **FastME BIONJ phylogram** uses mean directional scores. Scores ≥35 bits use `1 - log1p(score - 35) / log1p(1312.5 - 35)`; lower scores use shortest sums through retained links. FastME 2.1.6.4 reported explained variance 0.74994454 and triangle-inequality violations. Its three negative branch lengths are retained. The root is arbitrary, and internal junctions are not proteins.

For the best-hit tree, 100 independently perturbed trees per level gave the following mean link recurrence. These measure score sensitivity, not phylogenetic bootstrap support.

| Perturbation | Mean recurrence | Links in all 100 trees |
| --- | ---: | ---: |
| ±0.5 bits | 97.82% | 2,723 |
| ±1 bit | 96.35% | 2,472 |
| ±5 bits | 85.00% | 1,457 |
| ±10 bits | 75.00% | 965 |

## Interactive use

In the best-hit view, click nodes to select proteins individually. **Open selected domains in COBALT** is available when two or more proteins are selected. **Find path** between two entered accessions adds all proteins on the path to the selection. **Show selected neighborhoods** opens their ±5 neighborhoods above the graph in selection order. **Clear selection** clears the path and selected proteins. Click a neighboring protein box to open its NCBI IPG page. The details panel and selected-neighborhood panel can be shown or hidden separately.

In both trees, clicking a selected node again removes it from the protein selection. A displayed path remains visible until cleared.

The FastME view labels each leaf with its source protein accession and organism name. Separate domain entries from the same protein can therefore have identical labels. The view supports individual selection, an accession list, previous/next navigation, and COBALT submission. It does not infer a path through protein nodes. Its overview and selected-neighborhood panels are independently collapsible.

The accession suggestion lists in both views display organism name and accession, ordered by organism name and then accession. Type either an organism name or an accession to filter the list; select an entry by mouse or keyboard. Selecting an entry uses its original accession.

Each neighborhood is ordered in the central protein's transcriptional direction. One outlined box represents one neighboring protein; multiple colors within it indicate multiple COGs. A protein's COGs are the union of COG2024 assignments for that exact accession across genomes. Gray means no assignment was recorded: the tooltip shows the protein name from NCBI, or “Protein name unavailable” when no name was returned. For assigned proteins, hovering shows protein and COG details and up to eight source locations. Colors and positions do not establish homology between genes at the same offset.

To copy neighborhood information, pause over a protein box, then move the pointer into its tooltip and select the text. The tooltip remains open while the pointer is inside it.

Taxonomy colors are chosen to improve visual separation. The best-hit view limits the number of displayed color categories and groups smaller taxa as `Other`; similar colors can still occur when many categories are displayed.

## Checks

Run `node tests/test_cog_tree_controls.js` from the repository root to check selection, clearing, path, panels, navigation, taxonomy and COBALT controls. It uses a simulated DOM and does not replace a browser test. Matrix and distance checks are in `tests/test_cog_tree_workflow.py`.

The split-integrase figure compares an intact integrase with two short RefSeq calls using protein and DNA alignments; it does not establish an assembly error.
