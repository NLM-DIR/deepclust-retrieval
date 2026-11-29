# COG1061 visualizations

[`five_helicase_neighborhoods.md`](five_helicase_neighborhoods.md) compares the
five-gene neighborhoods on either side of five selected archaeal and bacterial
COG1061 helicases, with NCBI accessions, annotations and relative strand.

[`integrase_split_comparison.png`](integrase_split_comparison.png) compares an
intact integrase with two short RefSeq calls on the same chromosome. It shows
the local protein and DNA alignments, the annotated gap, and the limits of the
assembly-error interpretation.

`cog1061_heatmap.html` is a self-contained interactive pairwise distance
heatmap. Download it and open it in a recent browser. The rows and columns use
the same average-linkage order, calculated from globally normalized pair scores
and shortest-path distances. Colors appear on both axes; choose domain, kingdom, phylum, class, order or family,
and select a legend category or lineage taxon to highlight its rows and columns. Zoom, pan, hover
for the original directional scores, and search by accession.
The square heatmap starts at 2× in both directions, and can extend beyond the
viewport. Scroll the page or drag to move around it; Fit shows the entire
matrix. Use the mouse wheel and drag to zoom and pan further. Panning is bounded by the matrix edges,
so it cannot leave an empty margin past the upper-left corner.
Clicking a heatmap cell selects its row and column proteins and shows a path
between them. The clicked cell stays marked in magenta. Each step shows its
organism and compact taxonomy; expand a step to see its
protein name and full lineage. When a direct pair has an averaged score of at
least 37 bits, its distance is `1 - (min(score, 813) - 37)/(813 - 37)`;
scores above 813 bits are capped at 813 (the 99th percentile of retained links). For other
pairs, distance is the smallest sum of retained-link distances. The sum can
exceed 1; the maximum observed here is 3.575. Self-scores are not used and the
diagonal is zero. Because retained direct distances are preserved even when an
indirect path is shorter, this mixed matrix need not satisfy the triangle
inequality. Paths and cells are highlighted in orange and the selected cell in
magenta. These are computed paths, not original COG construction links.
The scores come from the unrestricted search, so many are weak; the ordering
is a similarity clustering, not a phylogenetic tree or original COG link graph.

The matrix preparation, clustering and HTML builder are respectively
`scripts/deepclust/plots/prepare_cog1061_similarity_matrix.py`,
`scripts/deepclust/plots/cog1061_path_distances.py`,
`scripts/deepclust/plots/cluster_cog1061_similarity.py`, and
`scripts/deepclust/plots/build_cog1061_heatmap_html.py`. The HTML template is
`scripts/deepclust/plots/cog1061_heatmap_template.html`.

`cog1061_domain_fastme_tree.html` is an interactive view of the **FastME
BIONJ tree**, and `cog1061_domain_fastme_tree.nwk` contains its Newick tree.
Its 2,956 tips are the COG1061 domain entries described below. The matrix uses
mean directional MMseqs2 bit scores: scores ≥35 bits become
`1 - log1p(score - 35) / log1p(1312.5 - 35)`; for pairs below 35, the
shortest sum through retained links is used. FastME 2.1.6.4 ran BIONJ on
this matrix without NNI or SPR. FastME warned that the matrix violates the
triangle inequality and reported explained variance **0.74994454**, below its
0.90 warning threshold. It returned three negative branch lengths, preserved
without correction. The matrix and FastME log are in
`/netmnt/vast01/cbb01/tolstoy/deepclust/searches/cog1061/domain_tree/fastme/`.

The HTML uses a rectangular phylogram: horizontal distances follow FastME
branch lengths and vertical order follows the Newick tree. Dotted guides align
leaves and protein-name labels; they do not represent branch length. Each leaf
has its own labeled row in a scrollable viewport. The three negative branches extend backward
rather than being altered. The root is arbitrary. Users can
zoom and pan, filter or color taxa, and hover on a branch to see the FastME
length. A compact unlabeled overview shows the full tree and its taxonomic color
distribution; clicking it navigates the scrollable main view. Click leaves to
select multiple domain entries and open their extracted sequences in the COBALT
input page. Each FASTA header includes its domain entry ID, protein name, and
the assignment at the currently selected taxonomic rank; the alignment is
submitted manually there. Internal junctions are not
proteins. The tree is a fit to score-derived distances, not an alignment-based
phylogeny. The HTML builder is `scripts/deepclust/plots/build_cog1061_fastme_html.py`.

The FastME HTML's **Protein or domain accession list** accepts an arbitrary
list separated by spaces, commas, semicolons or newlines. **Mark list** marks
all matching leaves, reporting accessions not found in the tree; a protein with
multiple domain entries marks each entry. **Previous** and **Next** navigate the
marked leaves in input order. **Open list in COBALT** sends the entered full
protein accessions, including those not present in the tree, to the COBALT web
form. Domain entry IDs in the list are converted to their source protein
accessions. The existing **Open selected domains in COBALT** button remains
available for domain sequences.

`cog1061_domain_maximum_score_tree.html` is the interactive **domain-only**
tree; `cog1061_domain_maximum_score_tree.svg` is its static vector view and
`cog1061_domain_maximum_score_tree_edges.tsv` records its links. The domain
entries use the COG1061 footprints from the [COG2024 API](https://www.ncbi.nlm.nih.gov/research/cog/api/cog/?cog=COG1061&format=json),
not a new CDD search. All 2,940 source proteins have assignments. Sixteen have
two assignments, yielding 2,956 entries; the 315 discontinuous assignments
were extracted by concatenating their annotated segments. Entry IDs have the
form `protein_accession__COG1061_assignment_number`, and their descriptions
include the exact COG footprint.

The domains were searched all-against-all using MMseqs2 version
`b22d5f6d02cb27ebc2cd931d8d20fe92ff54b8a8`, with `--prefilter-mode 2`,
`-e 1e308`, `--max-seqs 2956` and 30 threads, matching the whole-protein
search settings apart from the number of entries. All 8,737,936 directional
comparisons were present. Averaging each pair's directional bit scores and
selecting a maximum spanning tree gives 2,955 links, with total score
1,563,413.5 and minimum link score 35 bits. The score was independently
checked using SciPy. The layout uses Graphviz `neato` with seed 42; visual
distance is not a measured sequence distance or a phylogeny. Selecting a
path and opening COBALT supplies the extracted domain sequences.

The domain-tree link stability table is `cog1061_domain_tree_link_stability.tsv`.
For each of four perturbation levels, 100 maximum-score trees were recomputed
with independent uniform noise on each mean pair score and random seed 42.
The existing tree's 2,955 links recur as follows:

| Perturbation (bits) | Mean link recurrence | Links present in all 100 trees |
| --- | ---: | ---: |
| ±0.5 | 97.82% | 2,723 |
| ±1 | 96.35% | 2,472 |
| ±5 | 85.00% | 1,457 |
| ±10 | 75.00% | 965 |

These are score-sensitivity results, not phylogenetic bootstrap probabilities.
The HTML shows the mean bit score and all four recurrence values when a link
is hovered. Candidate pairs that cannot enter a perturbed maximum spanning tree
were excluded using the original tree's minimum edge score and the perturbation
bound; this pruning does not alter the resulting trees.

The domain FASTA, COG assignment table, complete MMseqs2 output and score
matrices are under `/netmnt/vast01/cbb01/tolstoy/deepclust/searches/cog1061/domain_tree/`.
The HTML embeds the domain sequences and taxonomy, and runs locally after
download. It reuses the existing tree and interactive-tree generators.

`cog1061_maximum_score_tree.svg` is a vector graphic of an **undirected maximum spanning tree** of all 2,940 proteins. It colors Archaea (338 proteins) purple and Bacteria (2,602 proteins) teal, without highlighting a path. The existing PNG is an earlier rendering. For each pair, the link score is the mean of the two
directional MMseqs2 bit scores. The procedure considers links strongest first
and adds a link only when it joins previously disconnected groups; equal
scores are ordered by accession. It yields one component with the minimum
2,939 links and a maximum total mean-bit-score sum of 2,441,353.5. The weakest
selected link scores 38 bits.

`cog1061_maximum_score_tree.html` is the interactive version of the SVG,
with the same node positions and tree links. Zoom and pan, search for proteins,
choose a taxonomic rank and click multiple taxa to select or deselect them; show the other taxa in light gray or hide them. In family view, each selected family has its own color, shown in the selector and in a color key.
Select two proteins to show their unique path in the tree, inspect its steps,
or open the accession list in COBALT. The selected tree path may differ from
the best path in the full similarity network. The page initially shows all tree links without a path.
Download it to a Mac and open it in a browser:

```bash
curl -L -o ~/Downloads/cog1061_maximum_score_tree.html \
  https://raw.githubusercontent.com/tolstoy-cbb/deepclust-retrieval/main/figures/cog1061/cog1061_maximum_score_tree.html
open ~/Downloads/cog1061_maximum_score_tree.html
```

The generator is `scripts/deepclust/plots/build_cog1061_tree_html.py`; it
reads the SVG, edge table, protein metadata, and existing E-value matrix.

The link table `cog1061_maximum_score_tree_edges.tsv` records both directional
scores, their mean and an example-path flag that is not displayed in the SVG. Its generator is
`scripts/deepclust/plots/plot_cog1061_maximum_spanning_tree.py`. The graph is
constructed solely from scores within this COG1061 protein set; it does not
apply genome-wide best-hit or original COG-construction rules. Positions in the
PNG are a graph layout and do not represent sequence distances.

`cog1061_one_pass_triangles.png` shows an undirected graph built from scores
within the COG1061 protein set. The 2,939 strongest-first tree links form one
component and maximize the sum of mean bidirectional bit scores among spanning
trees. For each pair of these directly selected links sharing one endpoint,
the graph also includes the third direct link, completing that triangle. This
one-pass rule does not recursively use completion links or infer a direct edge
from a longer path. The result has 5,629 completion links and 8,568 links in
total. Its score sum is 6,260,526.5; 73 links score below 37 bits. The final
link count and score sum have not been proven globally optimal across all
possible choices of starting links. The 10-link path between `UJG43765.1` and
`WP_108383965.1` is highlighted.

`cog1061_one_pass_triangles_edges.tsv` records both directional scores, their
mean, link type, and path membership. The base tree is recorded in
`cog1061_maximum_score_tree_edges.tsv`. The generators are
`scripts/deepclust/plots/plot_cog1061_maximum_spanning_tree.py` and
`scripts/deepclust/plots/plot_cog1061_tree_triangles.py`. No genome-wide or
original COG-construction rules are used; positions come from the existing 2-D
score layout rather than a tree-layout distance.

`cog1061_directed_best_hit_graph.png` shows a separate graph built from one
highest-bit-score **non-self** hit per protein in the COG1061 all-against-all
results. Arrows run from query to selected hit; no score or E-value cutoff is
applied. Ties are resolved by lower E-value, longer alignment, higher identity,
then alphabetically first accession. The edge table is
`cog1061_directed_best_hit_edges.tsv`, sorted by query accession. The source
and target are in different weakly connected components, containing 17 and 3
proteins respectively. Across the full set there are 2,940 directed edges,
702 weak components, and the largest component has 21 proteins. Cells in the
PNG are ordered by the first accession in each component; the distances
between cells have no biological meaning. These independently selected arrows
are not the original COG construction edges or a genome-wide reciprocal-best-hit
graph. The generator is `scripts/deepclust/plots/plot_cog1061_directed_best_hits.py`.

`cog1061_graph.html` is a self-contained interactive explorer. Download the
file and open it in a recent browser; GitHub's file view shows its source and
does not run it. Search for a protein accession, select it, then click any rank
in the displayed NCBI lineage to highlight proteins in that taxon. The file
contains all 2,940 nodes and 1,243,093 edges. The “draw all links” control can
be slow; by default, the selected protein's links are drawn.

The colored outer ring displays the distribution of NCBI phyla; segment lengths
are proportional to the number of proteins. A clickable legend lists each
phylum's count and percentage and highlights that phylum in the graph. The
current dataset has 70 categories including proteins without an assigned
phylum.

Nodes are arranged around a circle in taxonomy order to make taxa easy to find;
the position is not a phylogenetic or sequence-similarity distance. The edges
are reconstructed reciprocal highest reported bit-score matches per genome
pair **among the COG1061 proteins in this dataset**, retaining ties and without
an E-value cutoff. These are not verified genome-wide reciprocal best hits:
649 of the 1,468 genomes contribute only one COG1061 protein to the dataset,
and proteins outside COG1061 are absent. The links are not the original COG
construction edges. A best match can be weak, and all nodes form one connected component. Membership is
from COG2024; lineages are from the NCBI Taxonomy records retrieved for this
analysis. All graph data are embedded and the viewer works offline.

`tree_alignment_WP_101629822.1.png` contains a FastTree tree and independent
MMseqs2 alignments projected onto the positions of WP_101629822.1. It includes
all 2,940 proteins, with no prefilter and an E-value ceiling of 1e308; some
alignments are very weak, so the tree needs cautious interpretation.

The graph construction and HTML builder are in
`scripts/deepclust/plots/build_reciprocal_genome_graph.py` and
`scripts/deepclust/plots/build_cog1061_graph_html.py`; the HTML template is
`scripts/deepclust/plots/cog1061_graph_template.html`.

`cog1061_umap.html` is a separate self-contained interactive 2D view of the
same proteins. Points are colored by the selected taxonomic rank. Select two points or search for
accessions to show the best path and its taxonomic transitions; select a legend
category or a lineage taxon to highlight its proteins. The plot is enlarged in both
directions; scroll the page, zoom with the mouse wheel, drag to pan, and use
Reset view to return to the initial scale. The path uses the same algorithm
as the heatmap and the original directional scores, rather than distances in
UMAP. Download the HTML and open it in a recent browser.

UMAP 0.6.0 used the same direct-and-path distance matrix, 15 neighbors,
minimum distance 0.1 and random seed 42. The 2D plot is approximate: 1,400 of
2,940 points (47.6%) have a nearest neighbor that is also a nearest neighbor
in the input distances, including ties. The Pearson correlation across pairwise
distances is 0.102. See `umap_coordinates.tsv` for coordinates and
`umap_quality.json` for the recorded parameters and fidelity statistics. These
coordinates do not establish evolutionary distances or orthology.

The build scripts are `scripts/deepclust/plots/run_cog1061_umap.py` and
`build_cog1061_umap_html.py`; the HTML builder reuses the path functions from
`cog1061_heatmap_template.html`. Both scripts take their input and output paths
explicitly. UMAP and its dependencies are required to compute new coordinates;
the generated HTML does not need Python or a server.

`cog1061_score_distribution.png` shows the full distribution of scores averaged
across both directions for the 4,320,330 distinct protein pairs. It marks the
37-bit graph cutoff and the 813-bit normalization maximum. The maximum observed score among retained pairs is 2,310 bits. The
histogram excludes self-comparisons; its vertical axis is logarithmic. The heatmap and UMAP use the 37-bit minimum and cap scores at 813 bits; they do not use self-score normalization.

Both views provide a rank selector for domain through family. Each legend
uses at most 20 color categories; smaller taxa are grouped as Other and missing
assignments are Unassigned. It reports the number of distinct taxa, unassigned
proteins, and the minimum and maximum protein counts among individual taxa.

In either view, enter accessions in **Protein 1** and **Protein 2** and click
**Find path**, or select proteins on the plot. Once a path is available,
**Open path in COBALT** opens NCBI COBALT in a new tab with the path accessions
prefilled in order. Review the list and start the alignment on COBALT. The
button does not submit an alignment automatically.

`path_alignment.png` shows a MAFFT multiple alignment of the path
`WP_211331434.1 → WP_013899298.1 → WP_149568004.1 → WP_084221535.1 → UJG43765.1`.
The protein rows show amino-acid letters and gaps; green segments mark identical
residues in neighboring proteins at the same alignment column. The alignment
is one compact, continuous block. The count and percentage beside each
comparison refer to the entire alignment, and the denominator is the number of
columns where both proteins have residues. Proteins were retrieved from NCBI
and aligned in this order with MAFFT 7.525 using `--inputorder`. The separate
`scripts/deepclust/search/path_msa.py` takes an accession-list file, retrieves
FASTA, and runs MAFFT; figure creation is a separate step.

`path_alignment_WP_114983294_WP_008591684.png` shows the ordered MAFFT
alignment for `WP_114983294.1`, `WP_172429958.1`, `WP_014415426.1`,
`QQG46296.1`, `WP_012062992.1`, `WP_128425682.1`, `WP_094245853.1` and
`WP_008591684.1`. Green lines mark identical non-gap residues between
adjacent proteins. Full recorded NCBI taxonomic lineages follow the alignment.
Percentages use the full alignment and count positions where both proteins
have a residue.

`path_alignment_WP_014556297_WP_232503970.png` shows 36 proteins in the
requested order, aligned using MAFFT 7.525 with `--inputorder`. Green marks
identify identical non-gap residues in adjacent proteins; the counts and
percentages use columns where both proteins have residues. Recorded full
lineages follow the alignment. The alignment contains 794 columns.

`path_alignment_WP_006772665_WP_013756513.png` shows the six proteins on the
score-based path between these accessions. MAFFT aligned the NCBI protein
sequences in path order; the 1,491-column figure shows identical non-gap
residues between neighboring rows with green marks. The counts use columns
where both proteins have a residue, and full recorded lineages appear at right.

`cog1061_network.html` is a self-contained interactive network of the 2,940
COG1061 proteins. Download it and open it in a recent browser. Its all-pair
weighted stress layout and orange path use average directional bit scores and
the same logarithmic direct distance: `1 - log1p(score - 37) / log1p(2310 - 37)` for
scores at least 37. The 2,310-bit maximum is observed among distinct protein
pairs; self-scores are excluded and no upper score cap is applied. Below 37,
pair distances are shortest-path sums through retained links. The connected
37-bit graph has 1,736,066 retained pairs and supplies distances for 2,584,264
other pairs. Two-dimensional positions approximate all 4,320,330 distances
(Pearson correlation 0.825); individual errors can be substantial. Retained
direct distances are preserved even where a shorter indirect route exists.
The E-value cutoff controls displayed links without recalculating positions.
The histogram separates links passing the cutoff from those excluded. Taxon
filters, protein details and a 2× view are available in the page. The heatmap
and UMAP retain their separately documented 813-bit capped metric.

The network's 37-bit threshold defines the connected graph used to infer
missing pair distances; it is not the E-value cutoff in the display. Each
retained edge uses its direct distance even if an indirect route is shorter.
Other pairs use the sum of link distances along their shortest path. These
sums can exceed 1, and the combined direct-and-path matrix need not satisfy
the triangle inequality. The strongest observed pair gets distance zero from
normalization; zero does not imply identical sequences. The E-value slider
controls observed links, using the larger of the two directional E-values.
The orange score-based path is independent of that slider.

For example, `WP_015210461.1` and `QQO53229.1` average 23.5 bits and do not
have a retained direct link. Their shortest-path distance is 1.836; their
separation in the fitted 2-D view is 2.068. The latter is an approximation,
not a biological or phylogenetic distance. `WP_211785592.1` and
`WP_242152016.1` have target distance 0.197 and 2-D separation 0.203.

The layout minimizes weighted squared error using `w(d) = 1/(1+d)^4`, where
`d` is the target distance. This gives shorter distances more influence. The
following comparisons use unweighted RMSE so different objectives can be
compared on the same scale. The close-pair diagnostics use the reporting
threshold `d ≤ 0.2`; it is not a threshold in the fitting algorithm.

| Fit | All-pair RMSE | Close-pair RMSE | Close pairs placed over 1 unit apart |
| --- | ---: | ---: | ---: |
| Equal weight | 0.2520 | 0.1928 | 1,137 |
| `1/(1+d)` | 0.2513 | 0.1690 | 1,256 |
| `1/(1+d)^2` | 0.2449 | 0.1052 | 9 |
| `1/(1+d)^4`, final | 0.2505 | 0.0909 | 0 |

The last fit prioritizes close pairs; the squared-weight fit has lower
all-pair RMSE. Different initial coordinates can lead to different local
optima. The final fit restarted from the fourth-power layout after moving 18 proteins
toward their significant neighbors, then refit **all** coordinates against the
complete distance matrix. To choose the restart positions, it considered pairs
whose larger directional E-value was below `1e-87` and whose displayed distance
exceeded 0.5. It repeatedly moved the endpoint whose move to the mean position
of its distant significant neighbors most reduced the number of such pairs.
After refitting, 4 of 131,566 significant pairs remained over 0.5 units apart,
down from 54. This E-value criterion was used only to choose starting positions;
the final fitting objective still uses every pair and the same score-based
weight. The recorded weighted mean squared error is 0.04083; the unweighted
all-pair RMSE is 0.25053.

The distance calculation script is `scripts/deepclust/plots/layout_cog1061_all_pair_stress.py`;
`scripts/deepclust/plots/layout_cog1061_weighted_stress.py` fits the weighted
layout. Both accept explicit input and output paths; the weighted script also
requires the weight power. The final restart input is stored on the server at
`/netmnt/vast01/cbb01/tolstoy/deepclust/searches/cog1061/similarity_network/score_evalue_restart/initial.tsv`.
The fit used SciPy L-BFGS-B. Output coordinates and fit statistics are
`cog1061_score_stress_coordinates.tsv` and `cog1061_score_stress_summary.json`.
The 2,940 × 2,940 pair-distance matrix is a headerless row-major little-endian
float32 file, in the order of the protein metadata. The matrix used here is at
`/netmnt/vast01/cbb01/tolstoy/deepclust/searches/cog1061/similarity_network/score_all_pairs/distances.f32`;
it contains both triangles and has a zero diagonal. It occupies 34,574,400
bytes and is not required to open the self-contained HTML.

`cog1061_network_3d.html` is a separate rotatable 3-D view of the same 2,940
proteins. Drag to rotate, Shift-drag to pan, and use the wheel to zoom. The
screen is a projection, so apparent 2-D proximity depends on viewing angle;
a selected path reports its endpoints' actual 3-D separation. Its layout uses
the same 4,320,330 target distances but fits three coordinates with **equal
weight for every pair**, minimizing squared distance error. Initialization used
the previous optimized 3-D coordinates; two starts were tested, and the fit
with the lower total squared error was retained. Results:

| Measure | Weighted 2-D | Previous weighted 3-D | Equal-weight 3-D |
| --- | ---: | ---: | ---: |
| All-pair distance RMSE | 0.25053 | 0.18067 | 0.16694 |
| RMSE for target distance ≤ 0.2 | 0.09089 | 0.06287 | 0.09899 |
| Correlation of target and displayed distances | 0.825 | 0.880 | 0.910 |
| Pairs with both E-values < 1e-87 and separation > 0.5 | 4 | 7 | 63 |

Equal weighting reduced total error but increased errors among some close
pairs. For example, `WP_011077303.1` and `WP_196372101.1` have a path-based
target distance of 1.589 but a fitted 3-D separation of 0.640. A path-based
target is a graph-derived estimate, not a validated evolutionary distance.
The calculation script is `scripts/deepclust/plots/layout_cog1061_weighted_3d.py`;
`cog1061_score_3d_coordinates.tsv` contains the ordered coordinates. The
statistics and restart details for both views are recorded in
`cog1061_score_stress_summary.json`.

`cog1061_network_3d_lower_bound.html` is a separate experimental 3-D view.
It fits the same score-based direct distances for the 1,736,066 pairs at or
above 37 bits. For the 2,584,264 pairs below 37, their graph shortest-path
values are treated as **lower-bound targets**: a pair contributes squared
error only when its 3-D separation is below that value. Every pair has equal
weight. The graph-derived value is a modeling assumption, not a proven
biological lower bound.

| Measure | Equal-weight exact targets | Lower-bound test |
| --- | ---: | ---: |
| Direct-pair RMSE | 0.14370 | 0.13475 |
| Below-37 pairs falling below their target | 52.67% | 12.64% |
| Below-37 shortfall RMSE | 0.14307 | 0.05117 |
| Both E-values < 1e-87 and 3-D separation > 0.5 | 63 | 85 |

`WP_011077303.1` / `WP_196372101.1` have a path-based lower-bound target of
1.589 and 3-D separation 1.619 in the test, versus 0.640 in the exact-target
view. The ordinary all-pair RMSE in the lower-bound test is 0.366, versus
0.167 for exact targets; this includes overshooting below-37 targets, which the
lower-bound objective deliberately does not penalize. The new fit reduces
shortfalls but increases the number of significant-link separation outliers.

The calculation script is `scripts/deepclust/plots/layout_cog1061_3d_lower_bound.py`;
`cog1061_score_3d_lower_bound_coordinates.tsv` contains ordered coordinates.
The initial coordinates were the equal-weight exact-target 3-D layout; all pairs
were given equal weight. Fit statistics are in the shared
`cog1061_score_stress_summary.json` under `three_dimensional_lower_bound`.

`cog1061_network_2d_lower_bound.html` applies a weighted lower-bound objective
in two dimensions. Retained pairs use their direct target distances; below-37
pairs are penalized only for falling below their graph-derived bounds. Each
pair uses weight `1/(1+d)^4`, where `d` is its target or bound. Two starting
layouts were tested; the fit started from the current weighted 2-D view had
the lower weighted objective and was retained.

| Measure | Current weighted 2-D | Equal-weight lower-bound 2-D | Weighted lower-bound 2-D |
| --- | ---: | ---: | ---: |
| Direct-pair RMSE | 0.18123 | 0.20727 | 0.18774 |
| Below-37 pairs closer than their bound | 49.88% | 19.33% | 19.11% |
| Below-37 shortfall RMSE | 0.23186 | 0.10682 | 0.12022 |
| Both E-values < 1e-87 and 2-D separation > 0.5 | 4 | 1,660 | 76 |

The lower-bound objective permits above-bound distances without penalty. For
example, `WP_011077303.1` / `WP_196372101.1` have a lower-bound target of
1.589 and fitted 2-D separation of 2.705. Graph-derived lower bounds remain
modeling assumptions rather than proven biological bounds. Ordered coordinates
are in `cog1061_score_2d_lower_bound_coordinates.tsv`; fit statistics are in
`cog1061_score_stress_summary.json` under `two_dimensional_lower_bound`.
The calculation script is `scripts/deepclust/plots/layout_cog1061_2d_weighted_lower_bound.py`.

The network builder and templates are also in `scripts/deepclust/plots/`,
alongside the significance-matrix preparation and CLANS export scripts. The
short [network guide](cog1061_network_guide.md) explains how to download and
use the pages.

`cog1061_tsne.html` shows the same 2,940 proteins using scikit-learn t-SNE
with precomputed distances, perplexity 30, random initialization, and seed 42.
The view supports the same taxonomy selection, path selection, and COBALT link
as the UMAP view. Download and open it locally in a recent browser.

For the current distance matrix, the t-SNE plot has 2,155 of 2,940 nearest
neighbors matching an input nearest neighbor, counting ties, versus 1,400 for
UMAP. Trustworthiness at 15 neighbors is 0.985 for t-SNE and 0.977 for UMAP;
these are local-neighborhood measures, not proof of evolutionary structure.
The input has zero-distance ties caused by score capping. Global distance
correlations are low (Pearson 0.267 for t-SNE, 0.102 for UMAP). See
`tsne_coordinates.tsv` and `tsne_quality.json`; the calculation script is
`scripts/deepclust/plots/run_cog1061_tsne.py`.
