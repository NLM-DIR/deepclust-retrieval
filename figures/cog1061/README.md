# COG1061 visualizations

`cog1061_heatmap.html` is a self-contained interactive pairwise distance
heatmap. Download it and open it in a recent browser. The rows and columns use
the same average-linkage order. Each cell shows one minus the average of the two
directional self-normalized MMseqs2 bit scores, the same dissimilarity used
for clustering; hover shows the two original directional scores. Phylum colors appear on both axes; selecting
a phylum in the legend or a taxon from a selected protein's lineage highlights
its rows and columns. Zoom, pan, hover for pairwise scores, and search by
accession. All 2,940 proteins and 8,643,600 directed scores are included.
The square heatmap starts at 2× in both directions, and can extend beyond the
viewport. Scroll the page or drag to move around it; Fit shows the entire
matrix. Use the mouse wheel and drag to zoom and pan further.
Clicking a heatmap cell selects its row and column proteins and shows a path
between them. The clicked cell stays marked in magenta. Each step shows its
organism and compact taxonomy; expand a step to see its
protein name and full lineage. The path maximizes its weakest
link, using the lower of the two directional self-normalized scores; among
equally optimal paths, the fewest-link path is shown. No E-value or other
threshold is imposed. Path proteins' rows and columns are highlighted and
their pairwise cells are orange. A path may contain one or multiple links;
numbered cells and arrows show its trajectory, with each cell representing the
current protein's row and the next protein's column. Each step reports the
taxonomic divergence and last shared taxon. Each pair's displayed scores come
from the best reported MMseqs2 local hit in each direction. The path is not evidence of the
original COG construction links.
The scores come from the unrestricted search, so many are weak; the ordering
is a similarity clustering, not a phylogenetic tree or original COG link graph.

The matrix preparation, clustering and HTML builder are respectively
`scripts/deepclust/plots/prepare_cog1061_similarity_matrix.py`,
`scripts/deepclust/plots/cluster_cog1061_similarity.py`, and
`scripts/deepclust/plots/build_cog1061_heatmap_html.py`. The HTML template is
`scripts/deepclust/plots/cog1061_heatmap_template.html`.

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
same proteins. Points are colored by phylum. Select two points or search for
accessions to show the best path and its taxonomic transitions; select a phylum
or a lineage taxon to highlight its proteins. The plot is enlarged in both
directions; scroll the page, zoom with the mouse wheel, drag to pan, and use
Reset view to return to the initial scale. The path uses the same algorithm
as the heatmap and the original directional scores, rather than distances in
UMAP. Download the HTML and open it in a recent browser.

UMAP 0.6.0 used the precomputed symmetric dissimilarity, 15 neighbors,
minimum distance 0.1 and random seed 42. The 2D plot is approximate: 457 of
2,940 points (15.5%) have a nearest neighbor that is also a nearest neighbor
in the input distances, including ties. The Pearson correlation across pairwise
distances is 0.242. See `umap_coordinates.tsv` for coordinates and
`umap_quality.json` for the recorded parameters and fidelity statistics. These
coordinates do not establish evolutionary distances or orthology.

The build scripts are `scripts/deepclust/plots/run_cog1061_umap.py` and
`build_cog1061_umap_html.py`; the HTML builder reuses the path functions from
`cog1061_heatmap_template.html`. Both scripts take their input and output paths
explicitly. UMAP and its dependencies are required to compute new coordinates;
the generated HTML does not need Python or a server.

`cog1061_score_distribution.png` shows the full distribution of scores averaged
across both directions for the 4,320,330 distinct protein pairs. It marks the
37-bit graph cutoff and the 2,310-bit maximum among the retained pairs. The
histogram excludes self-comparisons; its vertical axis is logarithmic. These
selected bounds are an analysis of the score matrix; the heatmap and UMAP above
still use the previously documented self-score normalization.
