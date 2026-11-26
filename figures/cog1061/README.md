# COG1061 visualizations

`cog1061_heatmap.html` is a self-contained interactive pairwise similarity
heatmap. Download it and open it in a recent browser. The rows and columns use
the same average-linkage order, calculated from one minus the average of the
two directional self-normalized MMseqs2 bit scores. Each displayed cell keeps
its own query-to-target direction. Phylum colors appear on both axes; selecting
a phylum in the legend or a taxon from a selected protein's lineage highlights
its rows and columns. Zoom, pan, hover for pairwise scores, and search by
accession. All 2,940 proteins and 8,643,600 directed scores are included.
The square heatmap starts at 2× size; use its scrollbars or drag to move around it.
The Fit button shows the full matrix, and the 2× button restores the enlarged
view. Use the mouse wheel and drag to zoom and pan further.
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
