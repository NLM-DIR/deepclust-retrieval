# COG1061 visualizations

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
