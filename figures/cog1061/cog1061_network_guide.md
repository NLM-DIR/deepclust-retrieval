# COG1061 interactive network

The network contains 2,940 COG1061 proteins and their observed MMseqs2 similarity links. The HTML file is about 30 MB, so GitHub may not display a preview. Download it and open it in a browser on your own computer.

## Download and open on a Mac

Open **Terminal on your Mac** and run:

```bash
curl -L -o ~/Downloads/cog1061_network.html \
  https://raw.githubusercontent.com/tolstoy-cbb/deepclust-retrieval/main/figures/cog1061/cog1061_network.html
open ~/Downloads/cog1061_network.html
```

The page runs locally in a recent browser. It does not need the server after download, except when you choose to open a path in NCBI COBALT.

## Three-dimensional view

To download and open the separate 3-D view on a Mac:

```bash
curl -L -o ~/Downloads/cog1061_network_3d.html \
  https://raw.githubusercontent.com/tolstoy-cbb/deepclust-retrieval/main/figures/cog1061/cog1061_network_3d.html
open ~/Downloads/cog1061_network_3d.html
```

Drag the graph to rotate it; Shift-drag pans, and the wheel zooms. A 2-D screen
projection can make points at different depths overlap. After choosing a path,
the page reports the endpoints' actual 3-D separation. The 3-D layout fits the
same target distances with equal weight for every pair.

A separate [lower-bound test](cog1061_network_3d_lower_bound.html) treats each
below-37 graph-path distance as a lower-bound target rather than an exact
target. Download it on a Mac with:

```bash
curl -L -o ~/Downloads/cog1061_network_3d_lower_bound.html \
  https://raw.githubusercontent.com/tolstoy-cbb/deepclust-retrieval/main/figures/cog1061/cog1061_network_3d_lower_bound.html
open ~/Downloads/cog1061_network_3d_lower_bound.html
```

A separate [2-D lower-bound test](cog1061_network_2d_lower_bound.html) uses
the same lower-bound rule in two dimensions, with weight `1/(1+d)^4` to give
closer pairs more influence. To download it on a Mac:

```bash
curl -L -o ~/Downloads/cog1061_network_2d_lower_bound.html \
  https://raw.githubusercontent.com/tolstoy-cbb/deepclust-retrieval/main/figures/cog1061/cog1061_network_2d_lower_bound.html
open ~/Downloads/cog1061_network_2d_lower_bound.html
```

The bound is a modeling assumption. See the comparison and its limitations in
the [visualization documentation](README.md#cog1061-visualizations).


## Use the network

- **Find a path:** enter accessions in Protein 1 and Protein 2 and select **Find path**. Hover over a numbered path protein for its accession, name, and lineage. Its entry is highlighted on the right.
- **Display links:** select a protein or select **Show all passing links**. The list of directly linked proteins supports multiple selection; on a Mac, hold Command while clicking.
- **Change the cutoff:** use the E-value slider or enter a value. The histogram shows displayed links filled and links excluded by the cutoff outlined. The red line marks the cutoff. At permissive cutoffs, millions of links can take time to draw; the page draws them in batches and reports progress.
- **Filter taxonomy:** select a rank, then select taxa in the list. Sort by name or protein count; use **Select all** and **Deselect all** to control visibility. Under **Other taxa**, choose **Hide** or **Show faded**. In faded mode, protein dots outside the selection remain visible in a lighter color; links retain their normal appearance. On a Mac, hold Command while clicking to select individual taxa.
- **Navigate:** drag to pan, use the mouse wheel or trackpad to zoom, and use **Reset view** to restore pan and zoom. **2× view** enlarges the graph; **1× view** restores its size.

The graph uses observed MMseqs2 links; a displayed link does not establish orthology. Its weighted all-pair stress layout and orange paths use the same logarithmic direct distance calculated from average directional bit scores, with a 37-bit threshold and the observed 2,310-bit maximum among distinct protein pairs; no upper score cap is applied. Pairs scoring below 37 use the shortest path through retained links. Changing the E-value cutoff changes the displayed links, not their positions. The fit gives close pairs more influence using the simple weight `1/(1+d)^4`; a two-dimensional layout can only approximate the target distances. Among 131,566 pairs with both directional E-values below `1e-87`, four are more than 0.5 layout units apart.

The 37-bit threshold defines the connected graph for path calculations. It is
separate from the E-value slider, which only changes displayed links. Direct
links keep their direct distance; weaker pairs use their shortest path. A
normalized distance of zero does not mean two proteins are identical. For the
formula, calculation details, example, and distance-matrix format, see the
[COG1061 visualization documentation](README.md#cog1061-visualizations).
