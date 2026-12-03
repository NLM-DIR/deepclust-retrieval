# COG1061 results

These are the final domain-based analyses of COG1061 and related neighborhood
findings. The interactive HTML files are self-contained; download them to your
computer and open them in a browser. GitHub displays their source rather than
running them.

- [Interactive FastME domain tree](cog1061_domain_fastme_tree.html) and its
  [Newick tree](cog1061_domain_fastme_tree.nwk).
- [Interactive maximum-score domain tree](cog1061_domain_maximum_score_tree.html),
  [vector graphic](cog1061_domain_maximum_score_tree.svg),
  [tree links](cog1061_domain_maximum_score_tree_edges.tsv) and
  [link-stability results](cog1061_domain_tree_link_stability.tsv).
- [Five helicase neighborhoods](five_helicase_neighborhoods.md) and
  [bacterial-only recombinase-neighbor pairs](recombinase_bacterial_only_pairs.tsv).
- [Integrase split comparison](integrase_split_comparison.png).

## Domain trees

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
zoom and pan, and filter or color taxa. A compact unlabeled overview shows the full tree and its taxonomic color
distribution; clicking it navigates the scrollable main view. Click leaves to
select multiple domain entries and open their extracted sequences in the COBALT
input page. Each FASTA header includes its domain entry ID, protein name, and
the assignment at the currently selected taxonomic rank; the alignment is
submitted manually there. Internal junctions are not
proteins. The tree is a fit to score-derived distances, not an alignment-based
phylogeny. The HTML builder is `scripts/deepclust/plots/build_cog1061_fastme_html.py`.

The tree also shows COG2024 gene neighborhoods to the right of its labels.
Each tree entry has one row; for each position, COG assignments from all
genomic locations are shown side by side. Each outlined box represents a
protein and its set of COG assignments: several colors inside one box indicate
multiple COGs assigned to that protein, while separate boxes indicate different
proteins. For each protein accession, its COGs are the union of the COG2024
assignments across genomes. This union is displayed at every occurrence,
including genome locations without their own explicit assignment. The 11 positions run from five
preceding to five following protein-coding genes in the central protein's
transcriptional direction. Colors identify COGs; gray indicates no COG2024
assignment. Pausing the pointer over a box shows the COG description and up to
eight example locations. Locations and assignments come from the official
COG2024 gene and assignment tables; they are not a new homology search.
`scripts/deepclust/plots/cog1061_neighborhoods.py` builds the consolidated
neighborhood data used by the HTML builder.
Select tree entries and use **Show selected neighborhoods** to display their
±5 neighborhoods above the tree in selection order. The neighborhood panel
and tree overview can be shown or hidden independently. Taxon colors are
selected for separation in perceptual color space; similar colors become
unavoidable when a rank contains many taxa.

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
tree. Click nodes to select individual proteins, or enter two accessions and
use **Find path** to add every protein on that path to the selection. Use
**Show selected neighborhoods** above the graph to see their ±5 gene
neighborhoods in selection order. The
neighborhood panel and tree details can be shown or hidden independently.
`scripts/deepclust/plots/cog1061_besthit_neighborhoods.js` implements the
selected-node view; the tree builder embeds the COG2024 neighborhood data.
Both tree pages have a local control regression check: run
`node tests/test_cog_tree_controls.js` from the repository root. It exercises
selection, clearing, paths, panels, taxonomy, navigation, and COBALT controls
against a simulated DOM; it does not replace testing in a browser.
`cog1061_domain_maximum_score_tree.svg` is its static vector view and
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


## Neighborhood findings

The neighborhood table shows five genes on each side of five selected archaeal
and bacterial helicases. The recombinase table lists the examined cross-domain
pairs with an annotated recombinase near the bacterial protein only. The
integrase figure compares an intact integrase with two short RefSeq calls and
shows the local protein and DNA alignment; it does not establish an assembly
error.
