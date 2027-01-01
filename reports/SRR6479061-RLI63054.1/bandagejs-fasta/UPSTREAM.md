# BandageJS with FASTA export

This directory contains a customized snapshot of [BandageJS](https://github.com/GMOD/BandageJS), distributed under GPL-3.0-or-later. The upstream license is in `LICENSE`. The upstream source revision is `1fa6d367df1daf70fcd6c111dc49caf400333760`.

The page starts with the SRR6479061 annotated, coverage-prioritized k=25 paths. The original Open command can load another GFA file or URL. GFA input remains in the browser when a local file is opened.

For this graph, node colors distinguish predicted genes; gray indicates unannotated sequence and purple indicates overlapping annotations. Node tooltips and the details panel read the `AN:Z:` JSON annotations embedded in the GFA. Source-node depth is retained as a length-weighted mean per compacted segment. See the adjacent `coverage_path/README.md` for evidence and limitations.

Select a node to see the FASTA controls in its details panel. A node can be copied or downloaded, reversed, or added to a selection. Where an annotation spans multiple nodes, its nucleotide FASTA can be downloaded using the feature button; the integrase CDS includes its stop codon. Selected nodes can be downloaded as separate records or joined in selection order. Joining requires an oriented GFA link with an exact `M` overlap between each pair. The application checks the overlap sequence before joining.

For GFA input, merged-node lengths are corrected before layout by subtracting the verified overlaps between member segments. If a merged node cannot be resolved, its upstream length is retained and the selected-node panel warns that it may include overlaps.

For a merged display node, the extension follows the original member segments and GFA links in order and removes overlaps. It reports an error when it cannot resolve one sequence. Folded nodes, unknown sequences and links with non-`M` CIGARs cannot be joined by this extension.

`fasta-lib.mjs` contains sequence parsing, validation and FASTA generation. `fasta-extension.js` adds the controls and annotation tooltips. `app.js` is the upstream deployed bundle with hooks that correct transformed graph lengths and expose the view state, selected node and current source to the extension. `index.html` loads the extension and sets the initial graph. The remaining JavaScript, CSS and configuration files are the upstream deployed assets. The [upstream development guide](https://gmod.org/BandageJS/developing/) describes the source build and tests.
