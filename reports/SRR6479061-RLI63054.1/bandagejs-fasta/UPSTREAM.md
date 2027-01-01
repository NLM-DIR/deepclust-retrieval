# BandageJS with FASTA export

This directory contains a customized snapshot of [BandageJS](https://github.com/GMOD/BandageJS), distributed under GPL-3.0-or-later. The upstream license is in `LICENSE`. The upstream source revision is `1fa6d367df1daf70fcd6c111dc49caf400333760`.

The page starts with the SRR6479061 annotated, coverage-prioritized k=25 paths. The original Open command can load another GFA file or URL. GFA input remains in the browser when a local file is opened.

For this graph, node colors distinguish predicted genes; gray indicates unannotated sequence and purple indicates overlapping annotations. Node tooltips and the details panel read the `AN:Z:` JSON annotations embedded in the GFA. Source-node depth is retained as a length-weighted mean per compacted segment. See the adjacent `coverage_path/README.md` for evidence and limitations.

Select a node to see its FASTA controls and annotations. Click multiple nodes to toggle them in the persistent selection panel. **Copy selected FASTA** joins directly linked nodes in selection order, checking oriented links and overlaps. **Find best-coverage path** finds a non-repeating oriented route through the selected nodes in order and outlines all its nodes; **Copy path FASTA** copies that complete sequence. A selected node can be reversed for selected-node copying. Where an annotation spans multiple nodes, its nucleotide FASTA can be downloaded using the feature button; the integrase CDS includes its stop codon.

Open **Translate sequence** in the selection panel to translate either the selected nodes or a marked path. Choose an NCBI genetic code, then select **Translate CDS** for the selected orientation and frame, or **Find longest ORF** to search both strands for the longest complete start-to-stop ORF. Coordinates refer to the combined nucleotide sequence. Protein FASTA can be copied or downloaded. Context-dependent stop codons are treated as stops for the ORF search; ambiguous codons translate as X.

At each fork, path finding prefers the next node with the highest coverage and compares later nodes when coverage is tied. It reports unresolved ties and missing coverage on competing routes instead of assigning a value. GFA nodes without a usable depth or count tag are treated as having unavailable coverage, even if the upstream display would otherwise use a fallback. This is a coverage-prioritized path, not evidence of long-range phasing.

For GFA input, merged-node lengths are corrected before layout by subtracting the verified overlaps between member segments. If a merged node cannot be resolved, its upstream length is retained and the selected-node panel warns that it may include overlaps.

For a merged display node, the extension follows the original member segments and GFA links in order and removes overlaps. It reports an error when it cannot resolve one sequence. Folded nodes, unknown sequences and links with non-`M` CIGARs cannot be joined by this extension.

`fasta-lib.mjs` contains sequence parsing, validation and FASTA generation. `coverage-path.mjs` implements the coverage-prioritized route search. `translate.mjs` and `genetic-codes.mjs` implement translation using NCBI code tables provided by Biopython. `fasta-extension.js` adds the selection, copying and annotation controls. `app.js` is the upstream deployed bundle with hooks for corrected lengths, selection, highlighting and view state. `index.html` loads the extension and sets the initial graph. The remaining JavaScript, CSS and configuration files are the upstream deployed assets. The [upstream development guide](https://gmod.org/BandageJS/developing/) describes the source build and tests.
