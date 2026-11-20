# Combined days: first-query alignment with the motif filter

[Tree + alignment PNG](combined_days_motif.tree.png) · [A3M](combined_days_motif.a3m) · [Full sequences](combined_days_motif.full_proteins.faa) · [Newick](combined_days_motif.tree.nwk)

**3,050 proteins plus both queries** are included: **1,836 original first-day
proteins and 1,214 new second-day proteins**. Every ordinary protein has
xD[DN]x at S_fiordicum_EVE positions 116–119. Both queries are exempt.
These new files preserve all previous first-day and second-day results.

The two input sets have 1,978 and 1,973 proteins, sharing 666 exact
accession/version identifiers. Their union therefore contains 3,285 proteins,
including 1,307 additions from the second day. All shared complete protein
sequences agree. No sequence-based deduplication is applied to distinct IDs.
The motif filter excludes 235 proteins: 142 original and 93 newly added.
The complete decision table retains every inclusion/exclusion and its motif.

## Display

The tree PNG includes the alignment as its last column, with identical row
centers throughout. The separate alignment PNG has been removed.

- **NEW column and [NEW] label:** proteins absent from the entire first-day set.
- **R/D/C/N squares:** original first-day flags for original/shared proteins;
  second-day flags for newly added proteins. Membership in both days is also
  preserved separately in the table. Flags indicate source-search membership,
  not a new first-query whole-database search.
- **Query 1, S_fiordicum_EVE:** yellow row, red star, the alignment reference.
- **Query 2, I_unifasciatus_EVE:** lavender row, purple diamond, explicitly retained
  despite gaps across motif positions. The two queries are at rows 715 and 716.
- Family colors, names, taxonomic labels and row guides follow the preceding
  figures. A star beside an ordinary accession means absent from its R set.
- Bit-score bars use first-query pairwise DIAMOND scores on one global 0–1
  min/max scale. Query 1 is fixed at 1.0; query 2 uses its measured score.

## Alignment, motif selection and tree

All union proteins and the second query were aligned independently against the
full 186-aa first query using exhaustive DIAMOND traceback. Every retained
aligned substring was checked against its complete source protein. The best
HSP determines each projection. The permissive reporting E-value is for
traceback capture; no additional first-query significance cutoff was applied.
The selected proteins are filtered only by the requested motif rule. No motif
position is supplied to DIAMOND, and no alignment is clipped at that position.
The executable and all scoring/search/output options match yesterday's DIAMOND
command; only database and output paths differ. One invocation processes every
protein and the second query with those same parameters.

The regex `[^-]D[DN][^-]` is evaluated at query columns 116–119 after removing
lowercase insertion characters. Each x is any non-gap residue. All 186 query
columns are retained in the tree input and PNG. A3M preserves lowercase
insertions; the PNG/tree omit those insertion columns and unaligned flanks.
This is a set of independent query projections, not a multiple-sequence
alignment. Alignment rows exactly follow the new tree's order. Conserved-column
statistics exclude both queries; gaps count against conservation. A consensus
dash means no standard amino acid is observed in that column. Positions
174–186 contain first-query residues, but none of the 3,050 protein alignments
covers them; the consensus therefore ends with 13 dashes. These are not
deletions in the first query or evidence that the source proteins end there.

Query 2 aligns to first-query positions 6–87, with 63.2 bits, 34.1% identity and
94.3% query-2 coverage. Its motif window is `----`; it is deliberately retained.
Its E-value is 3.79e-08 using the original full DeepClust statistical database
size. This pairwise result is not a new whole-database search result.

FastTree 2.1.4 was run anew with JTT+CAT20, seed 42 and SH-like local supports.
The tree is unrooted with an arbitrary drawing origin. Partial local alignments
and the short reference region limit evolutionary interpretation.

All first-day proteins were realigned, including NCBI additions previously
represented by native BLAST HSPs. Consequently, `GenBank_QRW42735.1` and
`GenBank_XGU11772.1` now have `GDN-` in the best DIAMOND traceback and are excluded.
They account for the difference from the former 1,838-protein motif subset.
Their old results remain unchanged. The second-day source set includes its
previously documented, explicitly authorized two-hit DeepClust amendment.

## New files

| File | Contents |
|---|---|
| `combined_days_motif.tree.png` | Combined tree, NEW/source columns, query highlights, scores and the conserved-residue alignment as the last column. |
| `combined_days_motif.a3m` | All retained pairwise projections, lowercase insertions and source flags. |
| `combined_days_motif.tree.nwk` | New topology, branch lengths and local support. |
| `combined_days_motif.full_proteins.faa` | Complete retained protein sequences and both complete query sequences. |
| `combined_days_motif.membership.tsv` | Retained proteins/query 2, NEW marker, selected source flags and both days' original flags. Query 1 has no source membership. |
| `combined_days_motif.filter_decisions.tsv` | All 3,285 proteins and query 2, motif windows and retention reasons. |
| `combined_days_motif.scores.tsv` | Best first-query DIAMOND HSP for every target, all coverage columns and gapped strings. |
| `combined_days_motif.conservation.tsv` | Consensus, coverage, gaps and highlighted first-query positions. |
| `combined_days_motif.commands.json` | Exact DIAMOND and FastTree commands. |
| `combined_days_motif.tree.log` | FastTree inference diagnostics. |
| `combined_days_motif.complete.json` | Counts, methods, input/output fingerprints and validation, including exact DIAMOND parameter comparison. |
| `combined_days_motif.plot_data.json` | Rendering metadata: both queries, selected source markers, family assignments and plotted scores. |
| `combined_days_motif.README.md` | This guide. |

The scoped scripts and explicit configuration are in [provenance](provenance/README.md#combined-days-motif-analysis).

## FastTree parameter check

Four approved alternatives (pseudocounts, WAG, both, and a more thorough search)
preserved the separated filovirus group. None reunited all labeled Filoviridae.
The current tree is unchanged. See the [comparison, supports and alternative trees](fasttree_parameters/README.md).
