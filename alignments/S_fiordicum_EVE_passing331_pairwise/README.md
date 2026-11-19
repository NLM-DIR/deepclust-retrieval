# Query-anchored A3M from 331 independent pairwise alignments

[Compact view: sequence first, protein ID second](query_anchored.compact.tsv) · [View/download A3M](query_anchored.a3m) · [Pairwise scores, coordinates and gapped alignments](pairwise_alignments.tsv)

**No multiple-sequence alignment algorithm was used.** Each of the 331 proteins
was independently aligned to the original query `S_fiordicum_EVE` with DIAMOND.
The best local HSP for each protein was projected onto the query's coordinates.
The file contains **332 rows: the query first, followed by 331 proteins**, with
**186 match positions in every row**.

These are the expanded cluster members with individual E-values <10 using the
full DeepClust database size. Gapped strings were exported by repeating the same
exhaustive DIAMOND scoring with `qseq_gapped` and `sseq_gapped` added to output.
All original score, coordinate and coverage fields were checked for exact agreement.

## A3M interpretation

- Uppercase residues correspond to query positions; `-` denotes no aligned residue.
- Lowercase residues are insertions relative to the query. Insertions from different
  proteins have not been aligned to each other.
- Positions outside a protein's local HSP are gaps. Unaligned subject flanks are
  omitted; their lengths and retained coordinates are recorded in the TSV.
- Each protein contributes its best HSP, not a combination of separate local hits.
- Input sequences were not corrected or replaced. The retained substring of every
  protein was verified against the original full sequence.

DIAMOND 2.2.8 does not directly export A3M. Its gapped tabular alignments were
converted by writing query-gap columns as lowercase insertions, query-residue
columns as uppercase residues/deletions, and padding unaligned query positions
with gaps. The reporting threshold was permissive for scoring; selection of these
331 proteins still requires E-value <10. See [validation details](validation.json).

## Compact display

`query_anchored.compact.tsv` has no header row: column 1 is the aligned sequence
and column 2 is the original protein ID, separated by a tab. Each protein occupies
one line, with the query first and proteins sorted by descending DIAMOND bit
score (ties: raw score descending, E-value ascending, accession). The A3M and
score table use the same protein order. Sequence case, insertions and gaps are unchanged
from the A3M; this is a display/export table, not an A3M file. Lowercase insertions
retain their original variable lengths, so raw character positions are not
necessarily query positions.

## Conserved query-position columns

[Monospaced coloured alignment](query_columns.conserved.png) · [Fixed-column text](query_columns.conserved.txt) · [Per-position counts](query_position_conservation.tsv)

These views hide lowercase insertion residues so that all 186 query positions
line up vertically. The A3M remains unchanged. All 331 proteins contribute equally;
the query is excluded from the counts. Teal intensity measures the count of the
most frequent standard amino acid divided by 331, so gaps and unknown residues
cannot inflate conservation. Grey bars show coverage. Gold stripes and text
carets mark the ten positions with the highest consensus counts (ties by position).
The TSV also reports agreement among known residues and coverage separately.

Query position 85 is G in 331/331 proteins. Position 91 is W in all 329 proteins
covering that position, with two gaps. These are observations within this selected
set of related sequences, without sequence weighting.
