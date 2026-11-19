# Query-anchored A3M from 331 independent pairwise alignments

[View/download A3M](query_anchored.a3m) · [Pairwise scores, coordinates and gapped alignments](pairwise_alignments.tsv)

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
