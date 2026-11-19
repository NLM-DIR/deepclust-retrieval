# Query-anchored A3M from 331 independent pairwise alignments

[Tree PNG](query_anchored.tree.png) · [Newick tree](query_anchored.tree.nwk) · [View/download A3M](query_anchored.a3m) · [Pairwise scores, coordinates and gapped alignments](pairwise_alignments.tsv)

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

## Tree from the existing alignment

[Tree PNG — all 332 tips](query_anchored.tree.png) · [Newick with local supports](query_anchored.tree.nwk) · [Inference log](query_anchored.tree.log)

The tree uses exactly the 186 query-position columns of the A3M: lowercase
insertions were removed, without realigning or changing the retained residues.
All 331 proteins and the query are retained as separate tips, including identical
aligned sequences (197 distinct rows). The figure highlights the query in red.
The tree is unrooted; its rectangular drawing origin is arbitrary, not an inferred
ancestor. Branch lengths are estimated substitutions per site.

FastTree 2.1.4 used its JTT model, CAT approximation with 20 rate categories,
and seed 42. Internal Newick labels are SH-like local supports from 1,000
resamples, not conventional whole-tree bootstrap proportions. Unknown X residues
(21 occurrences) were treated as missing information by FastTree, not replaced.
The inference command was `FastTree -nopr -seed 42`, with the match-column FASTA
streamed to standard input. No additional FASTA copy is retained.

To reproduce the input stream from the A3M:

```bash
python3 -c 'from Bio import SeqIO; import sys; [(sys.stdout.write(">"+r.id+"\n"+"".join(c for c in str(r.seq) if not c.islower())+"\n")) for r in SeqIO.parse("query_anchored.a3m", "fasta")]' | FastTree -nopr -seed 42 > query_anchored.tree.nwk
```

This is an exploratory tree of short, query-anchored local alignments. Protein
coverage varies and some rows contain only 28 residues, so it should not be
interpreted as a well-established evolutionary history of the full proteins.
See the [FastTree methods and documentation](https://morgannprice.github.io/fasttree/)
and [Price et al. (2010)](https://doi.org/10.1371/journal.pone.0009490).

Validation: all 332 input identifiers occur exactly once in the Newick output;
every input row has 186 match columns. The superseded compact TSV display and
abandoned 331-protein MAFFT work directory were removed. The A3M, pairwise
scores, conservation views and separate 70-member cluster alignment are preserved.
