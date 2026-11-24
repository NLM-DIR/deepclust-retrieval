# Combined-day independent global alignments

[Download the A3M](combined_days_global_pairwise.a3m)

The 186-aa S. fiordicum query was aligned independently to every protein ID
in the union of the two days' full-hit FASTAs. This is **3,678 IDs**: 1,705
first-day-only, 1,700 second-day-only and 273 exact IDs present on both days.
There are 3,285 accession/version identities after reconciling the existing
`NR_` and `GenBank_` labels; all 393 label pairs remain separate rows. Shared
IDs and label-pair sequences were checked for exact equality. Neither query
sequence is included as a subject, and no motif or sequence-coverage filter was
applied. The first A3M row is the S. fiordicum query.

Each subject was aligned separately with EMBOSS Needle 6.6.0 using EBLOSUM62,
gap-open 10, gap-extension 0.5, end-gap penalties enabled, end-open 10 and
end-extension 0.5. The result is a set of independent global pairwise
alignments, not a multiple-sequence alignment. Each was projected onto all 186
query positions: uppercase residues and `-` occupy query columns, lowercase
residues represent internal insertions relative to the query, and subject
flanks outside the query boundaries are omitted. Original stop symbols are
preserved; 18 projected rows contain `*`. The full global pairs and original
subject sequences are retained in the search output directory.

All 3,678 unprojected Needle subject sequences and all query sequences were
checked against their original full FASTA sequences before projection. Every
projected row has 186 query columns. Headers mark exact-ID membership with
`first_day=1/0` and `second_day=1/0`.

For the 1,978 first-day proteins, mean coverage of query positions was 96.38%
for global alignment versus 63.37% in the prior local query-anchored alignment;
coverage increased for 1,976 proteins and decreased for two. Global alignment
can assign weakly related residues to query columns; coverage is not proof of
homology or of improved alignment accuracy.

The one-time calculation used the input query and both full-protein FASTAs,
with this Needle command (paths shown here symbolically):

```bash
needle -auto -asequence query.faa -bsequence combined_proteins.faa \
  -gapopen 10 -gapextend 0.5 -endweight Y -endopen 10 -endextend 0.5 \
  -datafile EBLOSUM62 -aformat3 fasta -outfile needle_global.alignments.fasta
```

The complete alignment and projection summary are on the server under:

```text
/netmnt/vast01/cbb01/tolstoy/deepclust/searches/S_fiordicum_EVE_full_ultra_e10_20261119_154212/full_hits_pairwise/global_pairwise/
```

A3M SHA-256: `f0dbab8fd426f9c057b8d25ee028df62a45e8aa54f9cb1247f76c125a1e095d5`
