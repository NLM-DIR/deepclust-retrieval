# S_fiordicum_EVE: example cluster alignment

[View the block alignment](alignment.aln) · [Aligned FASTA](alignment.fasta) · [Input FASTA](input.faa) · [Member scores](members.tsv)

This is the largest newly calculated cluster containing query hits: **70 full
protein sequences**, represented by `Environmental_JGI_Aquatic_Ga0228688_1000152`.
The original 186-symbol query `S_fiordicum_EVE` is included as the first row for
comparison; it was not a member of the clustering input. The alignment contains
**71 rows and 2,295 columns**. Member lengths range from 1,514 to 2,028 symbols.

Of these 70 members, **38** have individual DIAMOND E-values ≤10 against the
query, using the full DeepClust search-space size. All 70 members are included.
Membership in this cluster alone does not establish a significant query match
or protein function. `members.tsv` preserves the individual scores, coverage,
original DeepClust cluster IDs and the new cluster representative.

The members include **66 IMG proteins from 51 distinct IMG project labels**,
**3 NR proteins**, and **1 Metaclust protein**. Project labels were read from
accessions; they are not a verified count of independent biological samples.

The 4,816 proteins expanded from 42 representative hits were reclustered with
MMseqs2 at 30% sequence identity, 80% coverage of both proteins, and E-value
≤0.001. This example was selected from the resulting clusters.

## Alignment and validation

MAFFT v7.525, L-INS-i, on untrimmed full sequences:

```bash
mafft --amino --anysymbol --localpair --maxiterate 1000 \
  --thread 8 --inputorder input.faa > alignment.fasta
```

Run this from a writable copy with `TMPDIR` pointing to your allocated work
area. The query appears first, then the cluster representative; remaining rows
are ordered by their individual query E-values. `alignment.aln` displays the
same alignment in 60-column blocks with complete accession labels.

Validation confirmed that every input ID appears exactly once, all rows have
the same aligned length, and removing inserted gaps restores every original
sequence (case-insensitive). Original X and stop symbols are retained. See
[validation and file fingerprints](validation.json).
