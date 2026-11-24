# Second-day nucleotide FASTA: completed retrieval

**1,966 of 1,973 proteins have retrieved nucleotide records: 4,245 distinct full
records, 133,130,699 bases and 4,293 protein–nucleotide relationships.**
All mapped parents were retrieved. Seven proteins remain unmapped; there are
**zero mapped-record sequence failures**. No translation was performed.

The scope is the full second-day hit set with E-value ≤10, without a motif filter.
It includes all parents returned in the saved mapping export, not a guarantee
of every possible occurrence in every provider.

## Server files

Complete nucleotide FASTA:

```text
/netmnt/vast01/cbb01/tolstoy/deepclust/searches/I_unifasciatus_EVE_20261120_092633/protein_nucleotide_retrieval/nucleotides/full_nucleotides.fna
```

Complete amino-acid FASTA:

```text
/home/tolstoy/DEEPCLUST.dir/github/deepclust-retrieval/alignments/I_unifasciatus_EVE_full_pairwise/full_proteins.faa
```

The nucleotide FASTA remains on the server. These are complete source records,
including IMG transcript contigs where that is the original source context.
IMG FASTA IDs are `taxon|scaffold`; the mapping notes retain that exact identifier.

| Provider | Requested proteins | With retrieved nucleotides | Unmapped |
|---|---:|---:|---:|
| IMG/M | 317 | 317 | 0 |
| MGnify | 1 | 1 | 0 |
| Metaclust | 17 | 13 | 4 |
| NR | 1,638 | 1,635 | 3 |
| Total | 1,973 | 1,966 | 7 |

## All unresolved proteins

The three NR IDs were rechecked through public coded_by, IPG and ELink. None
returned a nucleotide relationship. The existing internal NucWPLinks adapter
supports versioned WP accessions; these IDs are outside that adapter's scope.
This is an unresolved relationship, not proof that no source nucleotide exists.

- `GenBank_8KDB_A`
- `GenBank_9IP3_A`
- `GenBank_ZLNZP3`

All four legacy Metaclust project prefixes resolve through the documented JGI
legacy portal redirects: AmaraimetP72IA01 → 1036162, SwirhirootsSR2 → 1049132,
SwirhirootsSR3 → 1049136 and SwirhisoilCB2 → 1049144. Their original
`final.contigs.fa` metatranscriptome assemblies are listed as PURGED. The saved
Data Portal credential returned HTTP 401 on November 23; restoration was not
submitted. Exact contig headers and sequences remain unverified. Earlier plain
project-label searches missed these projects; they were not evidence of deletion.

- `metaclust_all_AmaraimetP72IA01_FD_contig_31_299584_length_537_multi_19_in_0_out_0_1`
- `metaclust_all_SwirhirootsSR2_FD_contig_31_8519505_length_702_multi_2_in_0_out_0_1`
- `metaclust_all_SwirhirootsSR3_FD_contig_31_27930099_length_353_multi_1_in_0_out_0_1`
- `metaclust_all_SwirhisoilCB2_FD_contig_41_6092037_length_7372_multi_5_in_0_out_0_4`

## Retrieval and validation

Existing validated common-cache sequences were reused by exact nucleotide
accession/version and full length. Internal ID2/idfetch bulk retrieval supplied
1,674 missing NR records in one FASTA. The maintained IMG batch driver recovered
all 317 scaffolds, reusing 162 and downloading 155 through direct exports.
All mapped MGnify and Metaclust records were already in the common sequence cache.
New verified sequences and relationships were saved in that persistent cache.

The internal NR fetch logged chunk warnings. All 222 downloaded records containing
N were compared with public nuccore EFetch; **all 222 were identical**, with zero
failed checks. No bases were invented, replaced or repaired. Exact IDs, observed
full lengths, nucleotide alphabet and cached sequence digests were verified.
The final FASTA contains one record per nucleotide FASTA ID, retaining every
protein-to-record relationship separately.

## Files in this result directory

| File | Contents |
|---|---|
| `protein_contigs.tsv` | Requested three-column table, sorted by contig length descending; unresolved entries last. |
| `protein_contigs.notes.tsv` | Retrieval status, context, nucleotide FASTA IDs and unresolved reasons. |
| `nucleotide_mapping_unresolved.tsv` | All seven unmapped proteins and their reasons. |
| `nucleotide_sequence_unretrievable.tsv` | Header-only file: no mapped-record sequence failures. |
| `nucleotide_retrieval.complete.json` | Counts, exact acquisition commands, input/output fingerprints and validation. |
| `nucleotide_retrieval.README.md` | This completed-results report and server FASTA paths. |

The server output directory additionally contains `protein_to_nucleotide.tsv`
with full source mapping evidence, `protein_status.tsv`, `completion.json`,
`ncbi_public_check.json` and provider logs.

The one-time validation/export procedures are in `provenance/`:
`validate_nucleotide_downloads.py`, `publish_nucleotide_fasta.py` and
`second_day_nucleotides.config.json`. Each script takes `--config CONFIG`.
The existing IMG batch script and internal bulk-fetch commands are recorded in
the completion receipt. The configuration keeps source/cache/output paths explicit.
