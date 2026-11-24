# Second day: full-hit protein-to-contig table

[Three-column table](protein_contigs.tsv) · [Full protein FASTA](full_proteins.faa) · [Mapping notes](protein_contigs.notes.tsv)

The table covers **all 1,973 proteins** in this day's combined
representative-expansion, full DeepClust, ClusteredNR and NR hit set, with a
qualifying E-value **≤10** against this day's query. Every protein was checked
against its recorded search scores; the largest best E-value is 9.9.
No motif filter is applied. The query itself is not a hit and is excluded.

| Item | Count |
|---|---:|
| Proteins | 1,973 |
| Proteins with a nucleotide/contig ID | 1,966 |
| Unresolved proteins | 7 |
| Distinct protein–contig pairs | 4,293 |
| Table rows, including unresolved entries | 4,300 |

`protein_contigs.tsv` has exactly `protein_id`, `contig_id`, `contig_length`
(tab-separated), sorted by contig length descending with unresolved rows last. Length is the reported full nucleotide-record length in bases,
not protein length or a CDS span. Multiple parents remain separate rows.
Unresolved proteins remain as rows with blank contig ID and length.

Protein IDs exactly match the FASTA headers and the published source-membership
table. Local `NR_`/`GenBank_` wrappers were reconciled by exact accession/version
when joining the saved mapping export; the published per-day ID is preserved.
No accession version was changed and no sequence similarity mapping was added.

`protein_contigs.notes.tsv` preserves mapping status, sequence context, reason,
taxon and the existing nucleotide FASTA identifier where available. In particular,
IMG nucleotide FASTA headers may be `taxon|scaffold`, while the main table's
`contig_id` is the source scaffold ID. A mapped nucleotide record may be a
transcript or another source record, not necessarily a genomic scaffold.

All 1,966 mapped proteins now have retrieved nucleotide records. All 4,293
mapped relationships were retrieved, yielding 4,245 distinct full records.
Seven proteins remain unmapped, with no mapped-record sequence failures.
See [the nucleotide retrieval report](nucleotide_retrieval.README.md) for the
server FASTA path and every unresolved accession.

## FASTA paths

Full protein FASTA (all hits, no query):

```text
/home/tolstoy/DEEPCLUST.dir/github/deepclust-retrieval/alignments/I_unifasciatus_EVE_full_pairwise/full_proteins.faa
```

Existing retrieved nucleotide FASTA on VAST:

```text
/netmnt/vast01/cbb01/tolstoy/deepclust/searches/I_unifasciatus_EVE_20261120_092633/protein_nucleotide_retrieval/nucleotides/full_nucleotides.fna
```

## Files and reproducibility

| File | Contents |
|---|---|
| `protein_contigs.tsv` | Requested three-column table, including unresolved proteins. |
| `protein_contigs.notes.tsv` | Context, candidate/official status, unresolved reasons and nucleotide FASTA identifiers. |
| `full_proteins.faa` | Complete amino-acid sequences for every protein in the table; no query or motif filter. |
| `protein_contigs.complete.json` | Input paths/fingerprints, counts, output hashes and validation. |
| `protein_contigs.README.md` | This guide. |

The one-time export procedure and explicit paths are in the first-day directory:
[script](../S_fiordicum_EVE_full_pairwise/provenance/export_day_contig_tables.py),
[configuration](../S_fiordicum_EVE_full_pairwise/provenance/export_day_contig_tables.config.json).
Run with `python export_day_contig_tables.py --config CONFIG`. It reuses completed
mapping exports and cached protein FASTAs; it does not issue new provider requests.
It checks all IDs, qualifying scores, full sequence availability, positive lengths
and conflicting protein–contig lengths before publishing the tables.

[Other day’s table and FASTA](../S_fiordicum_EVE_full_pairwise/protein_contigs.README.md).

## Metaclust source-project verification (November 23)

The 4 unresolved Metaclust proteins now have verified JGI project identities.
Their original assembly files are listed as PURGED. Data Portal authentication
returned HTTP 401, so restoration was not submitted and no new DNA was added.
The notes table records the project IDs and blocker. Contig IDs and lengths stay
blank until the exact original FASTA records are retrieved and verified.
Protein FASTA membership is unchanged; every existing nucleotide FASTA header
and sequence length was checked against the updated mapping export.
