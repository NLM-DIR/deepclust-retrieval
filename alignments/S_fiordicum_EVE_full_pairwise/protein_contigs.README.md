# First day: full-hit protein-to-contig table

[Three-column table](protein_contigs.tsv) · [Full protein FASTA](full_proteins.faa) · [Mapping notes](protein_contigs.notes.tsv)

The table covers **all 1,978 proteins** in this day's combined
representative-expansion, full DeepClust, ClusteredNR and NR hit set, with a
qualifying E-value **≤10** against this day's query. Every protein was checked
against its recorded search scores; the largest best E-value is 9.9.
No motif filter is applied. The query itself is not a hit and is excluded.

| Item | Count |
|---|---:|
| Proteins | 1,978 |
| Proteins with a nucleotide/contig ID | 1,972 |
| Unresolved proteins | 6 |
| Distinct protein–contig pairs | 7,532 |
| Table rows, including unresolved entries | 7,538 |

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

Of the proteins with records, 1,965 have retrieved official source relationships,
five have LOGAN sequence-search candidate contigs, and two use explicitly accepted
source-sequence variants. The candidate rows are not authoritative protein-to-contig
identifications; their status is preserved in the notes. All recorded candidate
contigs are included, not just the best candidate.

## FASTA paths

Full protein FASTA (all hits, no query):

```text
/home/tolstoy/DEEPCLUST.dir/github/deepclust-retrieval/alignments/S_fiordicum_EVE_full_pairwise/full_proteins.faa
```

Existing retrieved nucleotide FASTA on VAST:

```text
/netmnt/vast01/cbb01/tolstoy/deepclust/searches/S_fiordicum_EVE_full_ultra_e10_20261119_154212/nucleotide_retrieval/full_nucleotides.fna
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

[Other day’s table and FASTA](../I_unifasciatus_EVE_full_pairwise/protein_contigs.README.md).

## Metaclust source recovery

Three of the six previously unresolved Metaclust proteins now have verified full transcript contigs. The three DeepDOM proteins remain absent from their checked project protein-file releases. Their original Metaclust records were found independently and exactly match the supplied DeepClust sequences.

The route is project portal → annotated-protein SHA-256 index → matching IMG gene → official scaffold link → verified original scaffold ID → direct full-scaffold export. No full nucleotide assembly was downloaded. Protein FASTA membership and sequences are unchanged; the updated nucleotide FASTAs and descending-length mapping tables contain the new records.

## Direct SMAGs records

Four direct SMAGs proteins were matched to their exact publisher GFF mRNA IDs.
Their complete original scaffolds were streamed from the four SMAGs genome
FASTA files and added to the nucleotide FASTA and the shared sequence cache.
The recovered lengths are 3,833, 2,938, 3,423 and 18,016 bases. The saved
manifest records the GFF relationship, source URLs, coordinates and SHA-256.
No protein translation or sequence-similarity mapping was performed.

## TOPAZ records

Five TOPAZ proteins were mapped by their exact published GFF annotations and
their full original scaffolds extracted from checksum-verified OSF genome FASTA
archives. The reusable compressed archives are retained in the shared TOPAZ
cache; mappings and full sequences are also stored in the shared nucleotide
cache. The original protein IDs are preserved.
