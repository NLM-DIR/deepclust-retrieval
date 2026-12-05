# MGnify local database structure

## MGnify90 representative search database

The MGnify 2026_07 release supplies MGnify90 representatives as
`mgy_clusters.fa.gz`. This is a separate dataset from DeepClust representatives
and from the SQLite occurrence index described below. EBI's release statistics
list 1,661,142,385 MGnify90 representatives. The release listing checked for
this project did not advertise a prebuilt DIAMOND or BLAST database.

`scripts/deepclust/providers/mgnify/build_representative_diamond.py` takes
explicit FASTA, output, DIAMOND executable, source URL, expected file size,
published MD5, representative count, and thread count. It can start or resume
the download with an explicit curl executable, or wait for an existing download
PID. It then verifies the compressed FASTA and builds a DIAMOND
database directly from it. It checks the database sequence count before
publishing the final filename. It does not create a decompressed copy. It keeps
the compressed FASTA unless `--remove-fasta-after-validation` is explicitly
supplied. A partial database or failed validation is reported explicitly and
is not treated as complete.

## MGnify90 search and cluster expansion

The [MGnify 2026_07 peptide release](https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2026_07/) provides three distinct inputs:

| File | Purpose | Published size (bytes) | MD5 |
| --- | --- | ---: | --- |
| `mgy_clusters.fa.gz` | MGnify90 representative protein FASTA | 168,161,316,715 | `cd3ad0a9e9e5218ebbbc8c3a74f975ff` |
| `mgy_cluster_seqs.parquet` | Representative-to-member identifiers | 41,976,271,921 | `48e18e4c23e817ec21dfef7aa07bcfe3` |
| `mgy_protein_sequences.parquet` | Full MGnify protein IDs and amino-acid sequences | 1,113,502,562,012 | `4ecc510f70833257fc534cd1429c5666` |

The membership and sequence Parquet files are different from the occurrence metadata and scaffold SQLite tables below. The sequence Parquet is used to fetch selected members; no full-MGnify DIAMOND database is required for this workflow. Files should be downloaded to explicitly configured storage. EBI's Aspera transfer can be resumed with `ascp -k 2` and the EBI public key; confirm the completed transfer, published byte count, and checksum before using a file. An Aspera partial file should not be resumed as though it were a sequential HTTP download.

1. `build_representative_diamond.py` validates the representative FASTA, builds directly from compressed input into a `.building.dmnd` file on the configured storage, runs `diamond dbinfo`, checks the release representative count, and publishes the `.dmnd` only on success. With `--remove-fasta-after-validation`, it then deletes the compressed input as authorized. When supplied all scheduler and search parameters, it submits `run_representative_search.py` after validation. The builder's status JSON distinguishes verification, building, successful submission and failure; a submitted job is not a completed search.
2. `run_representative_search.py` runs DIAMOND on the supplied multi-query FASTA and representative database. It writes a partial output first and publishes the hit file and a completion receipt only on success. This search uses `--ultra-sensitive`, E-value 10, the full MGnify sequence database size for E-value calculation, and retains all requested hits. The current run explicitly uses `--no-ranking`, `--max-target-seqs 0`, and `--max-hsps 0`; the sensitivity settings match the corresponding DeepClust query search, while the database size is specific to MGnify.
3. Once both Parquet files are complete and validated, `search_selected_clusters.py` reads the finished representative hits and selects representatives with E-value **strictly less than 10** per query. It reads the membership Parquet and then the sequence Parquet in batch, checks that all requested cluster members were recovered, writes their FASTA, builds a DIAMOND database only for those selected members, and re-searches the original query FASTA using the same cutoff, sensitivity and full-MGnify database size. It associates members with the query or queries whose representatives selected their clusters. Outputs and temporary storage are explicit arguments; DuckDB is in-memory and spilling is disabled. An input or search failure is reported in the status JSON rather than published as complete.

A small end-to-end fixture using two real representative sequences and synthetic membership and sequence Parquet tables built a two-sequence DIAMOND database, selected two clusters, recovered two member sequences and produced two matching hit rows. This checks the workflow mechanics; it is not a full-release validation or a measurement of representative recall.

Both search stages retain `qseqid`, `sseqid`, `pident`, alignment length, mismatch count, gap openings, query and subject coordinates, E-value, bit score, query and subject lengths, and query and subject alignment coverage (`qcovhsp`, `scovhsp`). The representative DIAMOND output is headerless; the selected-member output has a header. E-values depend on the specified statistical database size, and a representative search can miss clusters whose members match the query. Use `--help` on each script for its required paths, scheduler settings and search parameters. Do not treat representative expansion alone as a validated query hit.

## Current storage and validation

The `2026_07` protein-to-scaffold mapping is held in `mgnify.sqlite` on VAST.
The copy is complete and its byte count was checked; the former local copy was
removed. A full database checksum was explicitly waived. SQLite integrity
validation remains pending, so no validated `complete.json` has been published.
Direct read-only batch analyses have succeeded; this is distinct from completion
of the publication checks required by `SQLiteIndex`.

The original occurrence Parquet was removed at the user's request. The two
sorted derived Parquet tables are still retained pending validation. Older
protein/block indexes and pilot builds are not the current lookup route.
Exact sizes, timings, paths and validation receipts are recorded in
[`data/project-evidence.json`](../data/project-evidence.json), under
`MGnify_SQLite_two_table_index`.

## Two persistent tables

```sql
CREATE TABLE scaffolds (
    contig_id INTEGER PRIMARY KEY,
    contig_name TEXT,
    contig_length INTEGER,
    assembly_accession TEXT,
    pipeline_version REAL
);
CREATE TABLE links (
    protein_id INTEGER NOT NULL,
    contig_id INTEGER NOT NULL,
    PRIMARY KEY (protein_id, contig_id)
) WITHOUT ROWID;
```

`protein_id` is the numeric portion of an MGYP accession. `contig_id` is the
source numeric join key. The link table's composite primary key and scaffold
integer primary key provide indexed access without a separate duplicate index.
Every distinct protein–contig pair is retained; identical pairs collapse.

One scaffold row retains the **first source description and assembly**, as
requested. Alternative assemblies and conflicting attributes are not merged or
audited by this selection. Missing fields remain missing. The exact contig name,
assembly and pipeline version locate a nucleotide record; these tables contain
no nucleotide sequences, gene coordinates or strand.

## Batch lookup

Load all requested numeric protein IDs into a temporary **in-memory** table,
then execute one indexed join. No result sorting is needed for name/length lookup:

```sql
CREATE TEMP TABLE requested (protein_id INTEGER PRIMARY KEY);
-- Insert the complete requested protein list before this query.
SELECT q.protein_id, s.contig_name, s.contig_length
FROM requested AS q
CROSS JOIN links AS l ON l.protein_id = q.protein_id
JOIN scaffolds AS s ON s.contig_id = l.contig_id;
```

Set `PRAGMA temp_store=MEMORY`; keep the persistent database on VAST and open it
read-only with `mode=ro&immutable=1` only while no writer modifies or replaces it.
Request assembly/pipeline fields when needed for sequence retrieval. A protein
can return multiple rows. Distinguish an absent link from a linked scaffold with
missing attributes; neither proves that original source DNA is unavailable.

Save lookup results for subsequent plotting or exports. Do not repeat queries
merely to obtain warm-cache timings unless the user requests that comparison.
Report input proteins, returned links, query fields and cache conditions alongside
timing. The stopped Parquet comparison is not a completed equivalence test.

The standard `SQLiteIndex.lookup` reader requires a valid full-release completion
receipt; `scaffold_plan` groups routes and retains associated proteins. The main
mapping entry point accepts `providers.mgnify.sqlite_index` and
`sqlite_cache_kib`. Do not bypass its receipt requirement or label the current
manual read-only analyses as completed publication validation.

## Historical protein-to-assembly table

The full import is complete: **1,809,629,539 protein rows**, **45,413,138,432 bytes**
(45.41 GB) on VAST. Complete source/table readback matched; import and readback
took 3,462.54 seconds (57 minutes 43 seconds). The single 1,000-protein validation
query returned all 1,000 in 0.0567 seconds using the integer primary key. This is
an immediate post-build observation, not a cold-cache or random-sample benchmark.
The 7,738,381,187-byte source archive was deleted after validation. All **73,930
`NA` tokens** remain preserved in original assembly lists; they are not ERZ IDs
and are not returned as valid assembly parents.


The complete 2022_05 `mgy_assemblies.tsv.gz` contains two source fields:
exact `MGYP` accession and a semicolon-separated list of `ERZ` assemblies.
It contains no contig ID, name, length, coordinates, strand or sequence.
The input has 1,809,629,539 rows and occupies 7,738,381,187 compressed bytes.
Its MD5 is `819a585afddd13f99d5b01bcd0a5e7de`.

Reacquire the original from the [official 2022 assembly table](https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2022_05/mgy_assemblies.tsv.gz).
The [release README](https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2022_05/README.txt)
and [publisher checksums](https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2022_05/md5sum.txt)
document its format and identity. The assembly list is indexed separately from
the current contig tables, under `historical/2022_05/assembly_index/assemblies.sqlite`
in the configured MGnify cache on VAST:

```sql
CREATE TABLE protein_assemblies (
    protein_id INTEGER PRIMARY KEY,
    assembly_accessions TEXT NOT NULL
);
```

The numeric key is a lossless representation of the original 12-digit MGYP
suffix; lookup results preserve the input accession. There is no old-to-new ID
conversion. Each source assembly list is retained exactly, including repeated
ERZ values and `NA` placeholders. The reader returns distinct valid assemblies
and reports placeholders separately. Integer-primary-key lookup requires no
second copy of the key index; all requested IDs are loaded together into an
in-memory request table. The tiny `progress` table supports durable checkpoints.

Build with `mgnify_assembly_index.py build --config CONFIG`; lookup with
`mgnify_assembly_index.py lookup --index INDEX --ids PROTEIN_IDS --output TSV
--cache-kib CACHE_KIB`. Configuration is external; see
[`mgnify-assembly-index.example.json`](../config/mgnify-assembly-index.example.json).
The C++ importer reads gzip directly, commits bounded batches and verifies
source row order, exact accession syntax and assembly tokens. Before archive
removal, it reconstructs every source row from the indexed table and requires
matching SHA-256 and row count, then verifies a single 1,000-protein batch against
the source sample. Failed validation retains the archive and withholds the
completion receipt. Restart replays the compressed stream through the committed
checkpoint; no decompressed TSV or external sort is created.

`probe_mgnify_legacy.py` uses this completed table instead of redownloading or
scanning the archive. A detected incomplete table stops lookup rather than
redownloading its input. The main metadata mapper accepts
`providers.mgnify.legacy_assembly_index`; for proteins with no current contig
relationship it returns historical assembly parents with status `assembly_only`,
reason `assembly_found_contig_unresolved`, and empty contig ID/length. These
records are not counted as retrieved contigs or scaffold-length observations.
Configure the table only after its completion receipt is published.

## Full-scaffold sequence retrieval

```mermaid
flowchart LR
    P[MGYP protein list] --> L[SQLite links]
    L --> S[SQLite scaffolds]
    S --> R[Assembly, pipeline, exact contig name]
    R --> C[Shared sequence or assembly cache]
    C -->|Cache miss| A[Compatible MGnify analysis]
    A --> F[Full contig FASTA]
```

Resolve the stored assembly to an analysis and select the compatible pipeline:

```text
https://www.ebi.ac.uk/metagenomics/api/v1/assemblies/{ERZ}/analyses?format=json
https://www.ebi.ac.uk/metagenomics/api/v1/analyses/{MGYA}/contigs/{contig_name}
```

URL-encode the exact contig name. Follow pagination on analysis listings.
Pipeline 5.0 supports the single-contig FASTA endpoint. Pipeline 4.1 uses the
published processed-contig FASTA. The shared catalogue reader streams a gzip
assembly into BGZF and retains a SQLite record index; it does not retain an
uncompressed assembly or the cache-owned source gzip after successful conversion.
HTSlib bgzip creates the BGZF file and its GZI block index. Existing uncompressed indexes remain
readable; previously deleted assemblies are downloaded again when needed.
An explicit versioned ENA contig accession supports the documented fallback.
Retrieve the whole record, validate its identifier and known full length, and
preserve every requested protein association. Do not substitute CDS length,
translate without a request, or infer an equivalent newer assembly.

The existing selected-occurrence cache retains coordinates and strand needed
for occurrence-level audits; the global two-table index does not. Mapping
performance does not establish download performance or DNA availability.
See the [MGnify procedure](../skills/deepclust-mgnify/references/memo.md) and
[recovery protocol](../skills/deepclust-mgnify/references/error-recovery.md).

## Separate assembly-to-SRA table

`erz_to_sra.tsv.gz` covers ERZ accessions observed in the pinned occurrence
release. Its columns are `assembly_accession`, `run_accession`,
`sample_accessions`, `pipeline_versions`, `mapping_status` and `source_url`.
It preserves explicit one-to-many run relationships and unresolved rows.
Its scope is neither the entire live catalogue nor only the search-hit subset.

Prefer explicit MGnify/ENA run links. An exact `Genome assembly: RUN` title and
matching `webin-genome-RUN` alias support a separately labelled fallback only
when the public run's sample agrees. Do not infer all runs from sample membership
or treat larger ERZ numbers as newer replacements. See the separate
[SRC–MGnify comparison](src-mgnify-sra-comparison.md) for its pinned set comparison.

## Construction and retention

The original metadata was streamed once: a presence bitvector selected the first
row for each scaffold, while protein–contig pairs were extracted. The resulting
tables were sorted by scaffold ID and protein/contig IDs. SQLite conversion
streams those sorted tables without another occurrence-wide sort. The native
loader checks link targets and removes adjacent duplicate pairs across batches.

All database construction, publication and tests must use explicitly configured
VAST paths, never system temporary directories. Monitor actual space: SQLite's
uncompressed B-tree pages can exceed compressed Parquet size. Use one database
and shared receipts rather than per-protein files. An interrupted partial load
is not resumable by the current importer.

The standard builder includes integrity, source/count and sampled-mapping checks,
a copy checksum and repeated benchmarks. Its unchanged automatic sequence does
not match the user's current checksum waiver and instruction to stop repeated
timings; do not restart it to finish the existing migration. Preserve pending
validation accurately. Retire derived inputs only after the applicable validation
and authorized cleanup; never fabricate a completion receipt.

Implementation: [Python builder/reader](../scripts/deepclust/providers/mgnify/mgnify_sqlite_index.py),
[native importer](../src/deepclust/mgnify_sqlite.cpp),
[configuration](../config/mgnify-sqlite-index.example.json).
Existing fixture coverage is described in the [validation document](img-retrieval-validation.md).

The bulk downloader checks the source identity and chunk size against its SQLite transfer journal before resuming. A mismatch closes the connection and raises an error so the existing transfer can be inspected.

## Original occurrence Parquet columns

The original local file is retired; preserve this schema and pinned reacquisition
URL. Do not redownload it unless the user requests fields unavailable locally.

```text
occurrence_id
study_id
assembly_id
contig_id
protein_id
study_accession
assembly_accession
contig_name
contig_length
kmer_coverage
start_position
end_position
strand
biome
pipeline_version
truncation
gene_caller_id
cluster_rep
is_cluster_rep
```

```text
https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2026_07/mgy_proteins_metadata.parquet
```

Source identity and retirement receipts remain in the shared cache. An old
acquisition receipt is not proof that its data file still exists.
