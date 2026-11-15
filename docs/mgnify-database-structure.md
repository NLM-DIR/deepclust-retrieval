# MGnify local database structure

## Original occurrence Parquet columns

Release: `2026_07`. The original local Parquet was removed at the user’s request.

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

[Download the same release again](https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2026_07/mgy_proteins_metadata.parquet).

## Two-table SQLite index

`mgnify.sqlite` holds metadata for batch protein-to-scaffold lookup. It contains
exactly two persistent tables; nucleotide sequences remain in the existing
assembly/retrieval cache.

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
source numeric join key. The exact `contig_name`, full nucleotide length,
assembly accession and pipeline version supply the sequence retrieval route.
Each scaffold description occurs once. Identical protein–contig pairs collapse;
a protein linked to different contigs retains every distinct link. The composite
primary key is the link table's storage index, avoiding a separate duplicate
heap and secondary index. The scaffold integer key uses SQLite's rowid index.

The first source description and assembly per scaffold are retained, as requested.
Alternative descriptions/assemblies are not audited or merged. Missing fields
remain unchanged; the request planner reports incomplete routes.

## Construction and storage

The original release was read once using a presence bitvector to select the
first scaffold row, while extracting numeric protein–contig pairs. Arrow
prebuffering is disabled. These compressed intermediate tables were sorted by
contig ID and protein/contig IDs, respectively. The SQLite conversion streams
those existing sorted tables; it does not rescan the original occurrence data
or create another external sort. Adjacent identical pairs are removed across
batch boundaries before insertion.

Build in an explicitly configured VAST directory with bounded SQLite cache
memory and transactional batches. Each link target is checked against the
scaffold presence bitvector. Validate source identity, row conservation, unique
pair counts and SQLite `quick_check`. Copy the closed database to the persistent
cache, verify its SHA-256, compare sampled mappings against the input tables,
and benchmark batches. Only then publish `complete.json`. With the explicitly
authorized retirement option, delete the two derived Parquet tables and the
build copy of SQLite. The original release metadata has a separate, user-authorized
retirement policy documented above. A failed validation
leaves the source tables available and does not publish a completion receipt.
An interrupted partial load is retained for diagnosis; this importer does not
resume inside a partially loaded SQLite database.

The final SQLite can be larger than compressed Parquet because its B-tree pages
are not compressed. Estimate storage from a representative pilot and monitor
actual growth. Use a single build file and small shared receipts, not files per
protein. During publication both the VAST build and published copy can coexist;
there is no occurrence-wide sort scratch.

## Batch lookup

A batch of numeric protein IDs is inserted into a temporary in-memory table.
Indexed joins find matching `links` and then `scaffolds`; source metadata blocks
are not decoded. Open the validated immutable database read-only. Do not modify
or replace that file while readers use it. WAL is not used on the shared cache.

```mermaid
flowchart LR
    P[Batch of MGYP IDs] --> L[SQLite links: protein key]
    L --> S[SQLite scaffolds: contig key]
    S --> M[Name, length, assembly, pipeline]
    M --> G[Group scaffold requests by assembly and pipeline]
    G --> C[Shared sequence or assembly cache]
    C -->|Cache miss| A[Official full-contig retrieval route]
```

`SQLiteIndex.lookup` returns all distinct linked scaffolds, while
`scaffold_plan` groups routes and preserves associated protein IDs. The main
metadata entry point accepts `providers.mgnify.sqlite_index` and explicit
`sqlite_cache_kib`. A completed full-release receipt is required; pilot indexes
are rejected unless explicitly enabled for testing. Lookup timings must identify
batch size, returned-link count and cache conditions. Pilot speed is not a
full-release benchmark.

## Where nucleotide sequences are stored

### Separate assembly-to-SRA correspondence

The shared cache also holds an `erz_to_sra.tsv.gz` correspondence table. Its
scope is the ERZ accessions actually observed in the pinned occurrence metadata,
not all ENA assemblies, the entire live MGnify catalogue, or only a search's hits.
Establish that scope with a complete projection of `assembly_accession`; record
the source identity, rows checked and fingerprint of the distinct accession list.

The export has `assembly_accession`, `run_accession`, `sample_accessions`,
`pipeline_versions`, `mapping_status` and `source_url`. Preserve every explicit
ERZ-to-run relationship, including multiple runs for a coassembly. Keep ERZs
without a supported relationship as rows with blank runs and a reason. Sample
and pipeline lists are assembly-level annotations, not additional inferred
run relationships. This table contains no sequences.

MGnify's assembly records provide explicit run relationships. Its older API can
be collected in pages and reused, but its catalogue is not proof of coverage of
the pinned release; compare the accession sets and check missing release members.
ENA's analysis search can provide additional explicit `run_accession` links.
If this field is blank, an exact `Genome assembly: RUN` title agreeing with a
`webin-genome-RUN` alias can support a separately labelled mapping only after
the named public run's sample matches the assembly's sample. Do not link every
run from the same sample or treat a larger ERZ number as a replacement assembly.
Retain source responses and export checksums in the shared cache.

### Scaffold sequence access

The original metadata Parquet and these two tables contain identifiers and
annotations, not nucleotide sequences. The existing acquisition layer finds the
MGnify analysis through `assembly_accession` and selects its `pipeline_version`.
For supported pipeline 5.0 analyses it requests the full contig by `contig_name`.
For processed-assembly routes, including 4.1, it obtains the analysis's published
processed-contig FASTA and reuses the persistent assembly cache and sequence index.
An explicit, versioned ENA accession can support the documented ENA fallback.

Downloaded sequence data remain in the existing MGnify retrieval/assembly cache,
separate from this mapping index. Do not treat a cached mapping as a downloaded
sequence, infer an assembly from a name, trim a scaffold to CDS coordinates, or
translate it without an explicit request.

The normalized index and grouped request planner are implemented. The existing
sequence acquisition routes remain separate; the planner's existence does not
establish integrated batch-download performance. Report mapping benchmarks and
sequence-retrieval benchmarks separately.

## First-row selection and missing attributes

Select the first source row for each scaffold ID, even when a later row has a
different assembly or other attributes. Missing non-key fields remain unchanged.
This explicitly requested first test does not count alternatives, choose the
most frequent description, merge assemblies or establish attribute agreement.
Null, negative or out-of-range numeric IDs fail the extraction rather than
being silently omitted. The retrieval planner reports incomplete selected routes.

## Files and reproducibility

```text
${MGNIFY_SQLITE_INDEX}/
    mgnify.sqlite
    complete.json
    request.json
    status.json
    load.status.json
    parquet_retirement.json
```

Receipts retain source path/size/mtime/footer fingerprint, configuration, binary
and code fingerprints, counts, validation and timings. A footer fingerprint is
not a full-source checksum. The final database has a full SHA-256 checksum.
Current build state and measured statistics remain in
[`data/project-evidence.json`](../data/project-evidence.json).

Builder/reader: [`mgnify_sqlite_index.py`](../scripts/deepclust/providers/mgnify/mgnify_sqlite_index.py).
Native importer: [`mgnify_sqlite.cpp`](../src/deepclust/mgnify_sqlite.cpp).
Configuration: [`mgnify-sqlite-index.example.json`](../config/mgnify-sqlite-index.example.json).
Tests: [validation document](img-retrieval-validation.md) and
[validation PDF](../reports/img-retrieval-validation.pdf).

SQLite documents [WITHOUT ROWID tables](https://www.sqlite.org/withoutrowid.html),
[network filesystem considerations](https://www.sqlite.org/useovernet.html) and
[WAL restrictions](https://www.sqlite.org/wal.html).
