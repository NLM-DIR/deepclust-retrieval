# MGnify local database structure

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
published processed-contig FASTA, cached and byte-indexed once per assembly.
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
