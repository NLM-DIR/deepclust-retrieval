# MGnify local database structure

## Current first-occurrence scaffold extraction

For the requested first test, `src/deepclust/mgnify_first_scaffolds.cpp` reads the
original Parquet once in source order. A bitvector indexed by
`contig_id - minimum_id` records whether each ID has appeared. On its first
appearance, the five scaffold fields below are written unchanged; all later
rows for that ID are skipped. Only the first assembly is retained. No separate
unique-count pass, tree, occurrence sort or assembly union is performed.

During the same scan, write every original `(protein_id, contig_id)` pair to a
second compressed Parquet, including repeated identical pairs. After extraction,
sort only the already deduplicated scaffold table by `contig_id` and the compact
link table by `protein_id, contig_id`. The sorts run in parallel with explicit
per-table memory settings. Publish the validated sorted tables as `scaffolds.parquet`
and `links.parquet`; remove each owned unsorted intermediate after validation.

Arrow source-wide prebuffering is disabled. Decoded batches and the bitvector remain in RAM; no decompressed source file is
written. Source ID bounds come from Parquet footer statistics. Runtime settings
and paths are explicit. Bitmap popcount, input/output row conservation, source
identity, schemas and ordered key ranges are checked. A completed receipt is
required before the two-table reader can use the result. This first-assembly
selection is shared across proteins linked to that scaffold; it is not an audit
of all assembly occurrences or conflicting descriptions.

## Two-table lookup design

The normalized index supports batched protein-to-scaffold mapping and provides
the information needed to locate full scaffold sequences. It contains two
protein/scaffold lookup tables. It does not contain nucleotide sequences.

## The two tables

### `links.parquet`: protein-to-scaffold links

| Field | Meaning |
|---|---|
| `protein_id` | Numeric portion of the MGYP protein accession |
| `contig_id` | MGnify's numeric scaffold identifier, copied from source metadata |

Rows are sorted by `(protein_id, contig_id)`. All source pairs are retained,
including repeated identical pairs. Batch lookup returns each linked scaffold
once per protein. A protein occurring on several scaffolds retains all those links.

### `scaffolds.parquet`: scaffold descriptions and download routing

| Field | Meaning |
|---|---|
| `contig_id` | Join key; one selected description per numeric scaffold ID |
| `contig_name` | Exact source scaffold name used by the sequence retrieval route |
| `contig_length` | Full scaffold length in nucleotides, not CDS length |
| `assembly_accession` | MGnify/ENA assembly accession used to find the analysis |
| `pipeline_version` | Processing version used to select the appropriate analysis |

Rows are sorted by `contig_id`. The numeric ID is a join key, not a nucleotide
sequence or a substitute for the exact scaffold name. The structure avoids
repeating scaffold descriptions for every associated protein.

## Batch lookup

```mermaid
flowchart LR
    P[Batch of protein accessions] --> L[links.parquet: protein ID lookup]
    L --> I[Unique contig IDs]
    I --> S[scaffolds.parquet: scaffold ID lookup]
    S --> M[Protein, scaffold name, length, assembly, pipeline]
    M --> G[Group by assembly and pipeline; deduplicate scaffolds]
    G --> C[Reuse cached full scaffold sequence]
    C -->|Cache miss| A[MGnify analysis and official sequence route]
```

`ScaffoldIndex.lookup` locates matching Parquet blocks from their key ranges,
reads each required block once per batch, and joins in memory. A batch does not
scan the full original metadata. The index reader is reused between batches.
`ScaffoldIndex.scaffold_plan` emits grouped, deduplicated scaffold requests while
retaining all associated protein IDs and reporting absent IDs or incomplete routes.

The metadata-only entry point accepts `providers.mgnify.scaffold_index`, pointing
to the directory containing both tables and their completion receipt. This is
separate from the older `global_index` option, which stores protein-to-source-block
references and may require substantial original-metadata reads.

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

## Storage, integrity and restart

```text
${MGNIFY_SCAFFOLD_INDEX}/
    links.parquet
    scaffolds.parquet
    extraction.complete.json
    complete.json
    links.complete.json
    scaffolds.complete.json
    request.json
    status.json
    pipeline.lock
```

Each sort has its own scratch directory. There is no artificial disk-size
quota; temporary bytes and file counts are reported. A configured file-count
guard interrupts unexpected proliferation. No file is created per protein or
scaffold. Both compressed unsorted intermediates are deleted only after their
sorted replacements pass validation. Completed extraction and sorting stages
can be reused on a compatible restart.

The original release Parquet remains the authoritative source and is retained.
Its path, size, modification time and Parquet-footer checksum are recorded; the
footer checksum is not a full-file checksum. Completion receipts identify both
output files, source scope, row counts, first-row selection policy and software fingerprint.
A pilot receipt cannot be used as a full-release index. A partial build is not
published as ready. A compatible restart reuses a validated completed table and
rebuilds only the unfinished stage.

Index sizes and performance measurements belong in
[`data/project-evidence.json`](../data/project-evidence.json), with pilot and
full-release results distinguished. Tests and their limits are described in the
[validation document](img-retrieval-validation.md) and
[validation PDF](../reports/img-retrieval-validation.pdf).

Builder: [`mgnify_first_scaffolds.py`](../scripts/deepclust/providers/mgnify/mgnify_first_scaffolds.py).
Reader: [`mgnify_scaffold_index.py`](../scripts/deepclust/providers/mgnify/mgnify_scaffold_index.py).
Configuration: [`mgnify-first-scaffolds.example.json`](../config/mgnify-first-scaffolds.example.json).
