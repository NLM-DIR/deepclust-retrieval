# MGnify local database structure

The normalized index supports batched protein-to-scaffold mapping and provides
the information needed to locate full scaffold sequences. It contains two
protein/scaffold lookup tables. It does not contain nucleotide sequences.

## The two tables

### `links.parquet`: protein-to-scaffold links

| Field | Meaning |
|---|---|
| `protein_id` | Numeric portion of the MGYP protein accession |
| `contig_id` | MGnify's numeric scaffold identifier, copied from source metadata |

The unique key is `(protein_id, contig_id)`. Rows are sorted by that pair.
Repeated occurrences of the same protein on the same scaffold produce one link.
A protein occurring on several scaffolds retains every distinct link.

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

## Scaffold-first construction and attribute checks

Build the unique scaffold table first, checking all descriptions associated with
each `contig_id`. Publish its completion receipt before starting the protein-link
table. This exposes scaffold attribute problems independently of protein lookup
and allows a restart to reuse a completed scaffold table.

Check selected descriptions for missing or blank scaffold names and assembly
accessions, missing or nonpositive lengths, and missing or nonfinite pipeline
versions. Preserve these records and report the problems; do not invent fields.
The attribute log contains `invalid_attributes` entries with explicit reasons.
A preliminary footer audit can count null occurrence rows and check length
bounds, but cannot establish that repeated scaffold IDs have consistent attributes.
The full sorted scaffold stage checks those relationships.

## Conflicting scaffold descriptions

The build continues when one `contig_id` has several descriptions. Count complete
`(contig_name, contig_length, assembly_accession, pipeline_version)` combinations
across all source occurrences and select the most frequent combination. For equal
counts, choose the first combination in a fixed ascending field order, with nulls
last. This is an explicit selection rule, not evidence that the alternatives are
biologically interchangeable.

`scaffold_attribute_problems.jsonl` contains a `conflicting_descriptions` entry per affected ID with all alternative
combinations, their counts, the selected description, and the policy. Counts are
combined across streaming batch boundaries. No file is created per conflict.
Incomplete selected routes remain visible as unresolved retrieval tasks.

## Storage, integrity and restart

```text
${MGNIFY_SCAFFOLD_INDEX}/
    links.parquet
    scaffolds.parquet
    scaffold_attribute_problems.jsonl
    complete.json
    links.complete.json
    scaffolds.complete.json
    request.json
    status.json
    build.lock
```

Build scratch is an explicitly configured separate directory. Each table is
externally sorted and reduced as a stream; the build does not create a temporary
file per protein or scaffold. Retained bytes, temporary bytes, file counts and
free space are monitored against configured bounds.

The original release Parquet remains the authoritative source and is retained.
Its path, size, modification time and Parquet-footer checksum are recorded; the
footer checksum is not a full-file checksum. Completion receipts identify both
output files, source scope, row counts, conflict policy and software fingerprint.
A pilot receipt cannot be used as a full-release index. A partial build is not
published as ready. A compatible restart reuses a validated completed table and
rebuilds only the unfinished stage.

Index sizes and performance measurements belong in
[`data/project-evidence.json`](../data/project-evidence.json), with pilot and
full-release results distinguished. Tests and their limits are described in the
[validation document](img-retrieval-validation.md) and
[validation PDF](../reports/img-retrieval-validation.pdf).

Implementation: [`mgnify_scaffold_index.py`](../scripts/deepclust/providers/mgnify/mgnify_scaffold_index.py).
Configuration: [`mgnify-scaffold-index.example.json`](../config/mgnify-scaffold-index.example.json).
