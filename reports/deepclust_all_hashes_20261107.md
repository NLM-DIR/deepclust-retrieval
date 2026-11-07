# Full DeepClust A20/A10 hashing

The November 7 run uses all **19,388,011,922 physical protein rows** in
`joined_with_index_RowGroupFinal.parquet`, including duplicates and every source.
It does not use the 1.697-billion centroid FASTA. The main sequence Parquet and
both companion Parquet files were inspected: none contains a hash column.

Both whole-sequence SHA-256 digests are calculated during one sequence read.
Normalization matches the saved reference workflow: uppercase and remove one
terminal `*`. A20 hashes these bytes unchanged, including ambiguous residues.
A10 translates using the BLAST groups `IJLMV AST BDENZ KQR G FY P H C W`,
labels each group by its first character, and maps other symbols to `X`.
Internal stops remain in A20 and become `X` in A10. Empty normalized sequences,
null values, whitespace and non-ASCII sequences fail explicitly.

The job uses 16 workers and 1,816 restartable chunks of at most 64 row groups.
Each chunk retains two raw 32-byte-per-row hash files, a count, the physical
source-row start, row-group bounds and content checksums. This preserves links
back to the original accessions without copying all accession strings again.
The binary pair occupies **1,240,832,763,008 bytes** before final sorting.

After all chunks complete, sequential external sorts create:

- `deepclust.all.A20.sha256.sorted.gz`
- `deepclust.all.A10.sha256.sorted.gz`

These are sorted **unique** hex hash sets. Final receipts report both input
protein rows and unique hashes, plus the SHA-256 of the uncompressed sorted
text. GNU sort uses 48 GiB, 16 threads and zstd-compressed temporary files on
local scratch; final outputs and raw chunks remain on VAST.

The user approved **IPG20** as the A20 comparison reference. A10 is compared to
the existing **NR10** index from the pinned October 22 NR release. No NR/IPG
protein hashes are recalculated. Reference membership counts are distinct
hashes, not accession rows; A10 equality does not establish native amino-acid
sequence identity. Neither output is a homology or containment search.

Validation before launch:

- Fixture tests cover normalization, ambiguous residues, internal stops, sliced
  Arrow arrays with both offset widths, malformed inputs, duplicates, sorting,
  resumption, truncated chunks and known IPG20/NR10 overlaps.
- A real-data benchmark hashed **2,517,268 protein rows in 5.4 seconds** with
  eight workers; 160 independently calculated Python digests matched.
- The benchmark external sorts used 8 MiB to force compressed spill. Fully
  reading the gzip outputs verified strict ordering, uniqueness and text
  checksums: **2,422,638 A20** and **2,341,856 A10** unique hashes.
- The short benchmark is not a reliable completion estimate for the full
  heterogeneous database and its external sorts.

Production was launched under nohup as PID **2506725** on `cbbdev12`.
Live job root:
`/netmnt/vast01/cbb01/tolstoy/deepclust_all_hashes_20261107/`.
The explicit job configuration is `job.json`; `launch.json` pins the launch
command and script checksum. The output directory is `results/`.
Monitor `results/status.json`, `results/sort_status.json`, comparison progress
files and `launcher.log`. This report records a launched job, not final results.

Implementation: [driver](../scripts/deepclust/hash_all_deepclust.py),
[native hashing helper](../src/deepclust/parquet_sha256.cpp),
[sorted-set comparison](../src/deepclust/hash_set_overlap.cpp),
[configuration example](../config/all-protein-hashes.example.json),
[tests](../tests/test_all_protein_hashes.py).
