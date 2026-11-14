# IMG/VR cached nucleotide retrieval

The resolver joins the original IMG gene in the corrected IMG/VR protein header
to its UViG, then extracts that exact UViG record from a release-pinned BGZF
nucleotide cache. It makes no sequence-similarity inference and performs no
network requests. DeepClust IMG IDs are normalized by removing their `_JGI_`
provenance prefix and optional `Aquatic_`/`NON_Aquatic_` prefix. A separate
`--id-format native` mode accepts original IMG gene IDs directly.

The complete protein-header Parquet index is produced by
`count_imgvr_membership.py`. Supply its completed output directory as
`--protein-index`; the resolver checks `protein_index_ready.json`, so an
incomplete or mismatched-release index cannot be used accidentally.

## Build the reusable nucleotide index once

Compile the streaming FAI helper with a C++17 compiler:

```bash
g++ -O3 -std=c++17 src/deepclust/fasta_fai_tee.cpp -o /path/to/bin/fasta_fai_tee
```

```bash
python scripts/deepclust/providers/imgvr/imgvr_nucleotide_index.py \
  --manifest /cache/IMG_VR_cache/full_cache_ready.json \
  --release IMG_VR_2022-12-19_7 \
  --output /cache/IMG_VR_cache/indexes/IMG_VR_2022-12-19_7 \
  --pigz /path/to/pigz --bgzip /path/to/bgzip \
  --fai-tee /path/to/bin/fasta_fai_tee --threads 16 --memory-limit 32GB
```

The pipeline streams the already verified nucleotide gzip through `pigz`, the
FAI helper, and multithreaded `bgzip`. The helper checks sequence wrapping and
builds 64-bit uncompressed offsets while passing FASTA bytes unchanged. BGZF,
FAI and GZI support sparse random extraction. A DuckDB catalogue connects the
UViG to its exact FASTA record names, lengths, taxon and source annotations.
Only compressed source and derived sequence files are retained; no decompressed
whole-database FASTA is written.

An exclusive lock protects construction. `compression_ready.json` allows a
completed compression stage to be reused if catalogue construction must restart.
`ready.json` is published only after the whole pipeline succeeds, duplicate
record/metadata IDs are checked, and the catalogue is closed. Unfinished partial
compression is rebuilt. Published index files are checked by size when reused;
source release/file IDs, MD5 and content-addressed objects remain in the receipt.
`stream.log` reports record counts and uncompressed bytes; `status.json` reports
the current stage. Keep the original downloaded release assets.

## Retrieve a future BLAST batch

```bash
python scripts/deepclust/providers/imgvr/imgvr_cached_contigs.py \
  --blast /data/new_blast.full_clusters.tsv --protein-column member_id \
  --id-format deepclust --release IMG_VR_2022-12-19_7 \
  --protein-index /cache/IMG_VR_cache/catalogue/deepclust_membership \
  --nucleotide-index /cache/IMG_VR_cache/indexes/IMG_VR_2022-12-19_7 \
  --samtools /path/to/samtools --threads 8 --memory-limit 16GB \
  --output /data/new_blast.imgvr
```

For a raw headerless BLAST outfmt 6, use `--protein-column sseqid` and
`--fields qseqid,sseqid,pident,length,mismatch,gapopen,qstart,qend,sstart,send,evalue,bitscore`.
For an accession list, replace `--blast` with `--accessions`, set a name such as
`--protein-column protein_id`, and choose the explicit ID format. Runtime timing,
line width and compression defaults live in `runtime_defaults.json`; all job,
resource, executable and source-release paths/settings are explicit arguments.

`--wait-for-index` queues extraction until the ready receipt appears. A failed
index worker is reported, rather than treated as protein absence. `--resume`
permits re-export only for the identical input SHA256, release, completed-index
receipts and lookup options. Separate jobs use separate output directories.

Outputs:

- `protein_to_nucleotide.tsv`: every original input row/column, duplicate and
  protein sequence is preserved. One-to-many UViG links produce additional rows.
  Native gene, UViG, source scaffold/coordinates, topology, mapping status,
  sequence length/canonical-uppercase SHA256, export flag and pinned source-file ID are appended.
- `viral_records.fna`: deduplicated complete catalogue nucleotide records,
  extracted once in a single `samtools faidx` call and checked against indexed
  lengths. The record IDs connect directly to the mapping TSV.
- `summary.json`: distinct requested/matched/exported protein counts, candidate
  and taxon-ambiguity counts, nucleotide totals and the input/index provenance.
  The final protein totals are also printed to the terminal/log.
- `request.json`, `status.json`, `requested_records.txt`, `faidx.log`: replay
  identity, progress, selected record IDs and extraction diagnostics.

## Interpretation and limits

Ga and numeric IMG identifiers establish exact identifier membership. A native
gene associated with multiple taxa still establishes membership, but its source
scaffold assignment is ambiguous. Legacy-name matches are candidates. By default
candidate nucleotide sequences are not exported; `--include-candidates` retains
them with explicit candidate status. No single parent is guessed. Different
protein and nucleotide header taxa, missing nucleotide records and release
mismatches are reported explicitly.

IMG/VR's **provirus** nucleotide is a viral region excised from a host scaffold.
It is exported as `proviral_region_original_scaffold_required`, with its original
scaffold and coordinates, and is never labeled a full original contig. A matching whole-scaffold IMG/VR record can already supply the full original
scaffold; the resolver requires the same gene, taxon and source scaffold before
counting that coverage. Remaining full host scaffolds require IMG/M. GVMAG records and other catalogue records
are similarly labeled by sequence kind. The filename `viral_records.fna` includes
those distinctions; consult the TSV before selecting complete original scaffolds.

Fixtures cover CRLF and final lines without newlines, malformed wrapping,
cross-BGZF-block random retrieval, source-index reuse, release mismatches,
duplicate BLAST rows, all input columns, one-to-many links, legacy candidates,
multiple taxa, absent genes/nucleotides and mismatched header taxa.


An optional `--img-cache /path/to/IMG_cache` checks the existing IMG/M cache for
full host scaffolds of exported proviruses. It uses the **explicit taxon from the
IMG/VR protein header**, then the cached original GFF gene-to-scaffold relation.
It performs no downloads or sequence-based remapping. Results appear under
`host_scaffolds/` as `full_contigs.fna` and `protein_to_contig.tsv`; the parent
summary reports recovered hosts and `original_host_scaffold_pending`. The
original viral-region records remain separately labeled in the main outputs.

A GVMAG/UViG can contain multiple physical FASTA records. UViG/bin membership
alone does not identify the protein's individual contig. Such links are flagged
`multiple_contig_candidates`/`imgvr_contig_ambiguous` and are exported only with
`--include-candidates`; they never inflate the unambiguous resolved count. Their
individual source contig requires an additional official gene-to-contig relation.


`original_host_scaffold_pending` counts only proviral source-scaffold bindings
not already covered by a returned whole IMG/VR scaffold or by the IMG cache.
It avoids double-counting genes listed in both whole-contig and provirus UViGs.
`unresolved_original_scaffolds.tsv` lists the remaining original BLAST rows.
The mapping-evidence and candidate flags continue to apply to every returned
record; obtaining nucleotide data does not turn a legacy-name candidate into
confirmed identifier membership.


## Targeted host-scaffold refresh (2026-11-09)

The complete selected IMG/VR viral release remains cached. Cache-only refresh of
the existing expanded-hit mapping recovered additional full original scaffolds
from newly indexed IMG/M projects. Aggregate totals and artifact fingerprints are
in records.imgvr_host_refresh_20261109 in the one data/project-evidence.json file.
Keep each refreshed export beside its immutable baseline result, using
explicit output directories from the evidence record. protein_to_nucleotide.tsv and viral_records.fna reuse the frozen originals;
new full original scaffolds and every input alignment/protein field are in
host_scaffolds/full_contigs.fna and host_scaffolds/protein_to_contig.tsv. The
unresolved_original_scaffolds.tsv and summary.json reflect refreshed coverage.

Validation checked each found IMG contig ID against the IMG/VR original scaffold
and its explicit taxon/project, then checked exported FASTA lengths and uppercase
SHA-256 against mapping receipts. No found row failed these checks. Existing
recoveries were retained. This remains identifier/sequence-integrity validation,
not supplied-AA equality or translated-CDS validation. The selected acquisition
is limited to the original parent-project batch; it does not acquire all source
projects in the complete viral catalogue.
