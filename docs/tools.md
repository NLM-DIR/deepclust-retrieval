# Retained tools

Retired probes and one-experiment launchers are listed in `script-review.json`.

The complete maintained list, grouped by directory and responsibility, is in
[the code layout and helper inventory](code-layout.md).



`src/deepclust/fasta_fai_tee.cpp` is the compiled streaming FASTA-offset helper.
Build/extraction commands and sequence-kind boundaries are in [IMG/VR retrieval](imgvr-retrieval.md).

`retry_mgnify_errors.py` captures and retries only MGnify error tasks, safely merging
successes while the main worker runs. See [targeted recovery](../skills/deepclust-mgnify/references/error-recovery.md).

For missing MGnify release IDs, `probe_parquet_ids.py` checks exact accession
membership by fetching only candidate ID-column chunks. Supply an explicit
configuration JSON, an input TSV with numeric `protein_id`, and a persistent
output/cache directory. It validates source identity and byte ranges, hashes
cached chunks, journals completion and resumes without fetching sequence columns.
Include known-present controls; a portal 404 is not a substitute for this check.

`probe_mgnify_legacy.py` caches checksum-pinned official legacy TSVs and invokes
`scan_gzip_mgyp_ids.cpp` to preserve every exact matching original source row.
Compile the scanner with `g++ -O3 -std=c++17 ... -lz`, then pass its executable,
config, cache, numeric-ID input and output explicitly. The optional range-download
configuration enables `cache_http_ranges.py`; it supports a provisional contiguous
prefix seed, per-range checksums, out-of-order resume and mandatory provider MD5
validation before publication. Example settings live under `config/`; job paths
and the selected release are never implicit in these tools.

## Release inspection and authorized assembly searches

- `cache_release_files.py --config FILE --output DIRECTORY` acquires the pinned
  release inventory, validates source checksums and reuses verified files.
- `inspect_release_cache.py` retains explicitly classified metadata/DNA under an
  external policy and inventories discarded protein/profile/code components.
  Unknown files remain available for review.
- `assembly_tblastn.py --config FILE` builds/reuses a validated nucleotide BLAST
  database and extracts full candidate contigs. Source removal is an explicit
  configuration choice after successful validation.
- `assembly_tblastn_batch.py --config FILE` groups independent source samples,
  reuses successful receipts, reports per-sample failures and merges results with
  sample-scoped contig identifiers. It preserves all alignments and query proteins.

Example settings: `config/assembly-tblastn.example.json`,
`config/agnostos-full-release.example.json` and
`config/agnostos-retention.example.json`. Populate actual paths and source
identities outside the scripts; these templates do not choose an experiment.


`retrieve_img_requested_contigs.py --config FILE` matches only supplied protein
IDs against cached annotations, then reads complete parent records from the paired
nucleotide source files. It preserves hit columns, protein sequences, duplicate
rows and exact one-to-many source mappings. The cache is read-only. Configuration
provides `input`, `source_pairs`, `protein_column`, `cache` and `output` explicitly.

## End-to-end workflow and cache diagrams

The canonical report embeds `figures/query_to_contig_pairs.png` and
`figures/provider_cache_scheme.png`. The matching Graphviz `.dot` files are
editable source; SVG copies are retained for zooming. Regenerate explicitly:

```bash
dot -Kneato -n2 -Tpng -Gdpi=160 figures/query_to_contig_pairs.dot -o figures/query_to_contig_pairs.png
dot -Kneato -n2 -Tsvg figures/query_to_contig_pairs.dot -o figures/query_to_contig_pairs.svg
dot -Tpng -Gdpi=160 figures/provider_cache_scheme.dot -o figures/provider_cache_scheme.png
dot -Tsvg figures/provider_cache_scheme.dot -o figures/provider_cache_scheme.svg
```

`tools/render_project_report.py` embeds local Markdown image references while
preserving aspect ratio. Render the canonical Markdown into the same PDF path
with explicit input, output and font directory; inspect the resulting PDF pages.
The front sections distinguish implemented per-provider exports from the final
cross-provider linked-FASTA packaging contract.

The separate data-flow diagram is `figures/data_flow.dot`, with PNG, SVG and
standalone vector PDF outputs. Regenerate with `dot -Tpng -Gdpi=160`,
`dot -Tsvg`, or `dot -Tpdf`, passing the source and output paths explicitly.
It describes files/stores and labeled record flows, whereas
`query_to_contig_pairs.dot` is the numbered workflow overview.
