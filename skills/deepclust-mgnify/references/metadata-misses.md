# Investigate an accession missing from pinned MGnify occurrence metadata

Read the source memo and keep each release separate. Do not reset production
retrieval state to probe a different release. An API 404 only establishes the
absence of that API record, whose detail endpoint covers representatives.

1. Export the exact missing IDs from the task database and include known-present
   controls. Use a TSV with numeric `protein_id` and an optional `role` column.
2. Copy `config/mgnify-id-membership.example.json` and explicitly select release,
   source URL, ID column, retries, timeouts, checkpoints and worker count.
3. Run the column-only membership check:

```bash
python scripts/deepclust/indexing/probe_parquet_ids.py \
  --config /config/sequence-membership.json \
  --input /run/missing-and-controls.tsv --output /cache/membership-check
```

It examines complete row-group statistics, fetches every candidate ID-column
chunk, validates exact range/source identity, journals chunk hashes, and publishes
negative membership only after all candidates complete. Sparse reads forbid
accidentally reading sequence columns. The output directory is pinned to this
input and source identity; reuse it for the identical request when resuming.
`membership.tsv` contains all requested results, while `complete.json` records
completion and `scan.sqlite` preserves the per-group receipts.

4. Inspect official historical release READMEs and file inventories. Save the
   publication/manifest checksums and distinguish complete scans from prefixes.
   A prefix match can establish presence, but a prefix miss cannot establish
   whole-file absence. A missing FL field may identify the documented historical
   metadata gap; it is not a universal suppression/deletion classification.
5. For an original MGYP-to-assembly inventory, compile the exact-ID scanner and
   explicitly configure the selected legacy files and their publisher checksums:

```bash
g++ -O3 -std=c++17 src/deepclust/scan_gzip_mgyp_ids.cpp \
  -o /tools/scan_gzip_mgyp_ids -lz
python scripts/deepclust/providers/mgnify/probe_mgnify_legacy.py \
  --config /config/legacy-metadata.json --cache /cache/historical-release \
  --ids /run/numeric-ids.txt --output /run/legacy-investigation \
  --scanner /tools/scan_gzip_mgyp_ids
```

`config/mgnify-legacy-metadata.example.json` illustrates range transfer settings.
A provisional contiguous download prefix can be supplied as a file item's
`seed_prefix` in an external job config after its former writer is stopped and
verified. Range downloads retain out-of-order completion and check the publisher's
full MD5 before publishing. The scanner checks gzip integrity, scans every row,
and retains duplicates and every matching original TSV field. Configure each file's `assembly_separator` explicitly: the verified 2019 assembly table uses commas, whereas the 2022 description uses semicolons. Normalized exports retain every parent link and the complete original row; a wrong delimiter fails validation. Its completion
receipt gives exact scanned-row and matched-ID counts. Add a known source row as
an independent positive control.

6. A recovered assembly relationship is not a recovered full contig. Locate the
   same release's exact protein-header/contig map before nucleotide export. Do
   not infer an original parent from a similar protein or a cluster representative.
   If only another accession with the same AA sequence is found, label that as a
   separate relationship; do not silently replace the original source record.
7. Consolidate verified counts, fingerprints, controls and validation limitations
   into `data/project-evidence.json` and the canonical PDF. Keep per-accession
   lists and large source caches outside Git. State unknown source-removal reasons
   explicitly; current-release absence is not proof that original DNA is gone.


## Current header acquisition state (2026-11-09)

All four 2019_05 header archives have completed checksum verification and whole-file
exact-ID scans. Together they cover 1,106,951,200 rows and match 2,176 requested
missing proteins plus one separate positive control. The remaining 5,706 targets
have no match in those header files. Source receipts are fingerprinted under
`documentation_refresh_20261109.mgnify_historical_headers` in the consolidated
evidence. This establishes metadata recovery, not a production contig export.
Historical statements about pending header downloads are superseded. The earlier
five-protein method preview remains outside production counts; routine recovery
now skips translation unless expressly requested.
