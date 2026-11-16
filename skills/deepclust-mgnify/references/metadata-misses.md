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

## Group missing proteins by historical assembly

The official historical `mgy_assemblies.tsv.gz` is an exact MGYP-to-ERZ
crosswalk. It is sufficient for assembly grouping even though it contains no
contig identifiers. Reuse the common historical cache, scan the requested IDs in
one pass, retain all parent assemblies, and keep releases separate. To compare
losses within an assembly, include the selected linked proteins as controls;
label their status as "has a current link somewhere" unless the current
occurrence in that same assembly was checked explicitly. Count unique proteins
separately from protein-assembly links and preserve unknown assignments.

Compare historical ERZs against the complete current occurrence-release assembly
inventory, not only a hit-derived catalogue or the first assembly retained per
scaffold. An ERZ absent from that inventory may still be a public ENA assembly.
Use batched ENA analysis queries for status and source-file metadata.

When an exact assembly is omitted by ENA search, request
`https://www.ebi.ac.uk/ena/browser/api/xml/ERZ_ACCESSION`. Validate the returned
analysis accession and inspect its `ENA-STATUS` attribute: HTTP 200 may contain
a **SUPPRESSED** record. Preserve that explicit status instead of treating a
successful HTTP response as evidence of a public record. Conversely, suppression
does not prove file deletion: source FASTA locations supplied in the XML can
remain accessible. Check the exact listed file URL with a bounded byte-range
request before reporting file availability; record failures separately from
record suppression. Do not infer a suppression reason or date from unrelated
first-public/last-update fields.

Keep one compact raw source-row match export and compact protein-assembly links.
Do not repeat a potentially long multi-assembly source row for every normalized
link. The optional legacy normalizer does that repetition; omit
`assembly_separator` in its transfer/scan configuration when a separate grouped
export already preserves the raw rows and all parent relationships.


## Existing historical assets

The four 2019_05 header archives and the assembly table have completed
whole-file verification and exact-ID scans for the earlier retrieval input.
Reuse those archives and receipts; their selected-ID match files are not global
indexes and do not establish absence for new HMM protein lists. Keep inputs and
releases separate. Current recovery counts and remaining integration work are
maintained in the canonical report's MGnify section and consolidated evidence,
not duplicated as live status in this procedure.

## Indexed 2022 assembly lists

For the entire downloaded 2022_05 assembly table, use
`mgnify_assembly_index.py` and the common VAST cache's
`historical/2022_05/assembly_index/`. It preserves exact MGYP IDs and original
ERZ lists. `probe_mgnify_legacy.py` prefers the completed table, and the main
metadata mapper accepts `legacy_assembly_index` as an assembly-only fallback.
Never interpret these records as mapped contigs or infer a contig length.
Do not redownload an archive retired after full table/source validation; reuse
the table. The download URL, checksum, schema, deletion gate and batch commands
are in [the database structure document](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/mgnify-database-structure.md#historical-protein-to-assembly-table).
