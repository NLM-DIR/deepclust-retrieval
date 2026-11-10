# IMG/M: current retrieval procedure

Reviewed 2026-11-09. The selected workload uses complete project downloads cached
for reuse. The earlier scaffold-only acquisition policy is superseded. Do not
delete existing local bundles or indexes during JGI-side troubleshooting.

## Cache and exact retrieval

Cache: `/netmnt/vast01/gp/home/tolstoy/IMG_cache`.
The canonical implementation is `scripts/deepclust/` in the retrieval repository.
`img_cached_contigs.py` accepts explicit `--cache`, an accession list or BLAST
input, and `--output`. For expanded clusters use `--protein-column member_id`;
for headerless outfmt 6 also supply `--headerless`. Bare native gene IDs require
`--project` or `--project-column`. Pin `--nucleotide-version` when multiple
immutable versions exist. `--resume` re-exports the same request after cache growth.

Parse DeepClust prefixes with `jgi_native` and `jgi_project`; do not derive a
contig by trimming a gene suffix. Resolve GOLD, project and taxon aliases, then
join exact gene aliases in GFF to exact scaffold headers in FNA. Export the whole
scaffold and preserve all original rows, sequence columns and one-to-many links.
An indexed relation is eligible for export; it is not evidence of a completed
export or an amino-acid sequence comparison.

`cache.sqlite` records projects, aliases, files, genes, sequences and index
versions. Immutable `objects/<sha256>` back project file links. Catalogue metadata
are under `catalogue/`. Prefer indexed point queries and queue summaries to a full
scan of the large gene table. Cached extraction requires no network authentication.

## Required file-pair checks

Use `img_file_selection.select_project_files` in planners, acquisition drivers and
bundle ingestion. A restored RFAM/rRNA/tmRNA/other feature track cannot substitute
for the full CDS annotation. Pair `<job>.assembled.gff` with the same
`<job>.assembled.fna`; pair `<Ga>_functional_annotation.gff` or the complete
structural annotation with `<Ga>_contigs.fna`. A raw `final.contigs.fasta` is not
an interchangeable fallback: its scaffold identifiers can differ. An official
name crosswalk is required before accepting an alternate identifier namespace.
Readiness and transfer size rank only semantically compatible choices.

Index construction rejects zero CDS identifiers and missing GFF scaffold IDs in
the paired FASTA, rolling back failed construction. `has_compatible_index` also
checks historical complete receipts so an old false completion cannot skip repair.
Retain source objects and failed-pair provenance; correct only the derived receipt.
No translation is required for these identifier and file-compatibility checks.

`repair_img_project_indexes.py --config /path/job.json` consumes an explicit
project/file plan, reuses checksum-verified cached versions, acquires ready sources,
constructs compatible indexes and re-exports supplied BLAST rows with sequences.
Archived files remain `restoration_required`; check existing requests and provider
capacity before submitting. Job inputs, selected file IDs, paths, transfer workers
and download URL remain in external configuration, not embedded experiment defaults.

## Acquire missing projects

Use `download_img_catalogue.py` / `jgi_download_metadata.py` to resolve exact
project identifiers and file inventory. Inventory size and checksum before
acquisition. `manage_img_restoration.py` registers and polls restoration;
`img_project_cache.py` verifies downloads and constructs exact GFF/FNA indexes.
Use the explicit whole-project acquisition option when required by the driver.
Never count all current hit needs as covered by an older restoration queue.

Poll `restoration_queue.sqlite`, restoration/download status files and actual
worker processes. A stale JSON timestamp alone does not establish failure.
Workers reload the mode-600 token file after credential replacement; this does
not create or refresh a token. Preserve pending state on authentication errors.
Transient connection failures and HTTP 408/429/5xx retry within configured limits;
integrity failures must be investigated. Reconcile uncertain submissions with
request history before another restoration POST.

## Alternatives and diagnosed limitations

Authenticated selected-scaffold export remains optional for small requests:
[guide](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/img-scaffold-retrieval.md).
It is not the primary bulk workflow: the tested immediate endpoint limits export
to ten scaffolds, and the tested large Workspace background export failed with
missing `Bio/Perl.pm`. Bearer authentication to the Data Portal is distinct from
IMG browser authentication.

JGI restoration and Globus staging returned HTTP 500 in the tested parent-project
batch. A forwarded JGI reply acknowledged maintenance; no confirmed completion
date or backend cause was established. Ordinary downloads of ready files and
Globus tutorial transfers are separate capabilities. Do not diagnose local disk,
large file size or an incorrect user identity from a staging 500 alone.
Use **tolstoy@nih.gov** for this user's JGI/Globus identity.

Detailed API payloads: [JGI reference](../../deepclust-retrieval/references/jgi-img.md).
Restoration failure analysis: [diagnostics](restoration-diagnostics.md).
Globus consent, destination collection and JGI staging:
https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/globus-jgi.md
Official API: https://files.jgi.doe.gov/apidoc/

## Evidence and maintenance

Current counts, dated provider failures and result fingerprints belong in the
single `data/project-evidence.json` and `docs/project-report.md`, rather than in
appended progress logs here. Preserve historical receipts; replace obsolete
operational instructions when policy or implementation changes.
Use explicit input, cache, output and executable paths. Runtime and source-release
settings live in external configuration. Never store tokens in documentation.
Canonical workflow: https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/docs/workflow.md
