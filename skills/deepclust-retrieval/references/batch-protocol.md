# Shared batch retrieval contract

These are the user's requirements for the ongoing DeepClust workflow, recorded 2026-11-06. Preserve them for future BLAST runs unless the user changes them.

- Retrieve complete nucleotide contigs/records, not CDS slices or backtranslated DNA. Distinguish complete original genomic scaffold, full viral catalogue record, transcript, and original Sanger read.
- Use original source identifiers and official metadata. The user rejected finding proteins by sequence in newer assemblies. Comparing a supplied AA sequence to the same accession record for validation is distinct from sequence-based remapping.
- Preserve every original BLAST column, protein/cluster ID and supplied amino-acid sequence. Deduplicate FASTA records while retaining all input rows and all supported one-to-many links.
- Query the permanent cache before downloading. Pin source release, accession version, file ID, original URL, size, published checksum and content SHA256. Do not mix metadata and FASTAs from different releases.
- Keep download/index jobs separate from cache-only extraction. Use durable state/locks; register external requests once and reconcile uncertain outcomes. Long jobs run under nohup. On restart preserve verified objects, partial downloads when supported, and index checkpoints.
- Print requested/found protein totals; distinguish absent-in-completed-release, not-yet-indexed, unavailable-source, auth/network wait, and unsupported mapping. A finished process with unresolved records is not complete retrieval.
- Credentials live only in protected token files. Do not embed tokens, refresh tokens, device codes, cookies, or personal session data in skills or memos.
- Inspect live status files/processes for current counts. Memos hold dated observations, not authoritative current job state. Provide progress updates at least each minute while actively working.

Workspace scripts: `/home/tolstoy/LOGAN.dir/scripts/deepclust/`.
The cache-only IMG and MGV CLIs accept accession lists or headered/headerless BLAST files. Most legacy source wrappers require prepared `nucleotide_by_db/<source>/hits.tsv` and `proteins.tsv`; they do not directly accept arbitrary BLAST files. For a future expanded-cluster TSV, explicitly set input and output rather than accepting the historical example defaults:

```bash
python3 /home/tolstoy/LOGAN.dir/scripts/deepclust/prepare_nucleotide_jobs.py --input /path/to/expanded_clusters.tsv --root /path/to/new_run/nucleotide_by_db
python3 /home/tolstoy/LOGAN.dir/scripts/deepclust/retrieve_nr_contigs.py --root /path/to/new_run/nucleotide_by_db
```

The preparation script expects the expanded cluster schema, not arbitrary raw outfmt6. Check its required columns first. Legacy scripts accept `--mapping mapping.tsv` with `protein_id`, `contig_id`, and `nucleotide_url` or `nucleotide_accession`; local mappings can instead pair `--fasta` with exact contig IDs. `--retry-unresolved` resumes after new mapping evidence is supplied.

The example run is `/netmnt/vast01/cbb01/tolstoy/deepclust/searches/XPO98011_shards_20261105_201248`. Do not reuse that output path for a new BLAST. Most per-source workers use `worker.lock` and `state.sqlite`; preserve both process identity and file locks when handing off workers. The isolated environment `/netmnt/vast01/cbb01/tolstoy/software/deepclust_dataretrieval/.venv/bin/python` includes PyArrow and DuckDB1.5.6; do not upgrade it to DuckDB2.

Maintenance: update the source-specific skill memo after discovering a procedure, failed route, new cache/index, transfer behavior or unresolved limitation. Update both installed `~/.codex/skills/` and repository `/home/tolstoy/LOGAN.dir/skills/` copies. Save machine-readable receipts beside the data. Never mark a planned or untested step as validated.


## Explicit parameters and external settings (2026-11-06)

Job inputs, run/protein IDs, cache/output paths, token-file paths and machine-specific
executable paths are now explicit CLI arguments. Earlier bare commands in dated
investigation notes describe the older interface; supply the required arguments
shown by --help. Do not reintroduce a personal run or accession as a script default.

All44 original Python modules/entrypoints in scripts/deepclust were audited.
Generic runtime defaults now live in `runtime_defaults.json`; pinned provider URLs,
release IDs, checksums and expected sizes/counts live in `source_releases.json`.
Both are beside the scripts. CLI options override runtime defaults; --defaults-file
and --sources-file accept external overrides. Job-specific inputs remain required
and are not silently selected from these bundled generic files. Launchers propagate
configuration-file overrides to child workers.

Current explicit job parameters and30 complete example invocations are in
`/netmnt/vast01/cbb01/tolstoy/deepclust/searches/XPO98011_shards_20261105_201248/nucleotide_by_db/execution_parameters.json`.
This is data for review/reuse, not an automatic launcher. Executed launch histories
were preserved rather than rewritten. Code audit record is
`/home/tolstoy/LOGAN.dir/scripts/deepclust/configuration_audit.json`.

Example: `img_cached_contigs.py` needs --cache as well as input/output;
`metaeuk_source_contigs.py` needs --root and --cache; IMG/VR needs --cache,
--inventory,--release,--token-file; LOGAN presence needs --catalogue; JGI workers
need an explicit --token-file for restoration/download. Check --help for each tool.

The user separately authorized one MERC-to-LOGAN TBLASTN trial, with DB-only LOGAN caching. See the MERC memo for the exact scope, candidate match and timings. Earlier rejection of sequence remapping for other databases remains applicable.


IMG/M acquisition policy (2026-11-06): For protein hits, retrieve and cache only the required complete source scaffolds. Do not automatically restore/download whole project bundles or complete assembly files, including through the Metaclust JGI bridge. Authentication/mapping failure is reported instead of triggering a bulk fallback. Reuse existing cached files. A later explicit user request can authorize whole-project work.


IMG full-project cache cleanup completed2026-11-06: full assemblies/bundles and large indexes were deleted, retaining selected full-contig subsets, metadata and provenance. Only selected_nucleotide objects remain active in the compact project cache. Do not resurrect whole-project cache downloads for a hit request.


User policy reversal (2026-11-06, latest): full IMG project bundle/assembly downloads
are explicitly authorized again. Re-download previously available data deleted
earlier, keep complete project data persistently, and build protein-to-contig plus
FASTA byte-offset indexes for repeated BLAST retrieval. This supersedes the earlier
scaffold-only/no-whole-project policy, including the Metaclust JGI bridge.
