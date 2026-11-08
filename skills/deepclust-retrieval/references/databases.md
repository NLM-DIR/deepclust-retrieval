# Source database skill and memo index

Each source has its own discoverable skill and procedure memo. Read the [shared batch contract](batch-protocol.md) and the applicable source memo. Current jobs use their own status files; capability descriptions below describe implementation, not live progress.

| Database | Separate skill | Procedure and memo | Implementation boundary |
| --- | --- | --- | --- |
| JGI IMG | [deepclust-img](../../deepclust-img/SKILL.md) | [memo](../../deepclust-img/references/memo.md) | Project cache plus selected-scaffold batch/export importer; live HTML retrieval requires an IMG browser session and provider-layout validation. |
| IMG/VR | [deepclust-img-vr](../../deepclust-img-vr/SKILL.md) | [memo](../../deepclust-img-vr/references/memo.md) | Metadata downloader implemented; protein membership and nucleotide retrieval are not yet a complete resolver. |
| MGnify | [deepclust-mgnify](../../deepclust-mgnify/SKILL.md) | [memo](../../deepclust-mgnify/references/memo.md) | API retrieval implemented; broad nonrepresentative coverage requires complete release metadata, still downloading at the dated checkpoint. |
| AGNOSTOS | [deepclust-agnostos](../../deepclust-agnostos/SKILL.md) | [memo](../../deepclust-agnostos/references/memo.md) | Published gene/contig mapping implemented; source nucleotide recovery remains conditional for HMP, OSD and Malaspina. |
| MGV | [deepclust-mgv](../../deepclust-mgv/SKILL.md) | [memo](../../deepclust-mgv/references/memo.md) | Shared release cache and exact protein-membership lookup ready; full viral record is not necessarily the original host scaffold. |
| GPD | [deepclust-gpd](../../deepclust-gpd/SKILL.md) | [memo](../../deepclust-gpd/references/memo.md) | Implemented catalogue retrieval; original host scaffold is not guaranteed for prophage entries. |
| NCBI NR | [deepclust-nr](../../deepclust-nr/SKILL.md) | [memo](../../deepclust-nr/references/memo.md) | Prefer internal ID + ID2 for WP; all 30 suppressed public-only failures recovered. Public coded_by/IPG/ELink retained as fallback. |
| Metaclust | [deepclust-metaclust](../../deepclust-metaclust/SKILL.md) | [memo](../../deepclust-metaclust/references/memo.md) | INSDC, UniParc/GenBank/IPG/PATRIC, original JGI scaffolds and OM-RGC/Tara implemented; source gaps remain. |
| MetaEuk | [deepclust-metaeuk](../../deepclust-metaeuk/SKILL.md) | [memo](../../deepclust-metaeuk/references/memo.md) | Original2019_11 Tara contig acquisition and exact target extraction implemented; check live transfer status. |
| SRC | [deepclust-src](../../deepclust-src/SKILL.md) | [memo](../../deepclust-src/references/memo.md) | LOGAN run availability checked; specific protein-to-LOGAN-contig mapping remains unresolved. |
| MERC | [deepclust-merc](../../deepclust-merc/SKILL.md) | [memo](../../deepclust-merc/references/memo.md) | All10 MERC source runs present in LOGAN; specific protein-to-record mapping remains unresolved. |
| TOPAZ | [deepclust-topaz](../../deepclust-topaz/SKILL.md) | [memo](../../deepclust-topaz/references/memo.md) | Conditional local-assembly adapter; bulk source discovery and mapping metadata not implemented. |
| NOVH3AHU | [deepclust-novh3ahu](../../deepclust-novh3ahu/SKILL.md) | [memo](../../deepclust-novh3ahu/references/memo.md) | Requires explicit source genome/contig mapping; no automatic all-release resolver. |
| NOV2M07A | [deepclust-nov2m07a](../../deepclust-nov2m07a/SKILL.md) | [memo](../../deepclust-nov2m07a/references/memo.md) | Requires explicit GEM genome/contig mapping; no automatic all-release resolver. |

The detailed IMG/JGI API reference remains [jgi-img.md](jgi-img.md). The separate IMG/VR memo records why grouped POST was required despite single-file GET returning 404.

Tara is represented through contributing databases; see [Tara coverage and limits](tara-coverage.md).


## Complete installed DeepClust source census (2026-11-07)

count_deepclust_sources.py scanned f0 of the full joined_with_index_RowGroupFinal
Parquet:19388011922rows,116210rowgroups. Sixteen threads,16rowgroups/chunk,
30s checkpoints/heartbeats; detached execution completed7264chunks in~20min.
SQLite counts and chunk receipts are atomic; input stat/schema/chunk boundaries
are verified for resume, with an exclusive process lock. Classification groups
_JGI_ IDs asIMG,MGV-GENOME IDs asMGV,NOV-prefixed IDs asNovelFams; other
first-underscore prefixes remain visible. Arrow classification and an end-to-end
fixture run twice verified exact counts and idempotent resume.
Persistent results: IMG_cache/catalogue/deepclust_all_source_counts_20261107/.
Reuse these results for future queries, not another full scan.

Source identifier-row totals: IMG13977237406,SRC2012529592,MGnify1874565078,
NR427340415,Metaclust425852078,AGNOSTOS356373247,MERC291254396,TOPAZ6997938,
MetaEuk6232822,MGV4372943,GPD3937486,NovelFams1318521. Their sum exactly
19388011922;IMG total matches the independently completed full IMG scan.
These are retained identifier rows, not unique AA sequences or original inputs.
No separateSMAGs prefix found; this is not proof its sequences are absent after
deduplication or under other provenance. Published original input counts differ.

The single maintained project report is `reports/project_report.pdf`, with
editable source `docs/project-report.md`. `data/project-evidence.json` combines
the original source-count table, IMG project descriptors, IMG/VR statistics,
MGnify recovery evidence and PDF validation. The source-count table remains
available in its `tables.source_counts` section; the counts above retain their
original scan scope/date. The obsolete report-append helper and versioned report
copies were removed during consolidation. Use `tools/render_project_report.py`
to rebuild the canonical PDF from its edited source; do not append older reports.
