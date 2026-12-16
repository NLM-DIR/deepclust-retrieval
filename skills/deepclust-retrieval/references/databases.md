# Source database skill and memo index

Each source has its own discoverable skill and procedure memo. Read the [shared batch contract](batch-protocol.md) and the applicable source memo. Current jobs use their own status files; capability descriptions below describe implementation, not live progress.

| Database | Separate skill | Procedure and memo | Implementation boundary |
| --- | --- | --- | --- |
| JGI IMG | [deepclust-img](../../deepclust-img/SKILL.md) | [memo](../../deepclust-img/references/memo.md) | The local IMG Parquet export supplies protein-to-scaffold identifiers and available coordinates and lengths. Retrieve requested scaffold DNA from the remote provider. Coverage depends on dataset and release. |
| IMG/VR | [deepclust-img-vr](../../deepclust-img-vr/SKILL.md) | [memo](../../deepclust-img-vr/references/memo.md) | Complete selected release cached; native-ID protein membership, BGZF nucleotide indexing and batch extraction implemented. Original host context remains incomplete for some proviruses. |
| MGnify | [deepclust-mgnify](../../deepclust-mgnify/SKILL.md) | [memo](../../deepclust-mgnify/references/memo.md) | Complete pinned occurrence and sequence-ID checks finished; mapped occurrences recovered. Historical assembly links found for some release misses; exact legacy gene-to-contig relations remain unresolved. |
| AGNOSTOS | [deepclust-agnostos](../../deepclust-agnostos/SKILL.md) | [memo](../../deepclust-agnostos/references/memo.md) | Full AGNOSTOS release inspected and metadata retained; source DNA still required for HMP/OSD/Malaspina. Authorized HMP TBLASTN candidates remain separate from official parents. |
| MGV | [deepclust-mgv](../../deepclust-mgv/SKILL.md) | [memo](../../deepclust-mgv/references/memo.md) | Shared release cache and exact protein-membership lookup ready; full viral record is not necessarily the original host scaffold. |
| GPD | [deepclust-gpd](../../deepclust-gpd/SKILL.md) | [memo](../../deepclust-gpd/references/memo.md) | Implemented catalogue retrieval; original host scaffold is not guaranteed for prophage entries. |
| NCBI NR | [deepclust-nr](../../deepclust-nr/SKILL.md) | [memo](../../deepclust-nr/references/memo.md) | Public IPG first, then internal WP links; retain their union and reuse full-record caches. Internal access recovered all 30 earlier suppressed failures. |
| Metaclust | [deepclust-metaclust](../../deepclust-metaclust/SKILL.md) | [memo](../../deepclust-metaclust/references/memo.md) | INSDC, UniParc/GenBank/IPG/PATRIC, original JGI scaffolds and OM-RGC/Tara implemented; source gaps remain. |
| MetaEuk | [deepclust-metaeuk](../../deepclust-metaeuk/SKILL.md) | [memo](../../deepclust-metaeuk/references/memo.md) | Original2019_11 Tara contig acquisition and exact target extraction completed for the example; arbitrary future inputs still require exact release/target IDs. |
| SRC | [deepclust-src](../../deepclust-src/SKILL.md) | [memo](../../deepclust-src/references/memo.md) | SRC accessions identify source runs. Same-run LOGAN TBLASTN recovers candidate contigs and alignment evidence. Original nucleotide parentage requires independent evidence. |
| MERC | [deepclust-merc](../../deepclust-merc/SKILL.md) | [memo](../../deepclust-merc/references/memo.md) | MERC accessions identify source runs. Same-run LOGAN TBLASTN recovers transcript candidates. Original nucleotide parentage and genomic flanks require independent evidence. |
| TOPAZ | [deepclust-topaz](../../deepclust-topaz/SKILL.md) | [memo](../../deepclust-topaz/references/memo.md) | Conditional local-assembly adapter; bulk source discovery and mapping metadata not implemented. |
| NOVH3AHU | [deepclust-novh3ahu](../../deepclust-novh3ahu/SKILL.md) | [memo](../../deepclust-novh3ahu/references/memo.md) | Requires explicit source genome/contig mapping; no automatic all-release resolver. |
| NOV2M07A | [deepclust-nov2m07a](../../deepclust-nov2m07a/SKILL.md) | [memo](../../deepclust-nov2m07a/references/memo.md) | Requires explicit GEM genome/contig mapping; no automatic all-release resolver. |

The detailed IMG/JGI API reference remains [jgi-img.md](providers/jgi-img.md). The separate IMG/VR memo records why grouped POST was required despite single-file GET returning 404.

Tara is represented through contributing databases; see [Tara coverage and limits](providers/tara-coverage.md).


## Census and canonical reporting

The complete installed source census is finished and reusable. Do not rescan the
full Parquet for routine status. Its exact source/release scope, counts and
completion receipts are in `data/project-evidence.json` and
`reports/project_report.pdf`; `docs/project-report.md` is the editable source.
Those counts describe retained identifier rows, not unique amino-acid sequences.
No separate SMAGs label was found; that does not establish sequence absence after
deduplication or under other provenance. Keep a single maintained report and do
not append legacy reports or create competing statistical summaries.
