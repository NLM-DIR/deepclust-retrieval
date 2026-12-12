# Source nucleotide retrieval capabilities

Statuses below retain their provider-specific evidence dates; the IMG batch
mapping/name-cache procedure was reviewed on 2026-12-12. They do not claim complete nucleotide coverage of each source.

| Source | Verified route | Remaining limits |
|---|---|---|
| NR | Public IPG first, then internal protein-to-nucleotide relationships; union of both; cached/internal full-record fetch then public nuccore fallback | Explicit reasons for truly missing or failed links; suppressed public WP records can retain internal links |
| IMG/M | [Local JGI Parquet export](img-local-metadata.md) and shared verified mappings; [IMG/MER fallback and full-scaffold export](img-scaffold-retrieval.md) | An unambiguous export row can supply the taxon. Unresolved records follow the configured fallback. Mapping is separate from nucleotide download; authentication and file availability can still block retrieval. |
| MGnify | Full release occurrence Parquet, assembly/analysis mapping, exact source contig | v5 individual-contig endpoint; v4.1 processed assembly download; current-release misses have a completed historical assembly-link investigation; exact legacy gene-to-contig recovery remains unresolved |
| TOPAZ | Public OSF original MAG GFF/FNA/FAA; exact gene IDs and original parent records | Both example proteins resolved; general source-MAG discovery is not fully automated |
| MetaEuk | Original 2019_11 Tara nucleotide catalogue, exact encoded source scaffold | Source and release identity must be preserved |
| MGV | Published viral nucleotide catalogue and official encoded genome ID | Viral records, not necessarily surrounding host chromosomes |
| GPD | Published viral nucleotide catalogue and official encoded genome ID | Viral records, not necessarily surrounding host chromosomes |
| AGNOSTOS | Published protein/contig/sample metadata and original source assemblies | Tara/GTDB/GOS example retrieval complete; original HMP/OSD/Malaspina assemblies remain unresolved. HMP similarity candidates are separate; GOS inputs are reads |
| Metaclust | Versioned GenBank/UniParc relationships, PATRIC/JGI/Tara metadata bridges | Some assembly/contig and original-source mappings remain unresolved |
| SRC | Same-run LOGAN availability and the reusable batch TBLASTN workflow | Protein-level assembly; no official original nucleotide parent. Partial matches are candidates |
| MERC | Same-run LOGAN availability and the reusable batch TBLASTN workflow | Protein-level assembly; no official original nucleotide parent. Partial matches are candidates |
| NovelFams UHGG | Exact original GFF with embedded full FASTA; earlier translation checks are optional historical validation | One current NOVH3AHU member resolved |
| NovelFams GMGB | Original genome and exact protein downloadable; family API confirms membership | Current context API omits parent contig; original GFF/neighbor mapping required |
| NovelFams GEM | Explicit supplied-mapping adapter | NOV2M07A original-source download/mapping still unverified |
| IMG/VR | Complete v4.1 source cache, native-ID protein membership, BGZF nucleotide index and cache-only batch resolver | Legacy names remain candidates; full host scaffolds come from matching whole IMG/VR records or the optional IMG cache. Viral-region host gaps require source IMG projects and provider restoration. See [procedure](imgvr-retrieval.md). |

Detailed per-source instructions and dated evidence live under `skills/`.
The full DeepClust census groups the NOV-prefixed families under NovelFams and
the IMG biome prefixes under IMG. Separate provider support for a release is
different from complete automatic resolution of arbitrary accessions.

An accession absent from MGnify 2026_07 metadata is not automatically absent
from the website or historical releases. The public representative protein API
is not a substitute for the complete occurrence metadata. A successfully
downloaded genome is not proof of a verified parent-contig relationship.

Latest per-provider totals and unresolved partitions are maintained in the
[canonical report](project-report.md) and its
[single evidence file](../data/project-evidence.json). A retrieved-protein total
means at least one valid nucleotide result, not all possible occurrences, unless
an explicit all-occurrence audit is stated. Similarity-search candidates are
reported separately from authoritative original-parent mappings.

The [access-layer review](access-layer-review.md) distinguishes automatic routes
from procedures needing supplied assets, documents occurrence/validation semantics,
and lists concrete cache, transport and file-count improvements.
