# Source nucleotide retrieval capabilities

Statuses below describe verified procedures and the example search as of
2026-11-07. They do not claim complete nucleotide coverage of each source.

| Source | Verified route | Remaining limits |
|---|---|---|
| NR | Internal protein-to-nucleotide relationships; public coded_by/IPG/ELink fallback; internal full-record fetch then public nuccore fallback | Explicit reasons for truly missing or failed links; suppressed public WP records can retain internal links |
| IMG/M | Exact Ga/taxon project aliases, official inventories, restoration, full bundle or GFF/FNA, persistent gene-to-contig and FASTA indexes | Expanded-hit projects must be enrolled; annotation-version/legacy-ID gaps and provider authentication/service failures |
| MGnify | Full release occurrence Parquet, assembly/analysis mapping, exact source contig | v5 individual-contig endpoint; v4.1 processed assembly download; release-absent IDs need historical investigation |
| TOPAZ | Public OSF original MAG GFF/FNA/FAA; exact gene IDs and protein validation | Both example proteins resolved; general source-MAG discovery is not fully automated |
| MetaEuk | Original 2019_11 Tara nucleotide catalogue, exact encoded source scaffold | Source and release identity must be preserved |
| MGV | Published viral nucleotide catalogue and official encoded genome ID | Viral records, not necessarily surrounding host chromosomes |
| GPD | Published viral nucleotide catalogue and official encoded genome ID | Viral records, not necessarily surrounding host chromosomes |
| AGNOSTOS | Published protein/contig/sample metadata and original source assemblies | Some HMP/OSD/Malaspina links or original assemblies unresolved; GOS inputs are reads |
| Metaclust | Versioned GenBank/UniParc relationships, PATRIC/JGI/Tara metadata bridges | Some assembly/contig and original-source mappings remain unresolved |
| SRC | Same-run LOGAN availability and an explicitly authorized TBLASTN trial | Protein-level assembly; no official original nucleotide parent. Partial matches are candidates |
| MERC | Same-run LOGAN availability and an explicitly authorized TBLASTN trial | Protein-level assembly; no official original nucleotide parent. Partial matches are candidates |
| NovelFams UHGG | Exact original GFF with embedded full FASTA and CDS translation validation | One current NOVH3AHU member resolved |
| NovelFams GMGB | Original genome and exact protein downloadable; family API confirms membership | Current context API omits parent contig; original GFF/neighbor mapping required |
| NovelFams GEM | Explicit supplied-mapping adapter | NOV2M07A original-source download/mapping still unverified |
| IMG/VR | Complete v4.1 source cache; 220.8 million protein-header mappings; BGZF nucleotide index and cache-only batch resolver | Native IMG gene IDs expose 33 direct subjects and 8,564 expanded members in this BLAST. Legacy names remain candidates; full host scaffolds come from matching whole IMG/VR records or the optional IMG cache. See [procedure](imgvr-retrieval.md). |

Detailed per-source instructions and dated evidence live under `skills/`.
The full DeepClust census groups the NOV-prefixed families under NovelFams and
the IMG biome prefixes under IMG. Separate provider support for a release is
different from complete automatic resolution of arbitrary accessions.

An accession absent from MGnify 2026_07 metadata is not automatically absent
from the website or historical releases. The public representative protein API
is not a substitute for the complete occurrence metadata. A successfully
downloaded genome is not proof of a verified parent-contig relationship.
