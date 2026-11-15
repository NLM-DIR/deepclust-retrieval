---
title: "SRC and MGnify: full SRA run comparison"
author: "DeepClust retrieval project"
date: "15 November 2026"
---

# Result and scope

**No SRA run accession is shared between the 632 SRC runs retained in DeepClust and the 50,201 resolved runs in the local MGnify 2026_07 occurrence release.** This is a complete comparison of those available run lists, without restricting either list to search hits or recombinase clusters.

The qualification matters: 761 MGnify assemblies have no resolved run link. Consequently, “SRC only” means absent from the resolved MGnify release mapping. It does not prove absence from those unresolved assemblies, other MGnify releases, or the current live service. Disjoint run accessions also do not imply disjoint protein sequences or biological samples.

| Run-accession set | Distinct runs |
|---|---:|
| SRC in the complete DeepClust accession index | 632 |
| MGnify, all resolved runs in the local release | 50,201 |
| Shared | 0 |
| SRC only in this comparison | 632 |
| MGnify only in this comparison | 50,201 |
| Union | 50,833 |

Overlap is 0% of either run list, and the Jaccard index (intersection divided by union) is 0. All 2,012,529,592 SRC protein identifier rows belong to runs absent from the resolved MGnify mapping. These are retained rows, not a count of unique protein sequences.

# What was compared

**SRC.** All 256 completed accession-index buckets were scanned, covering all 19,388,011,922 sequence-Parquet rows. Every `SRC_` accession had to match `SRC_<SRR/ERR/DRR run>_<numeric protein suffix>`; for example, `SRC_ERR1017187_10000399` yields `ERR1017187`. Duplicate rows count toward protein-row weights, but each run appears once in the run set. The total exactly matches the independent census of 2,012,529,592 SRC rows, with zero parsing failures.

**MGnify.** All resolved relationships in the completed, release-restricted ERZ-to-SRA mapping were used. Its prior release inventory examined all 8,548,176,522 occurrence rows across 69,564 row groups. Every distinct assembly/run pair was retained, including multiple runs for one assembly.

| MGnify mapping coverage | Count |
|---|---:|
| Distinct ERZ assembly accessions in the release | 51,274 |
| Assemblies with a resolved run link | 50,513 (98.52%) |
| Assemblies without a supported run link | 761 |
| Distinct assembly/run pairs | 51,084 |
| Distinct SRA run accessions | 50,201 |

<div class="pagebreak"></div>

# Breakdown of the lists

| Accession prefix | SRC runs | MGnify runs | Shared runs |
|---|---:|---:|---:|
| SRR | 501 | 26,502 | 0 |
| ERR | 131 | 22,959 | 0 |
| DRR | 0 | 740 | 0 |
| Total | 632 | 50,201 | 0 |

MGnify pipeline associations also show no shared runs. Pipeline groups overlap because a run can be associated with more than one processing version; their counts must not be summed as distinct runs.

| MGnify pipeline version | Distinct associated runs | Shared with SRC |
|---|---:|---:|
| 4.0 | 37 | 0 |
| 4.1 | 17,087 | 0 |
| 5.0 | 36,968 | 0 |

The mapping retained the following evidence classes. Counts here are assembly/run pairs, not distinct runs. Title/alias-based mappings additionally required agreement with sample provenance; they remain distinguished from explicit run relationships.

| MGnify mapping method | Assembly/run pairs |
|---|---:|
| MGnify v1 run relationship | 49,864 |
| MGnify v2 run relationship | 431 |
| ENA run relationship | 420 |
| ENA title/alias and sample verified | 338 |
| ENA dated title/alias and sample verified | 31 |
| Total | 51,084 |

Example SRC-only runs are `ERR1017187`, `ERR1019366`, `ERR1022692`, `ERR1035437` and `ERR1035438`. Example MGnify-only runs are `DRR000713`, `DRR000714`, `DRR014734`, `DRR014782` and `DRR014783`. These are lexicographic examples, not a selected biological subset.

# Complete accession table

The [compressed TSV](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/data/src-mgnify-sra-runs.tsv.gz) contains all 50,833 distinct runs, one row per run, sorted by accession. It is plain text after gzip decompression.

The columns are `run_accession`, `membership`, `src_protein_rows`, `mgnify_assemblies`, `mgnify_pipeline_versions` and `mgnify_mapping_methods`. Assembly IDs, versions and methods are semicolon-separated when multiple values apply. The table preserves all linked release ERZ IDs for each run.

The shared list is empty. Empty MGnify fields on an SRC-only row mean no relationship in the compared mapping, not an assertion that the run lacks an assembly anywhere.

<div class="pagebreak"></div>

# Validation and reproducibility

The [analysis script](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/scripts/deepclust/audit/compare_src_mgnify_runs.py) reads only accession data, aggregates SRC row counts by run, loads the completed MGnify mapping, and performs exact set intersection and differences. All paths, worker settings and the expected independent SRC census are supplied through an external JSON configuration. Four workers, with one DuckDB thread and a 512 MB memory setting each, completed the comparison in 169 seconds. No protein FASTA, assembly download or per-protein intermediate was created. The compressed result occupies 334,485 bytes.

The following checks passed:

- Every completed accession-index bucket was processed, with its size and modification time checked against its completion inventory before and after reading. Existing bucket checksum records were preserved; the entire index was not rehashed for this comparison.
- Exact SRC format validation and the independent SRC row census reconciled, with zero unparsed rows.
- The MGnify compressed mapping checksum and all assembly/run totals matched its completion receipt. There were no repeated assembly/run pairs or assemblies simultaneously labeled mapped and unresolved.
- The generated gzip table was read to its end and its exact accession union and row count were verified.
- An independent regular-expression extraction of every SRR/ERR/DRR token from the raw decompressed MGnify mapping recovered the same 50,201 runs and again found zero SRC overlap.
- Three synthetic tests passed: set/row-weight/export accounting with duplicate SRC rows and an unresolved assembly; rejection of a mismatched SRC census; and rejection of a changed MGnify mapping checksum.

The canonical record `SRC_MGnify_full_SRA_run_comparison` in [project-evidence.json](https://github.com/tolstoy-cbb/deepclust-retrieval/blob/main/data/project-evidence.json) preserves the full configuration, source identities, completion-receipt fingerprints, bucket checks, per-SRC-run counts, script/test fingerprints and output SHA-256. The same repository commit contains this report, its Markdown source, the script, tests and accession export. Use that commit to pin the result rather than an evolving `main` link.

These checks establish faithful comparison of the available identifier lists. They do not test protein-sequence equivalence, sample-level overlap, all original read contributions before SRC clustering, or missing MGnify assembly relationships.

# Source context and references

SRC is the Soil Reference Catalog described by the PLASS project. Its official description reports protein-level assembly of 640 soil metagenome samples and catalogue clustering at 90% identity and coverage. The measured 632 retained DeepClust run identifiers should not be subtracted from that published sample count: samples, sequencing runs and retained representative identifiers are different units. This analysis does not establish why those two counts differ.

- [Official PLASS repository and SRC description](https://github.com/soedinglab/plass).
- Steinegger, Mirdita and Söding (2019), “Protein-level assembly increases protein sequence recovery from metagenomic samples manyfold.” [Nature Methods, DOI: 10.1038/s41592-019-0437-4](https://doi.org/10.1038/s41592-019-0437-4).
- [MGnify 2026_07 occurrence metadata](https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2026_07/mgy_proteins_metadata.parquet), the pinned release underlying the local assembly inventory.
- [MGnify API](https://www.ebi.ac.uk/metagenomics/api/v1/), the source of explicit assembly/run relationships. Per-record request URLs and evidence are retained in the cached mapping provenance.
