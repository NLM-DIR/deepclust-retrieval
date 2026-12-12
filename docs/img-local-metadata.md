# Local IMG protein-to-scaffold metadata

The JGI export dated 2026-12-09 contains protein identifiers, IMG taxon IDs,
original scaffold IDs, scaffold lengths, gene coordinates and strands. Its
`samples.parquet` contains dataset metadata; `imgvr_links.parquet` links
IMG/VR viral regions to original scaffolds. It contains **no nucleotide or
protein sequence**. Mapping a protein to a scaffold does not retrieve that
scaffold's DNA.

## Files and coverage

| Item | Files | Contents |
|---|---:|---|
| `README.md` | 1 | Export scope, schemas, and examples supplied by JGI. |
| `samples.parquet` | 1 | One row per IMG dataset/taxon: project, sample, ecosystem, geographic and assembly metadata. |
| `imgvr_links.parquet` | 1 | 23,005,540 records linking IMG/VR viral regions to their original IMG scaffolds. |
| `proteins/*.parquet` | 2,201 | 54,296,647,870 assembled CDS protein records with scaffold and coordinate metadata. |

The complete transferred export is approximately **510.96 GiB**, including
the 2,201 protein Parquet files. These are the provider-supplied records and
metadata, not a sequence database or a set of FASTA files. The source README
describes the snapshot as public and unrestricted; the sample table also
contains its own public-status and use-restriction fields.

The export README describes 54,967 public unrestricted metagenome,
metatranscriptome and combined-assembly datasets, with assembled protein rows
for 54,651 of them. The protein Parquet footers report **54,296,647,870 protein
records**, including 24,735,657 records without a scaffold length. These are
record counts, not a deduplicated count of protein sequences. The sample table
reports **29,395,966,143 assembled scaffolds** across 41,511 datasets; 13,456
datasets have no scaffold count there, so this is not a complete total. No deduplicated total of taxon/scaffold pairs is reported here.

The 54,967 dataset rows comprise 42,921 metagenome analyses, 11,321
metatranscriptome analyses and 725 combined assemblies. The sample table has
1,849 distinct non-null study names, but names are missing from 7,682 rows and
are not necessarily unique project identifiers. It contains SRA study or
experiment identifiers for 31,047 datasets. The IMG/VR file contains
23,005,540 viral-region link records, including original scaffold coordinates,
taxonomy, host and quality fields.

## Protein records

Each row in `proteins/*.parquet` describes an assembled protein-coding gene:

| Field | Meaning |
|---|---|
| `protein_id` | IMG gene/protein identifier, stored as text. |
| `taxon_id` | IMG dataset/taxon identifier. |
| `scaffold_id` | Original IMG scaffold identifier; it is not necessarily a GenBank accession. |
| `scaffold_length` | Full scaffold length in nucleotides, when available. |
| `start_coord`, `end_coord` | 1-based gene coordinates on the original scaffold. |
| `strand` | Gene orientation, `+` or `-`. |

All 54,296,647,870 rows have protein, taxon and scaffold identifiers. Scaffold
length is absent from 24,735,657 rows; each coordinate and strand field is
absent from two rows. These are **row counts**, not counts of distinct proteins
or scaffolds. The provider notes that lengths are unavailable for 28 legacy
`ok_genfs` taxa. `start_coord` and `end_coord` describe a gene, not the whole
scaffold, and cannot be used as a replacement for the full scaffold length.

## Sample and project metadata

`samples.parquet` has one row per `taxon_id`. The analysis types are 42,921
metagenomes, 11,321 metatranscriptomes and 725 combined assemblies. A row is an
IMG dataset; it should not automatically be counted as a unique biological
study or BioProject. The 1,849 distinct non-null `study_name` values are names,
not a verified number of unique projects.

Fields include `img_name`, `study_name`, `sample_name`, `analysis_type`,
`seq_center`, `img_version`, `img_taxonomy`, `sra_id`, sequencing status,
release date, and public/use restrictions. The ecosystem hierarchy includes
ecosystem, category, type, subtype and specific ecosystem. Geographic fields
include location, country, latitude and longitude. Assembly summaries include
assembled genome size, gene count and scaffold count.

The `sra_id` field is present in 31,047 dataset rows and describes SRA study or
experiment accessions; it should not be assumed to be a run accession. The
geographic-location field is present in 40,776 rows and latitude in 39,431.
Some descriptions and ecosystem fields were backfilled by the provider from
IMG names or taxonomy, as described in the supplied README.

## IMG/VR links

`imgvr_links.parquet` contains a UViG identifier, the original `taxon_id` and
`scaffold_id`, and the start/end coordinates of the viral region on that
scaffold. It also carries viral-region length, topology, concatemer status,
quality, completeness, geNomad score, viral-confidence score, vOTU, ICTV
taxonomy, genome type, predicted host, discovery method and source. Its
23,005,540 rows are link records, not necessarily 23,005,540 distinct viral
species or complete viral genomes.

Protein rows join samples on `taxon_id`. Protein-to-IMG/VR comparisons require
both `taxon_id` and `scaffold_id`, followed by an overlap between protein and
viral-region coordinates. A shared scaffold alone does not mean the protein
overlaps the viral region. The present local mapper uses the protein and sample
tables; it does not automatically assert an IMG/VR overlap.

## Configure and use

For example, a recorded lookup mapped native protein `JGI24215J29973_10000032` to IMG taxon `3300002345`, original scaffold `JGI24215J29973_1000003` (981 nt), gene coordinates 832–957 (+). Use the taxon/scaffold pair to request the complete DNA. [Validation record](img-retrieval-validation.md#local-img-metadata-export-mapping-10-december-2026)

Set `local_metadata_export` in the IMG batch configuration, with the fields
shown in [the example](../config/img-retrieval-batch.example.json):

- `protein_directory`: the actual directory containing the protein Parquet files.
- `samples_parquet`: the matching snapshot's `samples.parquet`.
- `release`: an explicit name for the export snapshot, stored as provenance.
- `batch_rows` and `use_threads`: explicit Arrow scan settings.

For the current deployment, the approved copy is under
`/netmnt/vast01/gp/home/tolstoy/IMG_cache/globus_incoming/IMG_export_protein_metadata_2026-12-09/`.
Pass the actual paths in configuration; the code has no machine-specific
default. Remove the configuration section to use the existing mapping paths
without the export. `retrieve_img_batch.py` and the `jgi` adapter of
`retrieve_nucleotides.py --mapping-only` use the same configured export. The
direct `map_img_requested_proteins.py` entry point accepts the same section in
[its own configuration](../config/img-batch-mapping.example.json) and preserves
the explicitly supplied `protein`, `native` and `taxon` identities.

The unified adapter and full retrieval driver consult existing relationships to select records needing local lookup. The direct mapper tries the configured export for all remaining input rows at its checkpoint before constructing its fallback mapper. A missing or malformed configured export can stop the command; omitting the section explicitly selects the older pipeline.

The adapter scans the export once for the requested batch of native IMG
protein IDs, retaining each original input ID. Arrow can skip Parquet row
groups when their statistics exclude the requested IDs, but the export is not
a protein-ID index and an uncached lookup may read a substantial amount of
data. No all-protein database or per-protein file is created by the lookup.
Unambiguous relationships with known full scaffold lengths are stored in the
shared IMG mapping cache with taxon, coordinates, strand, snapshot and source
provenance. Known taxon context can distinguish identical native identifiers
from different datasets; unresolved taxon or length conflicts are not guessed.

This is a scoped snapshot, not a complete inventory of all IMG sources. A
missing local match is **not** proof that a protein is absent from IMG. For
unresolved records, including legacy records without scaffold lengths, the
existing IMG metadata discovery and mapping routes remain in use. The
metadata-only command can retain a locally observed scaffold with unresolved
length if remote resolution fails, and marks the result incomplete.

For full nucleotide retrieval, the existing shared sequence caches and remote
IMG full-scaffold retrieval continue after mapping. Authentication and source
availability are unchanged. A scaffold identifier or the gene's start/end
coordinates are never substituted for the full DNA sequence.
