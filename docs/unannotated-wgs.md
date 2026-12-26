# WGS assemblies with zero reported protein-coding genes

[Download the compressed TSV](https://raw.githubusercontent.com/NLM-DIR/deepclust-retrieval/main/data/unannotated-wgs.tsv.gz) · [Snapshot evidence](../data/project-evidence.json)

On December 26, 2026, **1,312,888 GenBank WGS assemblies** met the filter. They span **48,971 assembly TaxIDs** and **37,294 BioProjects**. Each row represents one versioned GenBank assembly. Another assembly in the same BioProject may have protein annotations.

## How to use the list

Use `assembly_accession` for the genome, `wgs_master` for the WGS project, and `taxid` for the organism assigned to that assembly. The TaxID can be more specific than `species_taxid`. For example, from the repository root, print the archaeal assemblies with the column header.

```sh
gzip -dc data/unannotated-wgs.tsv.gz | awk -F '\t' 'NR == 1 || $6 == "archaea"'
```

A zero means NCBI reported zero protein-coding genes in the assembly summary. The genome can still encode proteins. This inventory cannot determine whether the same protein sequences occur in NR under another accession. It also cannot establish that all annotation is absent. The `other_annotation` flag identifies 61 rows with annotation metadata or other genes, including 10 with positive noncoding gene counts.

## Selection

The source tables are the current [GenBank](https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/assembly_summary_genbank.txt) and [RefSeq](https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/assembly_summary_refseq.txt) assembly summaries. See the [field definitions](https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/README_assembly_summary.txt). These URLs change over time. The evidence record `unannotated_wgs_20261226` includes source timestamps, byte counts and SHA-256 hashes.

1. Select current GenBank rows with a populated `wgs_master`. This limits the scope to WGS projects represented in the Assembly catalogue.
2. Require `protein_coding_gene_count` to equal zero. A missing count cannot qualify. Other annotation, including RNA, is allowed.
3. Match exact versioned accessions through `gbrs_paired_asm` in both directions. Check every paired RefSeq record, including pairs whose assemblies differ. Exclude any positive count, missing count or unresolved pairing. Keep assemblies without a pair. In this snapshot all retained assemblies had no linked RefSeq counterpart.
4. Keep one row per GenBank accession and version. Repeated WGS masters are possible. No filters on taxonomy, assembly size or completeness were applied.

| Classification of current GenBank WGS assemblies | Assemblies |
|---|---:|
| Positive GenBank protein-coding count | 2,588,666 |
| Missing GenBank protein-coding count | 1,036 |
| GenBank zero, positive paired RefSeq count | 152,296 |
| GenBank zero, unresolved RefSeq accession | 36,890 |
| **Retained** | **1,312,888** |
| **Total screened** | **4,091,776** |

## Retained assemblies by NCBI group

| Group | Assemblies |
|---|---:|
| bacteria | 1,160,604 |
| archaea | 42,771 |
| metagenomes | 26,005 |
| fungi | 20,467 |
| invertebrate | 15,123 |
| viral | 13,611 |
| other | 9,195 |
| plant | 8,891 |
| vertebrate_other | 8,756 |
| vertebrate_mammalian | 5,189 |
| protozoa | 2,276 |

## Fields and verification

The first 15 columns come from GenBank. They include the assembly and WGS identifiers, both TaxIDs, organism name, NCBI group, BioProject, BioSample, assembly level, release date, genome size in bases, contig count and three gene counts. `genbank_annotation` distinguishes rows with blank or `na` provider, annotation name and date plus zero reported gene counts from rows with other annotation. The final three columns give the paired RefSeq accession, pairing status and protein-coding count. `no_pair` with `na` means no paired RefSeq accession was identified.

The file has a header and 1,312,888 data rows. All assembly accessions are unique and every row has a positive integer TaxID.

```sh
printf '%s  %s\n' 'a8f1ea76c4dd0919b5916b6a60bd20711605292dcbd9fe7b060e4c73a745e4d3' 'data/unannotated-wgs.tsv.gz' | sha256sum -c -
```
