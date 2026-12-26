# GenBank WGS assemblies without protein annotations or RefSeq links

[Download the compressed TSV](https://raw.githubusercontent.com/NLM-DIR/deepclust-retrieval/main/data/unannotated-wgs.tsv.gz) · [Snapshot evidence](../data/project-evidence.json)

On December 26, 2026, **1,312,888 GenBank WGS assemblies** had zero reported protein-coding genes and no RefSeq link. They span **48,971 assembly TaxIDs** and **37,294 BioProjects**. Each row represents one versioned GenBank assembly. Another assembly in the same BioProject may have protein annotations.

## Asgard archaea across all assembly types

[Download the Asgard TSV](https://raw.githubusercontent.com/NLM-DIR/deepclust-retrieval/main/data/asgard-unannotated.tsv) · [View on GitHub](../data/asgard-unannotated.tsv)

The December 26, 2026 scan found **807 qualifying assemblies** across **63 TaxIDs** and **84 BioProjects**. Of these, 807 have a WGS master and 0 have none.

This separate search checked all 2,202 current GenBank assemblies under [Promethearchaeati, TaxID 1935183](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=1935183). It excluded 10 assemblies with a RefSeq link, then 1,385 with a positive protein-coding count and 0 with a missing count. The WGS subset agrees accession for accession with the larger TSV.

The search followed parent links in `nodes.dmp` and resolved aliases in `merged.dmp` from [NCBI Taxonomy](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz). The TSV preserves the assembly's original `taxid` alongside `current_taxid`. This identifies assemblies classified as Asgard. Mixed metagenomes assigned elsewhere may also contain Asgard DNA.

## How to use the WGS list

Use `assembly_accession` for the genome, `wgs_master` for the WGS project, and `taxid` for the organism assigned to that assembly. The TaxID can be more specific than `species_taxid`. For example, from the repository root, print the archaeal assemblies with the column header.

```sh
gzip -dc data/unannotated-wgs.tsv.gz | awk -F '\t' 'NR == 1 || $6 == "archaea"'
```

A zero means NCBI reported zero protein-coding genes in the assembly summary. The genome can still encode proteins. This inventory cannot determine whether the same protein sequences occur in NR under another accession. It also cannot establish that all annotation is absent. The `other_annotation` flag identifies 61 rows with annotation metadata or other genes, including 10 with positive noncoding gene counts.

## Selection

The source tables are the current [GenBank](https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/assembly_summary_genbank.txt) and [RefSeq](https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/assembly_summary_refseq.txt) assembly summaries. See the [field definitions](https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/README_assembly_summary.txt). These URLs change over time. The evidence record `unannotated_wgs_20261226` includes source timestamps, byte counts and SHA-256 hashes.

1. Select current GenBank rows with a populated `wgs_master`. This limits the scope to WGS projects represented in the Assembly catalogue.
2. Require `protein_coding_gene_count` to equal zero. A missing count cannot qualify. Other annotation, including RNA, is allowed.
3. Exclude any GenBank record with a populated `gbrs_paired_asm`, even if that RefSeq accession is absent from the current report. Also exclude any GenBank accession and version named by a current RefSeq row in that field. RefSeq gene counts play no role in this decision.
4. Keep one row per GenBank accession and version. Repeated WGS masters are possible. No filters on taxonomy, assembly size or completeness were applied.

| Classification of current GenBank WGS assemblies | Assemblies |
|---|---:|
| Positive GenBank protein-coding count | 2,588,666 |
| Missing GenBank protein-coding count | 1,036 |
| GenBank zero, RefSeq link present | 189,186 |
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
