# CNGBdb and marine sequence catalogues

[China National GeneBank DataBase (CNGBdb)](https://db.cngb.org/) provides biological data resources and access to the [CNGB Sequence Archive (CNSA)](https://db.cngb.org/cnsa/). CNSA archives submitted sequence data, projects, samples and assemblies. CNGBdb also integrates information from other sources, including NCBI and UniProt; an entry in its search interface is not necessarily unique to CNSA. See the [CNGBdb data resource descriptions](https://db.cngb.org/data_resources).

CNSA is distinct from CNCB-NGDC's Genome Sequence Archive and from the INSDC member archives at NCBI, ENA and DDBJ. A CNSA record should not be assumed to have an INSDC counterpart without a documented cross-reference.

## Access

- [CNGBdb home](https://db.cngb.org/) and [CNSA search and submission](https://db.cngb.org/cnsa/).
- [CNSA download information](https://db.cngb.org/cnsa/download/). Access conditions depend on the dataset; the CNSA page describes public data as searchable and downloadable by registered users. Direct public FTP links below were accessible in the checks described in the [database overview](additional-sequence-databases.md#gopc-interface-and-storage).
- [Marine dataset MDB0000002](https://db.cngb.org/maya/datasets/MDB0000002) and its [download directory](https://ftp.cngb.org/pub/SciRAID/microbiomics/MDB0000002/).

## Global Ocean Microbiome Catalogue (MDB0000002)

The [authors](https://doi.org/10.1038/s41586-024-07891-2) assembled publicly available marine metagenomes and produced the Global Ocean Microbiome Catalogue (GOMC) of genomes and the Global Ocean Microbiome Protein Catalogue (GOPC). These are related but distinct collections.

| Resource | Contents | Public source |
| --- | --- | --- |
| GOPC | Approximately 2.458 billion representative protein sequences, clustered at 95% amino-acid identity and 99% coverage. | [GOPC.geneset.pep.fa.gz](https://ftp.cngb.org/pub/SciRAID/microbiomics/MDB0000002/GOPC.geneset.pep.fa.gz) |
| Recovered MAGs | 43,191 nucleotide genome bins assembled by the authors. | [Individual FASTAs](https://ftp.cngb.org/pub/SciRAID/microbiomics/MDB0000002/43191.all_MAGs/), [compressed archive](https://ftp.cngb.org/pub/SciRAID/microbiomics/MDB0000002/43191.all_MAGs.tar.gz) |
| GOMC genomes | 24,195 species-level representative genomes, including recovered MAGs and previously available genomes. | [Individual FASTAs](https://ftp.cngb.org/pub/SciRAID/microbiomics/MDB0000002/24195.GOMC_genomes/), [compressed archive](https://ftp.cngb.org/pub/SciRAID/microbiomics/MDB0000002/24195.GOMC_genomes.tar.gz) |

The GOPC protein archive is 183,959,496,042 bytes compressed. Its published MD5, from the [CNGB checksum file](https://ftp.cngb.org/pub/SciRAID/microbiomics/MDB0000002/md5.txt), is `683212865e370f9529928fc5d97d0eae`. Example FASTA headers include `SRR8554752_GL2117254`: the run prefix can identify the source SRA run, while the gene identifier alone does not specify the source contig or its coordinates. A public protein-cluster member list and original gene-to-contig mapping have not been located in the checked files.

The genome FASTAs contain nucleotide contigs. For example, `GOMC.bin.7635` contains a contig named `k63_10331035`; the [authors' MAG source table](https://github.com/BGI-Qingdao/GOMC/blob/main/Sample_metadata/43191.MAGs.source_data.txt) connects that MAG to `SRR10072860`. A common run does not establish which contig encodes a particular GOPC protein. The [sample metadata](https://github.com/BGI-Qingdao/GOMC/blob/main/Sample_metadata/Source_sample.metadata.xls) and [genome-cluster membership table](https://github.com/BGI-Qingdao/GOMC/blob/main/Sample_metadata/dRep_cluster.membership.txt) provide further source and genome-cluster information.

For detailed source availability, mapping limitations, the observed LOGAN checks and the authors' methods, see [the GOPC investigation](additional-sequence-databases.md#gopc-interface-and-storage).
