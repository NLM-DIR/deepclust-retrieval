# Additional sequence databases

This page lists candidate sources for protein searches and nucleotide recovery.
They are not separate source labels in the [installed DeepClust census](project-report.md#complete-source-census). That does not establish that their sequences are absent: underlying samples and sequences can overlap IMG, MGnify, NR and other sources. No sequence-level overlap has been measured for this list.

| Source | Content | Access and relevance | Nucleotide mapping status |
| --- | --- | --- | --- |
| [SPIRE](https://spire.embl.de/) | Metagenomic sample assemblies, predicted proteins, metagenome-assembled genomes and genome species clusters. | [Downloads](https://spire.embl.de/downloads); assemblies are available by sample and in study-level collections. | The source assembly is part of the resource, but an exact protein-to-contig retrieval workflow has not been verified locally. See below. |
| [GOPC: Global Ocean Microbiome Protein Catalog](https://www.nature.com/articles/s41586-024-07891-2) | More than 2.458 billion marine microbial gene representatives, clustered at 95% amino-acid identity and 99% coverage. | [CNGB dataset](https://db.cngb.org/maya/datasets/MDB0000002); [protein FASTA](https://ftp.cngb.org/pub/SciRAID/microbiomics/MDB0000002/GOPC.geneset.pep.fa.gz). | The public FASTA headers sampled do not identify the parent contig. Authors' pipeline generates GFFs, but their public availability and mapping of clustered members require investigation; see below. |
| [GMGC: Global Microbial Gene Catalog](https://gmgc.embl.de/) | 302,655,267 nonredundant genes from metagenomes and isolate genomes across 14 habitats. | [Download page](https://gmgc.embl.de/download.cgi); provides clustered sequence and genome resources. | An accession-to-contig recovery procedure and coverage have not yet been verified for our workflow. |
| [WVDB: wastewater virus database](https://zenodo.org/records/20276352) | 21,015 near-complete virus genomes and an RdRp protein FASTA. | Public download, particularly relevant to RNA-virus searches. | Genome and protein files are available; their exact identifier mapping needs to be checked. |
| [WVirDB: wastewater treatment plant viruses](https://zenodo.org/records/14943260) | 298,933 DNA viral genomes and 11,788 RNA viral genomes. | Public nucleotide FASTA; protein prediction or an available annotation set would be needed for a protein search. | The nucleotide FASTA is available; a protein-to-nucleotide map has not been established. |
| [Global Soil Virus Atlas](https://www.nature.com/articles/s41564-024-01686-x) | Soil viral contigs, predicted proteins and associated metadata. | [Dataset](https://doi.org/10.25584/2229733). | Contig and gene metadata are described in the publication; their linkage has not been tested locally. |
| [MGnify soil genome catalogue](https://www.ebi.ac.uk/metagenomics/api/v1/genome-catalogues/soil-v1-0?format=api) | Soil MAGs and isolate genomes with protein catalogues clustered at several identity levels. | [Protein-catalogue directory](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/soil/v1.0/protein_catalogue/). | This is an MGnify catalogue; overlap with the MGnify protein release and the genome-to-protein mapping need review. |

The [OM-RGC v2 archive](https://zenodo.org/records/24461645) provides an ocean gene catalogue and nucleotide gene sequences. OM-RGC is already relevant to our Metaclust source investigation, so this is an additional release to compare, not a new independent source.

## SPIRE: metagenomic assemblies and genome clusters

[SPIRE](https://spire.embl.de/) is the Searchable Planetary-scale mIcrobiome
REsource. It is organized around consistently processed **metagenomic samples,
their assemblies and derived genomes**, with environmental and study metadata.
The assembly-oriented organization does not mean that its input is unrelated to
metagenomics: the publisher states that the vast majority of samples are shotgun
metagenomes from environmental samples. Some samples are enriched by cell
sorting; those are flagged and need not represent the original community.
[SPIRE FAQ](https://spire.embl.de/faqs).

The [2024 publication](https://doi.org/10.1093/nar/gkad943) describes 99,146
samples from 739 studies, approximately 16 terabase pairs of assembled contigs,
35 billion predicted proteins, and 1.16 million medium- or high-quality
metagenome-assembled genomes (MAGs). These are the paper's release-specific
figures; the current website reports a different sample and study count for its
present interface, so do not combine the two sets as a single census.

For each sample, the assembly contains nucleotide contigs generated from its
sequencing data. These are community assemblies, not necessarily complete
genomes or assemblies of a single organism. Genes are predicted on the contigs;
some contigs are grouped into MAGs. Thus assembly contigs, predicted protein
sequences, and MAGs are related but distinct outputs. The publisher reports
MEGAHIT for assembly, Prodigal in metagenomic mode for gene calling, and
MetaBAT2 for binning. Multiple runs from a sample may be pooled before
processing, so one SPIRE sample is not always one SRA run. See the
[methods and sample definitions](https://spire.embl.de/faqs).

SPIRE also groups MAGs and reference genomes into species-level **genome**
clusters and provides a representative genome per cluster. These are not
LOGAN50-style protein clusters: a genome representative and its member list do
not automatically identify all proteins similar to a query, nor do they cover
every gene on the complete set of sample assemblies. The SPIRE download page
also offers HMM-extracted marker proteins; those markers are not a general
representative set for all predicted proteins. See [SPIRE downloads](https://spire.embl.de/downloads).

### Access and search implications

The publisher describes sample-level assembly and genome downloads, bulk
study-level downloads, gene calls, and genome and cluster metadata. Start with
the [downloads page](https://spire.embl.de/downloads) and the
[data-access FAQ](https://spire.embl.de/faqs); access, file formats, exact
protein-to-contig relationships and completeness should be checked for the
specific release and study before planning a download. The relationship between
SPIRE IDs, original contigs, protein sequences and coordinates has not been
validated in this project.

The publisher reports approximately 35 billion predicted proteins, but a
complete protein representative set and protein-cluster membership mapping have
not been established for this workflow. Therefore a LOGAN/MGnify-style
representative search followed by full **protein** cluster expansion is not
ready for SPIRE. A full assembly-protein search would require the relevant
published gene calls or reproducible gene prediction; alternatively, a new
protein representative set and its membership mapping would need to be built
and validated. Searching representative genomes alone is a narrower search,
with different coverage, and must not be described as a search of all SPIRE
proteins. No SPIRE database has been built or searched as part of this review.

## GOPC interface and storage

For an overview of CNGBdb, CNSA, and access to its marine catalogues, see [CNGBdb and marine sequence catalogues](cngbdb.md).

The [authors' publication](https://www.nature.com/articles/s41586-024-07891-2) describes prediction from assembled metagenomic contigs followed by MMseqs2 clustering. GOPC is a **protein catalog**; GOMC is the related **genome catalog**. Their source samples and genomes may overlap other databases.

On 5 December 2026, the following read-only checks succeeded from the development server:

- CNGB returned HTTP 200 for [`GOPC.geneset.pep.fa.gz`](https://ftp.cngb.org/pub/SciRAID/microbiomics/MDB0000002/GOPC.geneset.pep.fa.gz), with `Content-Length: 183959496042` bytes and `Accept-Ranges: bytes`. The [archive MD5 list](https://ftp.cngb.org/pub/SciRAID/microbiomics/MDB0000002/md5.txt) gives `683212865e370f9529928fc5d97d0eae` for this file. File size is compressed; no uncompressed size or local database size has been measured.
- A short byte-range request was decompressed and produced FASTA records without downloading the full archive. Example header: `SRR8554752_GL2117254`; another is `SRR9108847_GL4460654`. The run prefix is useful for source tracing, but it is not a nucleotide-contig identifier.
- The [CNGB archive directory](https://ftp.cngb.org/pub/SciRAID/microbiomics/MDB0000002/) lists the protein FASTA, MD5 file, 43,191 MAGs, 24,195 GOMC genomes and supplementary data. A browsed GOMC genome leaf contained a `.fa` genome file. It is a separate genome resource; no relationship from the sampled GOPC protein to that particular genome has been established.
- The authors' [gene-set pipeline](https://github.com/BGI-Qingdao/GOMC/blob/main/Part4.Geneset.sh) uses MetaGeneMark, generates per-sample nucleotide-gene FASTA and GFF, translates proteins and clusters them. Its [GFF-generation code](https://github.com/BGI-Qingdao/GOMC/blob/main/bin/p4_deal_gmm.pl) records the source contig, gene coordinates, strand and `GL` gene identifier. The pipeline also uses an intermediate containing nucleotide gene sequences; these genes are not full contigs.

The portal's sample API also links individual MAG names to CNGB sample and assembly identifiers. For example, `get_sample` queried for `GOMC.bin.7635` returns sample `CNS0706462`, assembly `CNA0065652`, and the [sample directory](https://ftp.cngb.org/pub/CNSA/data2/CNP0004049/CNS0706462/). The [assembly directory](https://ftp.cngb.org/pub/CNSA/data2/CNP0004049/CNS0706462/CNA0065652/) contains `GOMC.bin.7635.fa.gz`; no GFF was listed there when checked. A second sample, `GOMC.bin.10198`, similarly listed only its assembly FASTA. A `get_sample` query for `GL13789196` returned zero records; the same endpoint did resolve the MAG name. These are sample/genome lookups, not a demonstrated GOPC protein lookup. The [website download API](https://db.genomics.cn/maya/api/get_download?dataset_id=MDB0000002&per_page=50) lists eight public download entries, none described as a GOPC protein-to-contig or GFF map.

CNGB's [CNSA archive](https://db.cngb.org/cnsa/) is separate from [CNCB–NGDC](https://ngdc.cncb.ac.cn/), which operates GSA. Neither should be conflated with the three INSDC member archives (GenBank, ENA and DDBJ). Presence in a CNSA assembly does not by itself establish presence in an INSDC archive.

The checked top-level archive listing does **not** expose the generated per-run GFFs, full per-sample assemblies, or a cluster representative-to-all-members table. This observation does not prove they are unavailable elsewhere. We have not verified a public API for direct accession-to-scaffold lookup, recovered a specific GOPC hit's parent contig, or established that GOMC genomes cover all GOPC source contigs. A `GL` number cannot by itself be interpreted as a scaffold coordinate.

To support reliable retrieval, the missing pieces to locate or request from the authors are: the original per-run gene-to-contig GFFs or equivalent table; the corresponding original assembled contigs; and the cluster representative-to-member relationships if all source occurrences are required. Once those are available, batch lookup should preserve the original GOPC protein ID, the representative/member relationship, run, source contig, coordinates and strand. Without those mappings, an SRA run or a similar sequence is only a lead, not an identified original parent scaffold.

## How GOPC was created and what is needed for original contigs

[Chen et al. (2024)](https://doi.org/10.1038/s41586-024-07891-2) reanalysed marine metagenomes from NCBI, EBI and JGI collected between August 2009 and July 2020. The paper reports 24,395 metagenomes and 237.02 Tb of sequence data. It describes assembling each sample's cleaned reads with MEGAHIT, producing contigs, and recovering 43,191 metagenome-assembled genomes. The 24,195-genome GOMC catalogue was formed separately by combining and dereplicating recovered and previously available genomes. GOPC was constructed from predicted genes of the assembled metagenomic contigs, so it is not safe to assume that every source contig belongs to a released MAG.

The paper describes MetaGeneMark v3.38 gene prediction followed by MMseqs2 easy-linclust at 95% sequence identity and 99% coverage. The [released workflow](https://github.com/BGI-Qingdao/GOMC/blob/main/Part1.metagenome_reconstruction.py) includes read extraction, SOAPnuke filtering, MEGAHIT assembly and MetaBAT2 binning; it declares MEGAHIT v1.2.9, while the paper states v1.1. Reconstructing an original assembly would therefore require confirming the actual software versions, inputs and parameters rather than assuming the publication and released script are identical.

The [gene prediction conversion script](https://github.com/BGI-Qingdao/GOMC/blob/main/bin/p4_deal_gmm.pl) writes GFF rows using the original input contig ID, start, end, strand and `GL` gene ID; it also writes nucleotide gene sequences. The gene number is generated sequentially within a sample and depends on its input contig and gene order. The observed protein ID carries the sample/run prefix and gene ID, not the parent contig itself. With the matching original sample GFF and matching assembly, a protein ID can in principle be linked to its original contig. We have not located those per-sample GFF and original full-assembly files in the checked public archive or verified that they can be reconstructed exactly.

The public GOMC and MAG FASTAs contain assembled contigs belonging to genome bins. They are real nucleotide sequences, but the sampled GOPC gene has not been mapped to any of them; contigs outside those bins might not be represented. A cluster representative's original gene location is distinct from locations of other proteins grouped into its 95%-identity cluster. To recover all members and their original locations, both the membership table and per-sample gene-to-contig mappings are required.

## GOPC novelty relative to other collections

The GOPC inputs were **24,395 publicly available marine metagenomes** from NCBI, EBI and JGI collected in August 2009–July 2020, not a new set of samples generated for this catalogue. The authors reassembled the data, predicted proteins and clustered them. Their methods and gene-calling choices can produce sequences or boundaries that differ from other analyses of the same reads. A different GOPC sequence is not by itself evidence of a different biological sample or organism. [Chen et al. (2024)](https://doi.org/10.1038/s41586-024-07891-2).

The authors compare GOPC with OM-RGC v2, GMGC10 and a mangrove catalogue and report greater breadth. Their figure compares **KEGG ortholog categories**, not the fraction of exact GOPC protein sequences absent from those resources. They report approximately 803 million GOPC genes assigned to 10,287 KEGG orthologs; unassigned proteins are not automatically novel. Their 20,295 MAGs unassigned at species level against their GTDB reference are a **genome-level** result, not a count of unique GOPC proteins.

The exact or near-identity overlap with the locally installed DeepClust and the current MGnify release has not been measured. Existing source labels and the publication's functional-category comparison cannot provide that overlap. GOPC may add differently assembled or predicted proteins even for shared samples; the number added requires an actual sequence comparison.

## GOPC original genome and metadata investigation

The [GOMC website](https://db.genomics.cn/meta/datasets/MDB0000002) and its [download directory](https://ftp.cngb.org/pub/SciRAID/microbiomics/MDB0000002/) were reachable on 5 December 2026. The website's `GET` [gene catalogue endpoint](https://db.genomics.cn/maya/api/get_gene_catalog?dataset_id=MDB0000002) reports 2,458,203,511 genes and summary fields; this is a catalogue-level endpoint, not a demonstrated protein-to-contig lookup. The [download endpoint](https://db.genomics.cn/maya/api/get_download?dataset_id=MDB0000002) lists the public genome and protein archives.

Three authors' tables clarify relationships:

- [`43191.MAGs.source_data.txt`](https://github.com/BGI-Qingdao/GOMC/blob/main/Sample_metadata/43191.MAGs.source_data.txt): 43,191 rows with `GOMC_id`, latitude, longitude, combined latitude/longitude, source database and source sample. Counting its rows gives 40,966 labeled NCBI SRA, 1,287 NCBI GCA, 527 JGI and 411 source data unavailable. Multiple MAGs can share a sample. A matching SRA run identifies candidate MAGs, not which MAG or contig encodes a given protein.
- [`Source_sample.metadata.xls`](https://github.com/BGI-Qingdao/GOMC/blob/main/Sample_metadata/Source_sample.metadata.xls): 5,514 sample rows; despite its extension it is tab-delimited text. Its columns include run, latitude/longitude, location, depth, dates, environmental measurements, host, title, description, study, BioProject, BioSample, taxonomy, habitat, instrument and sequencing/library details.
- [`dRep_cluster.membership.txt`](https://github.com/BGI-Qingdao/GOMC/blob/main/Sample_metadata/dRep_cluster.membership.txt): 24,195 rows with genome-cluster representative, count and member genomes. This is **genome** cluster membership, not GOPC protein cluster membership.

The independent [GOMC genome metadata](https://zenodo.org/records/20219287/files/gomc_metadata.tsv) lists the 24,195 representative genomes with GTDB v207 taxonomy, assembly statistics, quality and annotation counts. For representative MAGs, its taxonomy corresponds to the nested CNGB directory, which enables a direct FASTA URL without fetching the complete archive. It does not cover all 43,191 recovered MAGs. The complete archives are 33,068,644,897 bytes for recovered MAGs and 19,227,227,555 bytes for representative genomes, compressed; individual FASTAs are also accessible.

For `SRR10072860_GL13789196`, the protein FASTA contains 371 amino acids but no protein name. The sample is marine sediment from Singapore (BioSample `SAMN12687859`, BioProject `PRJNA563777`). The source table relates the run to `GOMC.bin.7635`, available as an [original MAG FASTA](https://ftp.cngb.org/pub/SciRAID/microbiomics/MDB0000002/43191.all_MAGs/d__Bacteria/p__Planctomycetota/c__UBA1135/o__UBA1135/f__GCA-002686595/g__DUCM01/GOMC.bin.7635.fa). This is a run-to-MAG relationship only: the tables checked do not establish a mapping of the protein to that MAG or to a particular contig. The original gene GFF or an equivalent protein-to-contig table is still needed.

## Same-run LOGAN availability check

A live HTTP HEAD check on 5 December 2026 used run accessions from three headers sampled from the GOPC FASTA:

| GOPC protein | LOGAN contigs | LOGAN unitigs |
| --- | --- | --- |
| `SRR8554752_GL2117254` | HTTP 404 | HTTP 200 |
| `SRR9108847_GL4460654` | HTTP 200 | HTTP 200 |
| `SRR9108849_GL5718439` | HTTP 200 | HTTP 200 |

For example, the checked contig URL for the second run is [SRR9108847.contigs.fa.zst](https://s3.amazonaws.com/logan-pub/c/SRR9108847/SRR9108847.contigs.fa.zst). These are LOGAN reassemblies of the same SRA run, not a verified copy of the original GOPC assembly. No assembly or sequence was downloaded for this check. Run availability alone does not map a GOPC protein to a contig; a protein-to-translated-nucleotide search would produce candidate matches that require evaluation, and may not recover the full original scaffold. The first run's contig HTTP 404 applies to the checked LOGAN object; it does not establish that the original assembly is unavailable.
