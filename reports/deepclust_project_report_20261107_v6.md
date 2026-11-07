---
title: "DeepClust project: installation, capabilities, results and retrieval problems"
author: "Prepared for tolstoy@nih.gov"
date: "Revision 6 | 2026-11-07 10:23 EST"
geometry: margin=0.8in
fontsize: 10pt
colorlinks: true
---

# Complete installed DeepClust database: measured source counts

Census completed 2026-11-07 10:23 EST. Every row of the installed full protein Parquet was scanned, reading the f0 accession column: 19,388,011,922 rows across 116,210 row groups. This is the full installed database, independent of any BLAST query.

| Database / source label | Protein identifier rows | Share |
|---|---:|---:|
| IMG | 13,977,237,406 | 72.0922% |
| SRC | 2,012,529,592 | 10.3803% |
| MGnify | 1,874,565,078 | 9.6687% |
| NR | 427,340,415 | 2.2041% |
| Metaclust | 425,852,078 | 2.1965% |
| AGNOSTOS | 356,373,247 | 1.8381% |
| MERC | 291,254,396 | 1.5022% |
| TOPAZ | 6,997,938 | 0.0361% |
| MetaEuk | 6,232,822 | 0.0321% |
| MGV | 4,372,943 | 0.0226% |
| GPD | 3,937,486 | 0.0203% |
| NovelFams | 1,318,521 | 0.0068% |
| **Total** | **19,388,011,922** | **100%** |

These are counts of retained protein identifier rows by their source labels after DeepClust preprocessing. They are not the original publication input counts, unique amino-acid sequence counts, genome counts, or an overlap-aware census of every source that may contain a sequence. IMG provenance prefixes are grouped under IMG; all NOV-prefixed identifiers are grouped under NovelFams, and MGV-GENOME identifiers under MGV. Other source prefixes remain visible with their observed labels. No row is silently discarded. The per-source totals sum exactly to the full Parquet row count.

The remaining sections preserve the earlier project report and its explicitly dated retrieval snapshots; those numbers are historical.

SMAGs was listed among the original published input sources, but no separately labeled SMAGs prefix was found in the installed accession column. This establishes absence of that retained label, not absence of SMAGs-derived sequences or Tara-derived proteins. Source labels may be lost when identical inputs are deduplicated.



# Project description: from DeepClust installation to nucleotide recovery

## Purpose

This project establishes a reusable local workflow for exploring DeepClust protein diversity, searching protein queries, recovering complete hit clusters, and identifying the full source nucleotide contigs that contain their proteins. It is designed for repeated searches with different protein inputs. The original BLAST/DIAMOND evidence and source provenance must remain attached to every recovered sequence.

DeepClust is a protein clustering system and a published collection of approximately 19.4 billion deduplicated protein sequences. Its main published dataset was constructed from approximately 22.8 billion input sequences collected from multiple sources in March–April 2022. The associated cluster resources enable a search against representatives to lead to a much larger set of related member proteins. DeepClust itself is not a unified nucleotide assembly database: full nucleotide recovery requires separate source-specific mappings and downloads.

## Software installation and working environment

The installed upstream retrieval package is `drostlab/deepclust_dataretrieval`, pinned locally to commit `b406fec8460d8044697c057bcb8c34f63549d98e`. Its checkout is under `/netmnt/vast01/cbb01/tolstoy/software/deepclust_dataretrieval/`. An isolated environment supplies PyArrow and DuckDB 1.5.6 for Parquet/index operations. Keep that environment pinned: the upstream retrieval implementation depends on an API changed in DuckDB 2.0.

Installed launchers include `/home/tolstoy/.local/bin/deepclust-find` for annotation-based cluster discovery and `/home/tolstoy/.local/bin/deepclust-extract` for indexed sequence extraction. The annotation table can locate candidate clusters by NR/UniProt names, accessions and keywords; it does not contain the full member sequences. The original cluster representative is the retrieval key; an NR-linked alternate representative is not interchangeable with it.

DIAMOND 2.2.8 is installed as `/home/tolstoy/.local/bin/diamond-blast`. Its ability to query BLAST databases directly was validated on a small fixture. The older DIAMOND on the original PATH lacked that support. Direct BLAST access avoids requiring a second multi-terabyte `.dmnd` copy for this workflow.

Project automation and source-specific retrieval scripts are maintained under `/home/tolstoy/LOGAN.dir/scripts/deepclust/`. Large data, cache and output assets reside on VAST storage. The active database extraction workspace is `/home/tolstoy/DEEPCLUST.dir/`.

## Protein data, indices and what they enable

There are separate resources for representatives, all protein members, cluster membership/index tables, and annotations. A representative search is a reduced search space; an all-member search evaluates the full supplied sequence collection. The indexed Parquet resource links protein identifiers and amino-acid sequences to cluster IDs; the cluster index records row locations and member counts so selected full clusters can be extracted without scanning all sequences.

The large data assets are installed locally. **All four tar archives have been extracted and verified**, and their original tars deleted after successful verification. The `.tar.verified.json` files are retained verification receipts, not remaining archives.

Database directory: `/netmnt/vast01/cbb01/tolstoy/deepclust/extracted/`.

| Extracted database | Verified files | Extracted size |
|:--|:--|:--|
| DeepClustParquet | 5 | 1,984.8 GiB |
| MMseqs2 cluster database | 10 | 331.6 GiB |
| Representative BLAST database | 165 | 366.3 GiB |
| All-member BLAST database | 2,773 | 6,103.4 GiB |

The final all-member BLAST verification completed **6 November at 16:21 EST**. No actual tar archives remain in the database root or extraction tree. Standalone centroid FASTA, cluster mappings, NR accessions and annotation files also reside in the database root.

At 2026-11-06 21:02 EST, the database filesystem had **12.29 TB free**; the IMG cache filesystem had **6.64 TB free**. Shared disk availability changes during downloads and indexing.

These resources enable: annotation-guided cluster discovery; sequence similarity searches; exact member-ID to cluster lookup; complete cluster protein extraction; and retrieval of the amino-acid sequence associated with each expanded hit. Clustering relationships and protein similarity do not establish a genomic location or a nucleotide parent.

## Search, expansion and preservation of results

The tested search design runs the same query protein FASTA against existing BLAST shards as separate jobs and merges their results. It is intended to measure timing and exploit available compute without converting the complete sequence collection to another format. Runtime and search parameters must be supplied consistently across shards; a merged file must preserve the original result fields and shard provenance.

The example search is stored under `XPO98011_shards_20261105_201248`. Indexed expansion produced **174,543 rows containing 174,305 unique member proteins from 670 original search subjects**. The resulting table preserves the whole original search row, cluster relationships and member amino-acid sequences. These are expanded member counts, not 174,305 independent original BLAST subjects.

The next stage classifies member proteins by their original source database and groups them into source-specific input files. Current sources include IMG, MGnify, AGNOSTOS, MGV, Metaclust, GPD, NR, SRC, MetaEuk, MERC, TOPAZ and two NovelFams identifier families. IMG/VR was investigated separately; explicitly named IMG/VR hits were not identified in the audited example input.

## Nucleotide recovery and reusable caches

For each protein, the objective is the **complete original source contig**, preserving all supported one-to-many mappings. Official accession relations, gene-to-scaffold metadata and exact source record IDs are preferred. A CDS sequence is not accepted as a complete contig. Viral regions, transcript assemblies and original Sanger reads must be labelled by their actual record type.

Source-specific workers resolve official protein-to-source relationships and retrieve complete nucleotide records. **The current IMG policy is full-project acquisition and persistent retention:** download project bundles or complete GFF/nucleotide pairs, build gene-to-contig and FASTA byte-offset indexes, and reuse them for future BLAST runs. This supersedes the earlier scaffold-only policy. Previously deleted available project data are being re-downloaded to `/netmnt/vast01/gp/home/tolstoy/IMG_cache`. MGnify uses a separate release-pinned occurrence database and processed-assembly cache. File readiness, mapping completion, and recovered nucleotide sequences are reported separately.

NR retrieval is now complete for this input. The implemented fallback order is internal protein-to-nucleotide mapping, public mapping if needed, internal full-record sequence retrieval, then public nuccore retrieval if the internal fetch fails. Public coded_by/IPG/ELink procedures remain documented. The user also authorized two specific same-run LOGAN alignment tests, one SRC and one MERC, where the protein-level catalogues lack a supplied nucleotide parent. Those results remain candidate mappings and do not authorize silent substitution of newer or homologous assemblies in other source resolvers.

## Outputs, repeatability and documentation

Expected outputs include full nucleotide FASTAs, protein-to-contig mappings, original hit rows with source information, unresolved-accession reports, and requested/found counts. A one-protein-to-many-contig mapping expands the relation table while avoiding duplicate FASTA records. Release, source URLs, checksums, coordinates and record kind accompany the result when available.

An audit covered 44 original Python modules/entrypoints. Job inputs, accession/run IDs, cache/output paths, credential-file paths and machine-specific paths are explicit CLI parameters. Generic runtime defaults and pinned source settings are external JSON configuration. This makes the procedures reusable for new protein searches without editing experiment-specific values inside script code.

Separate installed skills and mirrored repository memos document each database's procedures, cache structure, successes, failures and unfinished work. Historical notes are retained with dates so that a downloaded file, a pending restoration request or an existing wrapper script is never mistaken for complete retrieval support.

# Scope and interpretation

This report covers retrieval of **complete nucleotide contigs containing DeepClust protein hits**, rather than CDS-only sequences. It describes the investigation recorded in this session and the per-database procedure memos. It is not an exhaustive audit of every record in every public database.

The example search contains 174,305 unique member proteins across 174,543 expanded hit rows. Those members come from 670 original search subjects. Counts below refer to that expanded example, unless explicitly described as release-wide. Downloaded files, mapped proteins and unique contigs are different counts.

**Principal distinction:** a missing nucleotide result can mean (1) the protein was assembled directly at protein level; (2) its original assembly is unavailable; (3) a mapping is missing; (4) acquisition or implementation is incomplete; or (5) only a viral region or original read is provided. These cases must not be reported as equivalent.

Revision 5 records live local receipts at **2026-11-06 21:02 EST**, preserves the project overview, and retains only three suppressed-NR examples. NR is complete. MGnify metadata acquisition and occurrence mapping are complete; contig retrieval continues with four parallel workers. IMG browser authentication was validated, but its bulk Workspace FASTA worker failed on a missing server dependency. The user therefore selected full-project downloads and persistent indexing. No credentials are included.

IMG remains the largest coverage gap. The expanded request contains **109,599 proteins**. Earlier preparation identified **7,973 proteins needing project/taxon mapping**, while 99,247 uncached IDs could be taxon-qualified or prepared for Workspace import. Preparation is not evidence of current sequence availability. The existing download plan covers **113 original-hit labels, with files selected for 98 project keys**; it is not yet a complete plan for all expanded members.

# Protein ID to full contig: comparison of NR, IMG and MGnify

All three workflows preserve the original protein accession and supplied amino-acid sequence. The goal is to resolve official source relationships, not to identify a similar protein in a newer assembly. A coding interval is used as evidence of location; the exported nucleotide record is the complete parent contig.

| Property | NCBI NR | JGI IMG/M | MGnify |
|:--|:--|:--|:--|
| Starting identity | Versioned protein accession; WP accessions can have many genomic occurrences | Native gene ID, often qualified by IMG taxon and analysis project | MGYP protein accession plus release-specific occurrence metadata |
| Official location relation | Internal NucWPLinks or public coded_by, IPG and ELink | GFF gene/protein attributes link to the scaffold in the GFF seqid column | Occurrence links protein to assembly, contig name, coordinates and pipeline version |
| Sequence retrieval | Fetch the same full nucleotide accession/version internally, then publicly if needed | Download project bundle or annotation/assembly pair; extract the full indexed scaffold | Pipeline 5.0: individual contig endpoint. Pipeline 4.1: full processed assembly, then local extraction |
| Main obstacle observed | Public suppression can hide historical links; internal retained relationships recovered them here | Missing project aliases, tape/file discovery, unavailable gene-level bulk mapping, and a broken server export worker | Huge metadata release, historical-release gaps, API latency and first-time assembly transfers |
| Persistent index | Protein/nucleotide relationship evidence and versioned full-record cache | Project aliases; gene-to-contig table; immutable source files; full FASTA byte offsets | Protein occurrence SQLite database and per-assembly FASTA byte indexes |
| Current evidence | 1,617 proteins; 2,556 full records; complete for this input | 7 source files / 14.46 GB re-downloaded; 2 full-project indexes complete | 1,091 proteins; 1,171 full contigs; acquisition still running |

**Why NR was easier in this environment:** its exact protein-to-nucleotide relationships could be queried in batches through internal NIH/NCBI services, and sequence retrieval was independent of mapping. This recovered retained historical WP links that the public interface did not expose. That success does not guarantee equivalent coverage from public-only access, or nucleotide parents for every accession family in NR.

**Why IMG and MGnify require more work:** identifying a protein is insufficient unless the correct project/assembly and its original contig identifiers are also resolved. A project catalogue is not a gene-to-contig catalogue. Downloading a protein FASTA, or having all cluster proteins locally, does not supply their nucleotide locations. Complete project caching makes subsequent queries efficient only after the first transfer and index build.

# Successful retrievals and reusable procedures

The following are verified source-specific successes. Counts must not be summed as mutually distinct nucleotide sequences; sources can overlap, and some GOS records are reads rather than assembled contigs.

| Source | Verified achievement | Scope or limitation |
|:--|:--|:--|
| JGI IMG | Prior published hit export: 2,379 proteins on 2,285 contigs; targeted tests also validated | Full-project acquisition resumed; gene/contig indexing underway; hit recovery must be refreshed separately |
| AGNOSTOS | All 4,923 proteins mapped to original source identifiers; nucleotides recovered for 3,231 | Record kinds include original Sanger reads for GOS |
| Metaclust | 1,720 of 2,318 proteins retrieved; 1,678 distinct nucleotide records | Remaining tasks: 580 assembly mappings, 17 source mappings, 1 error |
| MGnify | 1,091 proteins retrieved; 1,171 full contigs | Complete release scan mapped 41,343/49,225 proteins; sequence retrieval continues |
| NR | All 1,617 proteins retrieved, yielding 2,556 unique complete nucleotide records | Complete for this input; includes all 30 suppressed public-only failures |
| MGV | 2,356 proteins mapped to 1,620 full viral catalogue records | Viral record may exclude original host flanks |
| GPD | 2,283 proteins mapped to 1,587 full viral catalogue records | Catalogue record is not automatically a full host scaffold |
| IMG/VR | All three selected metadata files acquired and validated, about 5.74 GB | Metadata readiness is not nucleotide retrieval |
| MetaEuk | All 29 requested proteins retrieved on 26 full original Tara contigs | Complete for this input and tested release |
| SRC / MERC | One candidate-contig test completed for each source; run-specific BLAST databases cached | Both best matches were partial rather than exact full-length mappings |

Infrastructure successes include a checksum-addressed selected-scaffold IMG cache, official Workspace batch preparation/export ingestion, historical restoration request tracking; exact full-contig extraction instead of CDS-only output; preservation of original BLAST rows and amino-acid sequences; a complete indexed OM-RGC crosswalk; exact MGV protein membership indexing; and resumable MGnify range downloads with validated source identity. These capabilities are reusable across future searches rather than being tied to the example protein set.

# SRC and MERC: proteins assembled without a supplied nucleotide parent

The official Plass documentation states that SRC was assembled from 640 soil metagenome samples and MERC from Tara Oceans metatranscriptomes. Both were reduced at 90% identity and 90% coverage. Protein FASTA headers contain SRA identifiers. These are protein-level assemblies: the run identifier does not identify an original assembled nucleotide contig, and a numeric protein suffix must not be treated as a LOGAN contig identifier.

## SRC — Soil Reference Catalog

- Requested: **1,936 proteins from 238 SRA runs**.
- LOGAN availability checks: 205 runs have contigs and unitigs; 29 have unitigs only; 4 have neither. At least one assembly object is available for 234 runs, covering 1,926 requested proteins.
- Missing runs in that check: SRR4028118 (1 protein), SRR4029077 (6), SRR4029078 (1), SRR4029079 (2).
- Protein-to-specific-LOGAN-record mapping requires alignment; run presence alone does not establish it.

An explicitly authorized one-protein test used **SRC_SRR5574344_996606**, 578 amino acids, against same-run LOGAN contigs. It finished in **80.92 seconds**. The best candidate was **SRR5574344_23191**, a full **1,880-nt contig**, with **97.826% identity** across a 414-column alignment covering residues 165–578 (**72%** of the protein). The nucleotide alignment is on the reverse strand, coordinates 1606 to 368. There were 95 significant HSPs on 95 contigs; the highest single-HSP query coverage was 72%. No exact full-length protein match was found.

Timing: acquisition 3.82 s, source hashing 1.04 s, database build 52.85 s, validation/publication 20.35 s, TBLASTN 2.49 s, extraction/reporting 0.34 s. This is a candidate from an independent same-run assembly, not proof of an original SRC nucleotide parent.

## MERC — Marine Eukaryotic Reference Catalog

- Requested: **14 proteins from 10 SRA runs**.
- All 10 runs have LOGAN objects: 9 have contigs and unitigs; ERR1711965 has unitigs only.
- The one-protein test used **MERC_ERR1712091_495698**, 108 amino acids.
- Best candidate: **ERR1712091_314941**, a full **985-nt contig**, with **97.170% identity** over 106 of 108 query residues (**98% coverage**). Coordinates 338 to 21, reverse strand.
- Two candidate contigs were recovered. The best match is not an exact full-length match.
- Initial preparation and search took approximately 187 seconds. A repeated cached execution took approximately 4.94 seconds including command startup.

MERC derives from RNA sequencing. Recovering a corresponding transcript assembly does not by itself recover genomic flanking DNA.

## Reusable LOGAN procedure and limits

The shared script `merc_logan_tblastn.py` now accepts either SRC or MERC protein IDs, one protein per invocation. It parses the source run, reuses a validated run-specific BLAST database, or streams the downloaded compressed assembly into `makeblastdb`. After full validation, owned temporary compressed input is deleted; no complete decompressed FASTA is retained. Matching **full contigs** are extracted using `blastdbcmd`.

Cache: `/netmnt/vast01/cbb01/tolstoy/LOGAN_cache/blast/<SRA>/`.

Inputs, protein ID, cache/output paths and machine-specific paths are explicit parameters. Runtime defaults and pinned source settings reside in external JSON configuration. Only one real SRC and one real MERC run were tested; these results do not establish batch success for all runs. Unitig-only runs need a separately verified unitig retrieval/search path.

# AGNOSTOS: mappings exist, but some original sources are inaccessible

All **4,923 requested proteins** mapped through the original source metadata. The recorded pass recovered nucleotide records for 3,231 proteins; 1,657 needed verified source assemblies, and 35 had no matching contig in the inspected source files. Mapping metadata contain identifiers, not the full nucleotide sequences.

- **Tara:** exact original gene-to-contig-to-sample mappings and sample assembly TSV files provide a working route. Return the complete `ContigID` sequence. The provider's published MD5 applies to the uncompressed assembly table.
- **HMP:** original S3 access returned `AllAccessDisabled`. A newer ENA assembly for a tested sample had incompatible NODE identifiers. It is not an exact replacement for the original assembly.
- **HMP discovery evidence:** original metadata were recovered for 385 requested samples. The assembly manifest contains 627 candidates totaling roughly 25.8 GB; another manifest lists 1,706 assembly/annotation products. These are file-discovery records, not downloaded assemblies or an old-to-new crosswalk. Original DRS access remains unresolved. SOAPdenovo and IDBA-UD assembly products must remain distinct.
- **OSD and Malaspina:** original assembly source locations remain unresolved.
- **GOS:** the verified original resource contains Sanger reads. Return them as full original reads, not assembled contigs. A separate assembly exists, but no verified original read-to-scaffold layout was found. Some per-sample exports had malformed concatenated headers and were rejected.
- **Genome-derived sources:** use the exact versioned assembly or matching historical GTDB UBA bundle and retain genome identity alongside short scaffold names.

Required next work is recovery of the exact original HMP/OSD/Malaspina files or an official identifier crosswalk. Sequence remapping to newer assemblies was rejected by the user; it must not be used as an automatic fallback.

Cache: `/netmnt/vast01/cbb01/tolstoy/AGNOSTOS_cache/`.

# Metaclust: several identifier systems, several retrieval routes

The 2,318 requested proteins comprise 1,067 embedded nucleotide accession cases, 588 legacy JGI cases, 530 OM-RGC cases, 112 UniParc cases and 21 other source IDs.

- **Direct nucleotide accessions:** retrieve complete versioned records. Arbitrary numeric identifiers and UniParc UPI IDs must not be sent to nuccore as nucleotide accessions.
- **UniParc:** retrieve official cross-references, validate the supplied amino-acid sequence, then follow GenBank `coded_by`, IPG, or verified BV-BRC mappings. The recorded passes resolved 70 proteins through GenBank/IPG and 25 more through BV-BRC, leaving 17 UPI cases unresolved. Some archived accessions have no current mapping.
- **Legacy JGI:** exact original assembly filenames matter. The audit found 175 unambiguous files across 178 projects, totaling about 121.05 GB. Many required tape restoration. One old portal redirected to the wrong project; an exact filename search recovered the correct source for 198 proteins. Another source has two different-content files with the same original filename and remains ambiguous.
- **OM-RGC/Tara:** the original 8.346-GB crosswalk was acquired and indexed with 40,154,822 exact ID links. Join OM-RGC to original Tara GeneID, then to the exact full contig in the sample assembly table. The gene nucleotide column is not a full-contig substitute. Not every requested ID was resolved by the initial mapping pass.

Current task state confirms1,720 retrieved proteins and 1,678 nucleotide records. Remaining categories are 580 needing assembly/contig mapping,17 needing verified source mapping, and 1 error; these are workflow statuses, not proof that source DNA does not exist. Whole-project JGI acquisition is authorized again under the shared persistent-cache policy. Previously recovered JGI contigs remain preserved, including 206 Metaclust proteins retained during the earlier cleanup. The Metaclust JGI bridge has its own source-file plan and request ledger; do not report it as resumed or cached merely because the main IMG queue is active. Other unresolved work concerns ambiguous original sources or archived official links. Metaclust may lead to genomic DNA or transcripts; preserve record kind.

Cache: `/netmnt/vast01/cbb01/tolstoy/Metaclust_cache/`. Selected JGI scaffolds reuse the compact shared IMG cache; already cached Tara metadata/assets are reused across sources. Historical whole-project JGI file inventories are provenance records, not current downloads.

# MGnify: complete occurrence mapping, slow nucleotide acquisition

At **2026-11-06 21:02 EST**, the run has **1,091 retrieved proteins and 1,171 full contigs**, out of 49,225 requested proteins. The original 36-protein / 37-contig result was an early API checkpoint, not a catalogue limit.

## Mapping is complete; sequence retrieval is separate

The **2026_07 occurrence Parquet, 546,647,111,537 bytes**, finished downloading at 19:26 EST. All 69,564 row groups were scanned. The completed release scan found **41,343 requested proteins** and did not find **7,882**. These are results against the completed selected release, not evidence that those proteins never had source DNA. DeepClust's inputs were collected in 2022, whereas this metadata release is from 2026. Historical-release or source-record differences must remain explicit.

The reusable mapping is MGYP protein -> official occurrence -> study and assembly accession -> exact contig name, full contig length, gene coordinates, strand and pipeline version. One protein may have several occurrences; one contig may contain several requested proteins. Metadata rows and unique proteins/contigs are different units.

## Why pipeline version changes the acquisition unit

The version comes from the Parquet `pipeline_version` column and is checked against the analysis API's `attributes["pipeline-version"]`. It is not inferred from an accession or collection date. For example, MGYA00241967 is 4.1; ERZ773202 has both a 5.0 analysis (MGYA00580998) and an older 4.1 analysis (MGYA00511079). The resolver selects the analysis matching the occurrence version. Floating-point metadata values such as 4.099999904632568 represent 4.1.

- **5.0:** use the analysis-specific full-contig endpoint and validate the exact contig ID, full length and coordinate bounds.
- **4.1:** the current implemented route obtains the analysis's complete processed-contig FASTA, decompresses it, builds a byte-offset index, then extracts the required full contig. This is a metagenome assembly, not necessarily a complete organism genome. The full assembly and index are cached once for reuse.

The complete mapping contains **17,558 occurrences from 5,579 distinct 4.1 assemblies**, and **38,748 occurrences from 8,167 distinct 5.0 assemblies**. These assembly counts describe mapped occurrences; they are not counts of downloaded files or an assertion that every assembly must be fetched in full.

## Measured results and operational bottleneck

The version breakdown at 20:57 EST was **475 proteins / 510 contigs through 4.1**, and **630 proteins / 656 contigs through 5.0**. Eighteen proteins occurred in both groups, yielding 1,087 unique successfully retrieved proteins at that checkpoint. Those counts are not per-version speed benchmarks.

Initially, one serial worker allowed a first-time 4.1 assembly transfer to block all later proteins. Four parallel retrievals were enabled at 20:50 EST. Each thread uses its own HTTP session; host pacing and download locks are retained; decompression/index construction is locked so the same assembly cannot be built twice concurrently. SQLite task updates and output publication stay in the main thread. Concurrency, shared index reuse, exact multi-occurrence mapping and failure preservation passed focused tests. Speed improvement remains dependent on source latency and assembly reuse, and is not a fixed promised multiplier.

First retrieval from an uncached 4.1 assembly is generally more expensive than fetching one 5.0 contig. A cached 4.1 contig can subsequently be faster than a remote 5.0 request. Large source files are a deliberate reusable asset here; the 546.6 GB Parquet itself contains mappings, not nucleotide sequences. Completed metadata, assembly bytes, retrieved proteins and retrieved contigs must be reported separately.

Cache: `/netmnt/vast01/cbb01/tolstoy/MGnify_cache`. `occurrences.2026_07.sqlite` holds requested occurrence mappings; cached processed assemblies and their byte-offset indexes serve later BLAST searches. Missing release entries, unavailable processed assemblies, HTTP failures, version conflicts and sequence validation failures require distinct outcomes.

# IMG and IMG/VR: project discovery, bulk export failure and persistent caching

## IMG/M: identifiers and the mapping that must be recovered

IMG retrieval starts from the native gene ID. Metagenome identifiers normally also require the **IMG taxon ID** and an unambiguous source project. A GOLD analysis label (`Ga...`), IMG taxon (`330...`), JGI analysis project and Data Portal file ID are different identifiers. A gene suffix must not be truncated or guessed to manufacture a scaffold ID.

The authoritative local relationship comes from GFF: gene/protein attributes such as ID, protein_id and locus_tag identify the gene; the GFF seqid field identifies its source scaffold. Exact scaffold headers then locate the complete nucleotide record in the project's genomic FASTA. The online Gene Detail page also supplied verified Scaffold Source links in targeted tests. Gene DNA/CDS-window exports are not full contigs.

## What the Data Portal Elasticsearch index contains

JGI Data Portal searches **file descriptors**, not GFF/FASTA contents. A file document includes its file ID, name, size, checksum, readiness, IMG taxon and analysis-project metadata. API results group files under `organisms[]`, often using JGI analysis-project groups. Search may return other files from the same group, so project/version and file-role matching must still be verified locally.

This index is useful for identifying exact project bundles or GFF/nucleotide files, estimating transfer size, and finding whether each file is on disk or tape. It does not supply a universal protein-to-scaffold lookup. Project/GOLD metadata and file inventory alone do not replace the gene-level GFF index. Dataset pagination, exact taxon/project filters and result limits must be handled before interpreting a missing file as absent.

## Targeted exports: what worked and why it did not scale

Authenticated IMG/MER browser access was successfully validated. Eight of ten one-by-one test proteins yielded eight full contigs in about six minutes. The other two had a network error and a scaffold-not-in-cart result; neither establishes biological absence. Two earlier targeted tests also succeeded. These tests supersede the earlier statement that browser access was unvalidated.

The immediate Scaffold Cart FASTA endpoint explicitly limits requests to **10 scaffolds**. A 10-scaffold test yielded 90,530 nt in 9.16 seconds on retry. A 25-scaffold list succeeded as 10+10+5 requests in 45.33 seconds, yielding 102,031 nt; all sequences matched retained original-bundle contigs, ignoring letter case. The user rejected this speed for the full request. The 10-scaffold immediate-export limit is distinct from the cart capacity of 25,000 IDs.

Direct Workspace import was much faster: the 340-ID preview took 0.53 seconds and the import commit 0.90 seconds. A named 340-scaffold background FASTA export was registered in 4.72 seconds. However, the job then failed **inside JGI's background worker**, before producing sequences:

```text
Can't locate Bio/Perl.pm in @INC
SequenceExportUtil.pm line 10
scaffold-fasta-export.pl line 129
```

This is a missing BioPerl dependency in the provider's export environment, not an expired token, a missing local Python package, or proof that the scaffolds do not exist. The error must be reported accurately; repeated submissions cannot repair the provider's installation. Job evidence is retained under `reports/img_workspace_340_export_20261106/` in the project workspace. No support email was sent automatically.

## Current acquisition decision and index design

The user explicitly returned to **full project bundle/annotation-and-assembly downloads**, requested re-download of available data deleted earlier, and required persistent cache indexes for future searches. The earlier scaffold-only/deletion policy is superseded. No recurring deletion of full cached source files is planned.

The resumed IMG plan selects **183 source files for 98 project keys** across 113 original-hit labels, totaling **276,684,098,666 source bytes**. It includes complete bundles and standalone annotation/assembly pairs, depending on file availability. All seven registered restoration requests are ready at this snapshot; file download and unpacking still take time. The existing queue remains smaller in scope than the full expanded protein request and must not be presented as complete coverage of all expanded members.

At **2026-11-06 21:02 EST**, **7 source files / 14.46 GB** are cached and verified, **2 full-project indexes** are complete, and **176 files** are ready to download. Source-file bytes exclude extra space for unpacked files and indexes. Original file sizes/checksums and immutable cached-object hashes are validated. HTTP 408/429/5xx and network failures remain in a retry queue; partial source files and existing restoration request IDs are preserved.

The persistent cache at `/netmnt/vast01/gp/home/tolstoy/IMG_cache` retains project aliases, file manifests and source versions; complete genomic FASTA/GFF objects; gene-to-contig relationships; and FASTA byte-offset/length indexes. After a project's complete index is published, future protein IDs from that project can be mapped and the full parent contig extracted locally. Download completion, index completion and successful extraction of the current hit list are separate checkpoints. Earlier published hit recovery (2,379 proteins on 2,285 contigs) is retained as a historical verified baseline until the complete expanded input is re-extracted and deduplicated against the rebuilt cache.

## Remaining coverage and authentication issues

The expanded input has 109,599 IMG proteins. The earlier preparation left **7,973 without unambiguous project/taxon mapping**. A separate task queue contains pending genes across roughly 5,962 taxon IDs; the initial 98-project file plan is therefore not sufficient for every expanded member. Continue official project reconciliation and file inventory beyond the original-subject audit, keeping historical-release mismatches explicit. A cached project alias or an imported gene list does not prove that the corresponding original assembly version is available.

JGI Data Portal restoration/download uses its protected session token; IMG browser sessions use separate cookies. Both were validated during this investigation. Neither credential is embedded in scripts or reports. Workers reload the token file and wait for renewed authorization when it expires. A provider network failure or expired credential must not be classified as a missing nucleotide parent.

## IMG/VR

All three selected metadata files (about 5.74 GB) were downloaded and validated. An initial single-file GET returned HTTP 404 despite valid authentication; the grouped POST download route worked. Therefore that 404 did not establish file absence.

The separate protein FASTA (about 31.48 GB) and nucleotide FASTA (about 48.32 GB) were not acquired. A complete protein-membership and nucleotide resolver is not yet implemented. Sequence metadata provide Taxon_oid, Scaffold_oid and coordinates. A `whole` record represents the entire scaffold; a provirus record may contain only the viral region, requiring the original IMG full scaffold for host flanks. Use the targeted scaffold route; do not automatically acquire a complete project assembly.

The current expanded input had **no explicitly identified IMG/VR-prefixed members**. GPD IDs containing `uvig` were previously liable to confusion and are not IMG/VR hits. Overlap with IMG is possible but requires an official crosswalk.

Cache: `/netmnt/vast01/cbb01/tolstoy/IMG_VR_cache/`.

# NR: complete retrieval with internal/public fallbacks

Requested: **1,617 proteins**. The original worker retrieved 1,103 proteins and stopped at 514 WP accessions lacking coded_by. A missing coded_by field was a limitation of that implementation, not proof that nucleotides were absent.

## Completed public-interface investigation

All 514 exact protein accession/versions and their amino-acid sequences were validated. Batch IPG followed by single-accession IPG and direct ELink established official nucleotide mappings for **484 proteins**, leading to **1,324 distinct nucleotide accessions**. All those nucleotide records were verified: 1,250 through metadata and 74 through complete-FASTA fallback where ESummary did not index a retrievable WGS record.

Single-accession IPG can return INSDC protein rows from the requested identical-protein group without retaining a row named after the historical WP accession. Exact WP-row filtering alone therefore misses valid official links. N/A entries are not nucleotide accessions. Transport/schema failures are reported separately from completed negative lookups.

For the other **30 proteins**, public IPG and direct ELink returned no nucleotide location. NCBI marked all 30 suppressed because they were no longer annotated on any genome. Their protein sequences remained available and matched DeepClust. This was a public-interface-only failure, not evidence that historical nucleotide relationships had been erased.

## Successful internal database and sequence-service route

The user's legacy scripts in `/netmnt/vast01/gp/home/tolstoy/universum/interface/` supplied a working direct access method. Read-only SQL access to **ID_INTERNAL_16K / IdMain** resolved exact protein versions through SeqId and GI to **EntrezControl..NucWPLinks**, then to the linked nucleotide GI, primary accession/version, length, BioSample and relationship update date.

The internal table retained **33 relationships for all 30 suppressed proteins**, leading to **32 distinct complete nucleotide records**. All 30 proteins were successfully recovered. Relationship states 0 and 2 were preserved as raw evidence; the procedure does not discard retained links merely because current public annotation is absent or assume undocumented state semantics.

Complete nucleotide retrieval used **idfetch/seqfetch with ID2_INTERNAL**, with explicit accession/version, FASTA format and single-Bioseq output. Every retrieved record matched the mapped nucleotide accession/version and complete length. The first verified example was WP_147321864.1 → NZ_QTVC01000006.1, a **200,360-nt full contig**.

An older pubseqos configuration failed to connect to its configured PUBSEQ_OS service and was stopped after a bounded probe. A separate minimal ID2 configuration worked. No personal passwords or configuration secrets are included here.

## Completed result and preferred fallback order

**All 1,617 requested NR proteins are now retrieved, yielding 2,556 unique complete nucleotide records.** This includes all 30 suppressed proteins and all 484 previously pending mapped proteins. The final state is complete, not merely mapping-ready. The remaining 484 batch completed on 6November at 17:56 EST; its internal pass retrieved1,612 unique full records across 1,785 relationships. These batch counts overlap other retrieved records and must not be added to the global2,556 total.

The implemented order is **internal mapping → public mapping if needed → internal full-record retrieval → public nuccore retrieval if the internal fetch fails**. Existing versioned cache entries are checked first. The public mapper retains coded_by, single-accession IPG and ELink logic. The real final484 batch succeeded internally, so fallback paths are tested behavior rather than a claim that public methods were needed for those records.

The reusable script is `scripts/deepclust/nr_internal_id.py`. Inputs, accession list, connection-script path, SQL client, sequence fetcher/config, shared cache, public request cache and output paths are explicit. Server/database/user and generic timeouts/concurrency are external settings. The legacy script is parsed only for connection information; it is never executed. SQL is read-only. Credentials are never included in reports or copied into memos.

Persistent sequence cache: `/netmnt/vast01/cbb01/tolstoy/NCBI_ID_cache/nucleotides/`. Versioned full FASTAs have checksum/length receipts and per-record locks. Exact accession versions, nucleotide alphabet and full-record lengths are checked. Raw mapping evidence and retrieval-method provenance distinguish internal, public and cache-reuse paths. Cache corruption is reported, not silently treated as a network miss.

Per-search outputs preserve all original search fields and protein sequences. The final `nr/hits_with_nucleotides.tsv` contains **2,923 mapping rows from 1,619 original hit rows**, reflecting supported one-to-many nucleotide links. Missing records in future runs carry explicit reasons. Transport/parse failures must not be called biological absence; partial retrieval retains successful records.

The suppressed-record investigation remains under `nr/id_database_20261106/`; final completion evidence is under `nr/internal_public_fallback_20261106/`. Focused regressions cover public mapping/reason behavior, exact versions/AA validation, retained historical link states, full-record length checks, cache reuse/integrity and internal/public fallback order. Some unrelated PDB/Swiss-Prot/patent protein-only records can lack coding-region links, but none of the 30 tested suppressed WP accessions was irrecoverable through the internal route.

# Sources with incomplete investigation or a different nucleotide scope

## TOPAZ

Update 2026-11-07: both requested TOPAZ proteins were resolved through the original public OSF data. Exact gene IDs occur in the original annotation of TOPAZ_IOD3_E010, and both amino-acid sequences match the source FAA records. The corresponding full contigs are 7,854 nt and 3,688 nt. Original FNA/FAA files, annotations, identifiers and validation receipts are cached in TOPAZ_cache. Public access and these two exact mappings are verified; a general resolver for arbitrary future TOPAZ accessions remains to be implemented.

## NOVH3AHU and NOV2M07A

Update 2026-11-07: one of two NOVH3AHU proteins is resolved. The original UHGG v1.0 embedded GFF maps GUT_GENOME254156_00140 to GUT_GENOME254156_1, a full 153,351-nt contig, and its annotated CDS translates exactly to the input protein. The other hit belongs to GMGB genome GMBC10.039_862; its full genome and exact protein are accessible, but a verified parent-contig identifier is still missing. The NovelFams context API returns coordinates but omits contig names. NOV2M07A has one requested protein, whose GEM source mapping remains unresolved. These are provenance gaps, not demonstrated nucleotide absence.

## MGV and GPD

MGV: 2,356 requested proteins mapped to 1,620 catalogue records. Its prepared release has an exact membership index covering 11,837,198 proteins and 189,680 viral records.

GPD: 2,283 requested proteins yielded 1,587 full catalogue nucleotide records. The current GPD adapter does not yet have an independently validated all-protein membership index or dedicated global cache.

Both provide viral nucleotide records. A full viral record is not necessarily the full original host scaffold. MGV explicitly removes prophage host flanks; recovering those requires the original assembly and verified scaffold coordinates. Report this scope limitation instead of calling a viral region a complete bacterial contig.

## MetaEuk and Tara coverage

All **29 requested MetaEuk proteins were retrieved on 26 full original Tara contigs**. The source pass completed at 14:56 EST on 6 November, and current task state confirms completion. The publisher supplies the original 2019_11 Tara eukaryotic target contigs longer than 5 kb in a 3.54-GB compressed file. The exact-ID extraction procedure is validated for this input/release. Protein IDs can contain a reference-protein run accession as well as the actual target-contig run accession, so parsing the first ERR/SRR token is unsafe.

DeepClust lists no separate complete Tara input. Tara-derived proteins enter through MetaEuk, SMAGs and other contributing collections, including verified OM-RGC routes. This establishes representation, not exhaustive coverage of all Tara catalogues or releases. Completeness requires a defined Tara release and an inventory comparison against DeepClust members.

# Operational rules and prioritized remaining work

1. **IMG:** finish resumed source-file acquisition and complete project indexes; re-extract the expanded hit list from cache. Keep full project data persistently. Extend project/file discovery beyond the original-subject plan and resolve the 7,973 unassigned project/taxon cases.
2. **IMG bulk interface:** retain the missing-BioPerl export failure as provider-side evidence. Do not treat 25,000 cart capacity as an export limit or revive the rejected 10-scaffold workflow as the production strategy.
3. **MGnify:** continue four-way retrieval with the completed occurrence index, correct pipeline-version selection, full-contig validation and shared assembly reuse. Keep the 7,882 release-missing proteins distinct from transfer errors and from proteins not yet processed by the worker.
4. **NR:** complete for the tested input. Preserve the internal mapping -> public mapping fallback -> internal sequence -> public sequence fallback procedure and versioned cache. Public-only recoverability is not identical to the verified internal result.
5. **Other sources:** continue original-source reconciliation for AGNOSTOS and Metaclust, and complete IMG/VR/TOPAZ/NovelFams resolver work. SRC/MERC same-run LOGAN matches remain partial candidates, not official recovered parent relationships.
6. Preserve every original BLAST field, supplied amino-acid sequence, duplicate input row and supported one-to-many link. Deduplicate nucleotide FASTA records while reporting proteins, relationships, contigs, source files and project indexes separately. Never silently replace a missing original with a homologous or newer assembly, CDS-only sequence or backtranslation.

# Three examples of suppressed proteins recovered internally

All **30 suppressed proteins** were recovered through the internal ID/ID2 route, yielding **32 distinct full nucleotide records**. Three representative examples are shown below; the complete mapping remains in the machine-readable retrieval files.

| Protein accession | Recovered full nucleotide record | Complete length, nt |
|:--|:--|:--|
| WP_147321864.1 | NZ_QTVC01000006.1 | 200,360 |
| WP_152966734.1 | NZ_LGUF01000007.1 | 5,539,694 |
| WP_235702030.1 | NZ_JAGIVO010000061.1 | 2,306 |

Suppression refers to current protein annotation. The internal database retained the relationships needed to recover these complete nucleotide records.

# References and durable records

- DeepClust paper, Methods and source list: <https://www.nature.com/articles/s41592-026-03030-z>
- Plass catalogue description: <https://github.com/soedinglab/plass/blob/master/README.md>
- Protein-level assembly paper: <https://www.nature.com/articles/s41592-019-0437-4>
- NCBI IPG scope and nucleotide mappings: <https://www.ncbi.nlm.nih.gov/ipg/docs/about/>
- MetaEuk original resources: <https://wwwuser.gwdguser.de/~compbiol/metaeuk/>
- Tara dataset inventory: <https://www.tara-oceans-science.org/dataset-table/>
- MGnify contig retrieval documentation: <https://docs.mgnify.org/src/docs/mgnify-proteins-contig-sequences.html>
- MGV release: <https://portal.nersc.gov/MGV/MGV_v1.0_2021_07_08/>

- IMG Workspace gene-to-scaffold interface: <https://img.jgi.doe.gov/docs/IMGWorkspaceUserGuide.pdf>
- IMG full-scaffold FASTA/GFF exports: <https://img.jgi.doe.gov/docs/Saving%20Sharing%20and%20Analyzing%20User%20Defined%20Bins.pdf>
- IMG identifier import formats: <https://img.jgi.doe.gov/docs/faq/>
- IMG dataset downloads versus selected sequences: <https://sites.google.com/lbl.gov/imghelp/home/download>
- JGI ORCID/SSO login help: <https://sites.google.com/lbl.gov/jgisso/home>
- Chrome Developer Tools opening: <https://developer.chrome.com/docs/devtools/open>
- Chrome Network Copy as cURL: <https://developer.chrome.com/docs/devtools/network/reference/>

Local evidence: per-source `references/memo.md` files under `/home/tolstoy/.codex/skills/deepclust-*/`, mirrored under `/home/tolstoy/LOGAN.dir/skills/`; source capabilities and batch protocol under `deepclust-retrieval/references/`; current run outputs under `/netmnt/vast01/cbb01/tolstoy/deepclust/searches/XPO98011_shards_20261105_201248/nucleotide_by_db/`. The SRC test's `summary.json`, `hits.tsv`, `query.faa` and `best_contig.fna` preserve the measured result.


Current durable evidence includes the revision5 snapshot beside this PDF; per-source status.json; MGnify bulk_status.json and download journal; NR internal_public_fallback_20261106 receipts; IMG scaffold_retrieval_20261106/batch_prepare/status.json and validation.json; and IMG_cache/cleanup_full_assemblies_20261106/manifest.json plus validation.json. Skills/memos for IMG and Metaclust were synchronized after the cleanup. Historical full-file inventory receipts remain for provenance and must not be read as current cache availability.


Additional references for the NR/IMG/MGnify comparison:

- JGI Data Portal file-metadata search and grouping: <https://sites.google.com/lbl.gov/data-portal-help/home/faq>
- JGI file-search/restoration/download API: <https://sites.google.com/lbl.gov/data-portal-help/home/tips_tutorials/api-tutorial>
- IMG published metadata API scope: <https://sites.google.com/lbl.gov/imghelp/api>
- Local bulk-export failure: `reports/img_workspace_340_export_20261106/job_error.txt` and `job_status.json`.
- Resumed IMG acquisition: `IMG_cache/resume_full_projects_20261106/`; policy: `IMG_cache/acquisition_policy.json`.
- MGnify parallel handoff and version breakdown: `MGnify_cache/parallel_retrieval_handoff_20261106.json` and `retrieval_by_pipeline_20261106.json`.
