# Use case: finding long homologs from five divergent proteins

[Why long Asgard proteins are hard to recover from the SRA](asgard-long-protein-recovery.md) compares STAT, PebbleScout and sample metadata, with evidence from known genes and a plan for selecting independent samples.

## Recovering long proteins from fragmented LOGAN contigs

**A long gene can be present in the reads even when no LOGAN contig is long enough to encode it.** In [DRR915102](https://www.ncbi.nlm.nih.gov/sra/DRR915102) (MK-D3), the 2,090-aa protein [WP_147661429.1](https://www.ncbi.nlm.nih.gov/protein/WP_147661429.1) spans five LOGAN contigs. The longest is 4,476 bp. A screen requiring a predicted protein over 2,000 aa needs at least 6,003 bp on one contig. It discarded all five fragments before profile scoring.

**For paired Illumina runs, collect all protein predictions before searching.** Search one conserved-domain model against the complete set, retrieve each qualifying contig, and use the reads mapping to those contigs for assembly. The five full proteins serve as assembly bait. For long-read runs, evaluate LOGAN predictions directly and stop.

### Choosing a search method

1. **Keep short and partial predictions.** Stream the requested LOGAN release, run Prodigal in metagenomic mode and retain each prediction with its parent contig ID. A minimum contig or protein length would discard evidence at broken gene boundaries.
2. **Keep each run separate.** Check the SRA platform and layout. A shared BioSample does not make the sequencing runs interchangeable.
3. **Use the appropriate search and validation steps.** For [paired short reads](#short-read-runs), use PyHMMER for discovery and HHsearch for the final proteins. The [long-read screen](#long-read-runs) uses the LOGAN translations directly.

### Long-read runs

In the long-read workflow, score the LOGAN predictions with HHsearch and apply the [protein acceptance criteria](#protein-acceptance-criteria) directly. Retain the original contigs and report accepted and rejected proteins. **Stop here.** Skip raw-read download, read recruitment and reassembly, even when no protein qualifies.

#### SRR15988949 test

[SRR15988949](https://www.ncbi.nlm.nih.gov/sra/SRR15988949) is an Oxford Nanopore run associated with [MCF2141045.1](https://www.ncbi.nlm.nih.gov/protein/MCF2141045.1). **No LOGAN prediction met both criteria.** One protein passed the length requirement and a different protein passed the profile coverage requirement.

| LOGAN prediction | Length (aa) | Profile positions covered | Rejection reason |
|---|---:|---:|---|
| SRR15988949_23402_6 | 2,141 | 19/334 (5.69%) | Coverage below 50% |
| SRR15988949_16145_2 | 529 | 218/334 (65.27%) | Length ≤2,000 aa |

Prodigal processed all 8,588,429 LOGAN v1.2 contigs and returned 178,041 proteins, including 150,340 partial predictions. HHsearch reported 98,777 local alignments for 97,616 proteins. We retained all 73,275 distinct hit-bearing contigs. Alternative alignments count separately in the histograms. For classification we used the alignment covering the most profile positions for each protein.

The screen ended at the LOGAN contigs. We did not download or reassemble the Nanopore reads. Contig fragmentation can leave a gene unresolved, so this result cannot establish whether the full gene is present in the reads.

### Short-read runs

The [`reassemble` command](../scripts/deepclust/providers/logan/search_prodigal_profile.py) takes a paired Illumina run. Its [implementation](../scripts/deepclust/providers/logan/reassemble_profile.py) keeps the following steps separate.

1. **Build one protein database in memory.** Run Prodigal on batches of contigs. Collect all proteins from the run before searching. Keep the saved protein FASTA and the table linking each prediction to its contig, coordinates, strand and partial status.
2. **Search once with the domain.** Convert the five aligned domain segments in `seed.a3m` to Stockholm format, marking the same 334 match positions as the HHsearch profile. Pad insertions within their original intervals. Build the PyHMMER model using the reference annotation and search the complete protein database in a single pass with default acceleration filters. Verify that the search space equals the total prediction count. The [HMMER guide](https://gensoft.pasteur.fr/docs/hmmer/3.4/Userguide.pdf#page=103) describes this search direction.
3. **Select contigs by sequence E-value.** Save every reported PyHMMER prediction through E ≤ 10. Select a contig when at least one prediction has **sequence E ≤ 0.01**. This is the E-value for the whole predicted sequence, which can itself be a fragment. Use no additional bit score, probability, length or coverage threshold. Check selected predictions with HHsearch for comparison only. Retrieve the complete contig and original header once per ID from the same live LOGAN object, verifying the object ETag and both stream exit codes.
4. **Recruit reads from the full run.** Stream all spots from the verified SRA file with `fastq-dump`. Map paired reads with minimap2 using the short-read preset against the selected contigs. A read can map anywhere on the contig, including outside the domain. Keep both mates in their original orientation once per spot if either has a reported alignment, including secondary or supplementary placements. Check both process exit codes and the expected spot, read and base counts before assembly.
5. **Assemble with full-length baits.** Supply the recruited FASTQ pair to `saute_prot`, with the [five complete proteins](#assembly-inputs) as targets and genetic code 11. Retain the graph and all reported nucleotide paths.
6. **Validate each assembled protein.** Translate every path, check the reading frame and score the translated protein against the original HHsearch domain profile. Use the single alignment covering the most profile positions. Apply the [final acceptance criteria](#protein-acceptance-criteria) independently of the discovery E-value.

#### Why change the Illumina search?

On [SRR15988955](https://www.ncbi.nlm.nih.gov/sra/SRR15988955), Prodigal predicted 217,031 proteins from 274,974 LOGAN v1.2 contigs. Of those predictions, 169,261 were partial. The earlier approach compared every prediction separately to a one-profile HHsearch database. Even with 12 CPUs, the restarted search completed only about 27 predictions per second in its first 182 seconds. It was stopped before completion. The one-CPU PyHMMER benchmark searched the entire protein set in 0.71 seconds, or 1.74 seconds including model building and loading. Those times exclude prediction, read mapping and assembly.

**The E-values have different search spaces.** HHsearch tested individual predictions against one profile. PyHMMER tested the model against 217,031 predictions. Their scoring models also differ. In the first 7,540 predictions completed by HHsearch, 31 passed E ≤ 0.01 and none passed that threshold in the full-database PyHMMER search. The nine PyHMMER candidates came from elsewhere in the run. Direct HHsearch checks supported all nine at E ≤ 0.01. This verifies agreement on the selected candidates. It cannot tell us how many other fragments PyHMMER missed.

**Why use E ≤ 0.01 alone?** It is a working recruitment threshold for this run. PyHMMER reported 13 predictions, of which nine passed, each from a different contig. A bit-score minimum of 20 would have removed a 62-aa fragment with a bit score of 19.53, sequence E = 0.00583 and an HHsearch E-value of 1.4 × 10⁻⁶. The strongest PyHMMER hit was only 138 aa long. A strong local match can identify a contig without establishing the length of the full protein.

#### SRR15988955 results

[Why a domain profile missed most of a long gene in LOGAN](logan-domain-vs-full-protein.md) compares the nine selected contigs with the complete GenBank coding sequence and a separate SPAdes assembly from the same run.

**The search recovered nine domain-bearing contigs. Lowering SAUTE's minimum hit length recovered two exact pieces of [MCF2141045.1](https://www.ncbi.nlm.nih.gov/protein/MCF2141045.1).** Together they cover 702 of the 2,926 reference residues (24.0%). The full sequence remains unresolved in this experiment.

The clean repeat used a fresh LOGAN stream. All 217,031 protein sequences, 13 PyHMMER results and nine selected contigs matched the benchmark. The PyHMMER search itself took 0.66 seconds. The following table gives sequence scores and E-values from PyHMMER, aligned columns in its best domain, and the lowest-E-value HHsearch alignment for each prediction. Column counts refer to the 334-position domain.

| Prediction | aa | PyHMMER bits | E-value | Columns | HHsearch score | E-value | Columns |
|---|---:|---:|---:|---:|---:|---:|---:|
| `SRR15988955_53049_1` | 138 | 134.44 | 6.49e-38 | 104 | 214.77 | 1.1e-34 | 104 |
| `SRR15988955_52695_1` | 492 | 47.77 | 1.50e-11 | 48 | 97.95 | 3.9e-13 | 49 |
| `SRR15988955_117868_1` | 58 | 47.46 | 1.86e-11 | 48 | 84.73 | 8.6e-15 | 44 |
| `SRR15988955_66355_1` | 36 | 38.83 | 7.88e-9 | 36 | 82.07 | 1.5e-15 | 36 |
| `SRR15988955_71529_1` | 36 | 36.50 | 4.04e-8 | 36 | 77.60 | 1.2e-14 | 36 |
| `SRR15988955_78256_1` | 58 | 35.72 | 6.96e-8 | 48 | 65.33 | 3.7e-11 | 45 |
| `SRR15988955_8213_1` | 392 | 29.33 | 0.00000610 | 109 | 75.08 | 5.0e-10 | 129 |
| `SRR15988955_161993_1` | 94 | 27.47 | 0.0000224 | 41 | 43.29 | 0.0000018 | 39 |
| `SRR15988955_40046_1` | 62 | 19.53 | 0.00583 | 48 | 41.38 | 0.0000014 | 49 |

**Read recruitment.** Mapping the complete SRA Lite run to the nine contigs (4,629 nt total) took 910 seconds. Of 119,786,071 pairs, 1,209 were retained. Both mates mapped for 827 pairs and one mapped for 382. Both FASTQs have the same 1,209 distinct spot IDs.

**Default assembly.** SAUTE found 787 seed k-mers for MCF2141045.1 and zero for the other four targets. It completed with zero reported variants. Its cumulative extension counters showed 2,367 aligned nt and 2,443 total nt. These counters do not identify a single reconstructed sequence.

**Two different 50% rules matter here.** SAUTE 1.3.0 uses [default target coverage of 0.5](https://github.com/ncbi/SKESA/blob/skesa.2.4.0_saute.1.3.0_2/saute_prot.cpp#L97-L98). With no minimum-length override, the [protein-target calculation](https://github.com/ncbi/SKESA/blob/skesa.2.4.0_saute.1.3.0_2/guidedassembler.hpp#L1015) requires 3 × 2,926 × 0.5 = **4,389 nt** for this bait. The observed extension work fell short of that threshold. The later HHsearch classification tests **167 of 334 domain positions**. No sequence reached that step, so the accepted and rejected sets are both empty. The result cannot establish whether the original full protein exists in the source organism.

**Short-path test.** We repeated only assembly and classification with the same 1,209 pairs, five full baits, genetic code 11 and 12 CPUs. The sole change to SAUTE was `--min_hit_len 1`. The seed counts and cumulative extension counters stayed the same, but SAUTE now emitted three paths. Two translations matched the reference exactly at residues 1,805–2,429 and 2,723–2,799 (one-based, inclusive). The 293 residues between them and both ends remain unresolved. These matches support parts of the annotated sequence. They do not demonstrate continuity or expression of the full protein.

| Path | DNA (nt) | Longest uninterrupted translation (aa) | Exact reference interval | Aligned domain positions |
|---|---:|---:|---|---:|
| 1 | 1,875 | 625 | 1,805–2,429 | 49/334 |
| 2 | 231 | 77 | 2,723–2,799 | 37/334 |
| 3 | 261 | 40 | No full-path match | 6/334 |

All three paths were rejected. The third has stops at codons 41 and 60. The classifier preserves internal stops as `*`, reports the longest uninterrupted stretch in `length_aa`, and scores each stretch separately. Coordinates refer to the original translated path. An internal stop always triggers rejection, even if one stretch meets both size and coverage requirements.

[Run measurements and settings](../data/project-evidence.json) are under `SRR15988955_pyhmmer_saute`. [Explore the score and E-value distributions](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/SRR15988955_profile_hits.html).

#### Running the paired workflow

From the repository root, point `RUN_CONFIG` to the JSON file for one run.

```bash
python3 -B scripts/deepclust/providers/logan/search_prodigal_profile.py \
  reassemble --config "$RUN_CONFIG"
```

Use Python 3.11 with PyHMMER and Biopython. External programs are curl, zstd, Prodigal, HHsearch, SRA Toolkit, minimap2 and SAUTE. The command reads an existing local SRA file and streams LOGAN directly. Supply a fresh absolute output path for each run.

| Input group | Required configuration |
|---|---|
| Run and reads | `run`, `platform` (ILLUMINA), `layout` (PAIRED), `sra_path`, `sra_bytes`, `sra_md5`, `expected_spots`, `expected_bases` |
| LOGAN | `source_url`, `etag`, `curl`, `zstd`, `retries`, `download_timeout` |
| Gene prediction | `prodigal`, `prodigal_mode`, `batch_nt`, `prediction_workers` |
| Domain search | `domain_a3m`, `domain_a3m_sha256`, `profile_name`, `profile_columns`, `report_evalue`, `discovery_evalue` |
| HHsearch | `hhsearch`, `hhlib`, `database` (prefix), `database_sha256` (the `_hhm.ffdata` file), `hhsearch_options`, `hh_padding` |
| Mapping and assembly | `fastq` (fastq-dump), `minimap`, `mapper_preset`, `mapping_workers`, `saute`, `bait_fasta`, `bait_fasta_sha256`, `bait_count`, `genetic_code` |
| Output and validation | `output`, `workers`, `memory_bytes`, `final_length_gt`, `final_min_coverage` (percent) |

The optional JSON field `"saute_min_hit_len": 1` passes `--min_hit_len 1` to `saute_prot`. It takes a positive integer in nucleotides. SAUTE uses the smaller of this length and its target-coverage threshold. Omit the field to retain the default target-coverage behavior. A value of 1 allows short paths through this length check. Other assembly filters and the final protein requirements still apply.

Use `discovery.json` to check the database size and `profile_hits.tsv.gz` to inspect the sequence scores, best-domain coordinates and retention flag. `hhsearch_check.tsv` records the independent scoring pass. The FASTA of complete contigs is `hit_contigs.fna`. Check `mapping.json` before interpreting the recruited mates. `assembly.fna` and `assembly.faa` contain the paths and translations. `classification.tsv` links each variant to its source header and records all rejection reasons. `summary.json` records completion, including a distinct outcome if no pairs or no assembly paths were recovered.

### Protein acceptance criteria

Accept a protein if it is **longer than 2,000 aa** and covers **at least 50% of the profile**. For this 334-position profile, the minimum is 167 covered positions. Use these criteria only for final classification. Count aligned columns in one HHsearch alignment. Do not add alternative alignments together.

Keep every other evaluated protein in the rejected set. Retain its sequence and record its ID, length in amino acids, number of profile positions covered, total profile length, coverage percentage and every applicable rejection reason. If the search returns no profile hit, record zero covered positions and the reason “no profile hit.” If the protein also fails the length requirement, record both reasons.

| Protein length | Profile coverage | Set | Rejection reason |
|---|---|---|---|
| >2,000 aa | 167–334 of 334 | Accepted | — |
| ≤2,000 aa | 167–334 of 334 | Rejected | Length ≤2,000 aa |
| >2,000 aa | 1–166 of 334 | Rejected | Profile coverage below 50% |
| ≤2,000 aa | 1–166 of 334 | Rejected | Length ≤2,000 aa and profile coverage below 50% |
| Any length | No hit | Rejected | No profile hit, plus length ≤2,000 aa when applicable |

**[Explore the SRR15988955 score and E-value distributions](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/SRR15988955_profile_hits.html).** The controls recalculate counts of reported predictions and unique contigs at alternative thresholds. Changing the display leaves the read selection unchanged.

**What the MK-D3 example can test.** Only `DRR915102_1375` contains the known domain. The [earlier assembly test](#direct-read-reassembly-of-drr915102) recruited reads from five previously identified contigs. Whether reads recruited through profile hits alone recover the same full protein remains untested.

### Assembly inputs

The assembly bait file `queries.faa` contains [WP_147661429.1](https://www.ncbi.nlm.nih.gov/protein/WP_147661429.1) (2,090 aa), [RLI63054.1](https://www.ncbi.nlm.nih.gov/protein/RLI63054.1) (2,401 aa), [MHA1613029.1](https://www.ncbi.nlm.nih.gov/protein/MHA1613029.1) (2,386 aa), [MCF2141045.1](https://www.ncbi.nlm.nih.gov/protein/MCF2141045.1) (2,926 aa) and [MHA1747002.1](https://www.ncbi.nlm.nih.gov/protein/MHA1747002.1) (2,743 aa).

```bash
saute_prot --reads mates_1.fastq,mates_2.fastq --targets queries.faa \
  --genetic_code 11 --cores 4 --gfa assembly.gfa --all_variants assembly.fna
```

Different baits can guide assembly of the same locus. Count distinct nucleotide paths separately from the number of baits that produced them.

## Historical control using five known MK-D3 contigs

The earlier pilot used full-protein TBLASTN to identify candidate contigs. Its alignment counts and histograms describe that historical search. The current workflow starts with the domain profile.

### Pilot results from the five full-length queries

The LOGAN v1.2 pilot search of all 39,061 MK-D3 contigs (14,610,381 bases) recovered **53 TBLASTN alignments on 32 distinct contigs**. The search used SEG on, E < 10, the full run size for E-value calculation and no contig-length cutoff. All 53 alignment records reproduced the previous run. An alignment is one local match, often called an HSP. Multiple queries can hit the same contig.

| LOGAN contig | Full length (bp) | WP_147661429.1 residues | Strand | Bit score | E-value |
|---|---:|---:|:---:|---:|---:|
| DRR915102_323 | 4,476 | 1–502 | + | 887 | 0.0 |
| DRR915102_25016 | 208 | 494–562 | − | 137 | 1.09e−38 |
| DRR915102_5 | 2,745 | 553–1,450 | + | 1,509 | 0.0 |
| DRR915102_5707 | 248 | 1,466–1,539 | + | 145 | 3.62e−41 |
| DRR915102_1375 | 3,692 | 1,531–2,090 | − | 958 | 0.0 |

All five alignments have 100% amino-acid identity. Their union covers 2,075 of 2,090 residues. TBLASTN leaves residues 1,451–1,465 unaligned. A separate nucleotide comparison to the [MK-D3 chromosome](https://www.ncbi.nlm.nih.gov/nuccore/AP046306.2) confirms that the five fragments together cover the full 6,273-bp CDS, including the stop codon, with four exact 30-bp overlaps.

Only `DRR915102_1375` contains the conserved region at residues 1,647–1,984. Requiring every fragment to match this domain would lose the other four, including both short connecting fragments. In the earlier chromosome-based control, 4,799 read pairs recruited using GenBank and assembled with protein-guided SAUTE recovered all 2,090 amino acids. The direct test below recruits from LOGAN contigs instead.

### Bit score and E-value distributions

Each block represents one of the 53 historical TBLASTN alignments, including weak and repeated hits. Bins have different widths and show counts. The five scores above 100 bits belong to the five confirmed fragments. This separation is specific to this run. It does not establish a universal score threshold.

```text
Bit score       HSPs
20–<30           12  ████████████
30–<40           27  ███████████████████████████
40–<50            2  ██
50–<60            4  ████
60–<70            2  ██
70–<80            1  █
80–<100           0
100–<200          2  ██
200–<500          0
500–<1,000        2  ██
1,000–<2,000      1  █

E-value         HSPs
Reported 0.0      3  ███
0 < E < 1e-20     2  ██
1e-20–<1e-10      1  █
1e-10–<1e-5       6  ██████
1e-5–<1e-3        1  █
1e-3–<1e-2        1  █
1e-2–<1e-1        2  ██
1e-1–<1           7  ███████
1–<10            30  ██████████████████████████████
```

A reported E-value of 0.0 indicates a value below the reporting precision. Keep these rows separate on a logarithmic plot. E-values depend on the search space, so preserve the database size for each run.

### Direct read reassembly of DRR915102

**Completed result.** Using reads recruited by the five LOGAN contigs, SAUTE recovered one sequence matching all 2,090 amino acids of WP_147661429.1. The assembled 6,270 bases match the coding portion of [BHS60840.1](https://www.ncbi.nlm.nih.gov/protein/BHS60840.1) exactly. The assembly ends before the terminal TAA and contains no flanking DNA.

We mapped 9,996,612 Illumina pairs to all 39,061 contigs in this run with minimap2 in short-read mode. We retained both mates when either had aligned bases on a selected contig. Of 7,929 distinct recruited pairs, 7,753 had a primary alignment on a selected contig and 176 qualified only through secondary or supplementary alignments. The selected contigs were known positives. GenBank supplied no mapping reference or sequence to the assembler in this test.

SAUTE assembled the recruited reads using [all five full-length proteins as bait](#assembly-inputs). Only WP_147661429.1 produced a path. The other four targets had no seed k-mers in this read subset. This result applies to one selected locus. It does not establish that the other proteins are absent elsewhere in the run.

Remapping the recruited pairs to the recovered sequence gave a median primary read depth of 321× and a minimum of 226×. Both mates count toward depth when they overlap. Every base had majority support. The following counts require one read matching the complete 30-base overlap plus at least one additional base on each side, without a gap or mismatch. Each pair counts once per join.

| LOGAN contigs in coding order | Overlap in CDS (bp) | Supporting pairs |
|---|---:|---:|
| 323 to 25016 | 1,479–1,508 | 181 |
| 25016 to 5 | 1,657–1,686 | 179 |
| 5 to 5707 | 4,372–4,401 | 228 |
| 5707 to 1375 | 4,590–4,619 | 178 |

**Accepted under the current rule.** The reconstructed WP_147661429.1 is 2,090 aa long. HHsearch aligned 304 of 334 profile positions (91.02% coverage). Both measurements exceed the post-assembly thresholds.

## Earlier protein database searches and source records

The numbered sections below document earlier searches and their original filters. For the current LOGAN procedure, follow the [domain profile and read recruitment workflow](#workflow-for-the-next-scans).

The aim was to find proteins longer than 2,000 amino acids and recover enough DNA on **both** sides of each gene to study its neighbors. These are separate questions. A local alignment can identify a conserved domain in a long protein, while the parent contig can still end at the gene boundary.

DIAMOND identified the 2,783-aa IMG protein `Ga0116241_100076223` in DeepClust. Its 13,421-bp scaffold has 2,846 bp before the annotated gene and 2,223 bp after it. It was the only DeepClust subject over 2,000 aa in that search after exclusion of exact query copies. For comparison, an IMG copy of query RLI63054.1 has only 2 bp of flanking sequence on either side.

[Download the five-protein SRA source map (PDF)](../reports/five-protein-sra-sources.pdf) to trace the query proteins through IPG, nucleotide records and BioSamples to the available sequencing runs.

## 1. Start with the full proteins and the conserved-domain alignment

Earlier sequence searches used a FASTA of the five versioned accessions below. The supplied alignment covers one conserved region in each protein and provides the domain profile for the current workflow. Coordinates throughout this use case are one-based and inclusive. [Download the five-sequence alignment](../data/five-protein-domain.afa)

| Query accession | Full length (aa) | Aligned domain in full query (aa) |
|---|---:|---:|
| WP_147661429.1 | 2,090 | 1,647–1,984 |
| RLI63054.1 | 2,401 | 1,927–2,245 |
| MHA1613029.1 | 2,386 | 1,884–2,228 |
| MCF2141045.1 | 2,926 | 2,375–2,759 |
| MHA1747002.1 | 2,743 | 2,117–2,487 |

## 2. Search DeepClust and LOGAN50 with the five full-length queries

Run DIAMOND BLASTP with ultra-sensitive scoring on **all DeepClust protein records** and, separately, on **LOGAN50 nonhuman c1.0 representatives**. Search one job per physical volume, scale E-values to the full target database and merge the volumes. The searches used `--no-ranking`, unlimited target and HSP reporting, and no coverage filter. Keep rows with E < 10, then select subjects longer than 2,000 aa. Keep the HSP coordinates: multiple queries and multiple local alignments can hit the same protein. [Shard search instructions](search-representatives.md) · [Search implementation](../scripts/deepclust/search/search_diamond_shards.py)

| Database | Records searched | Volumes | HSPs at E < 10 | Distinct subjects | HSPs on subjects >2,000 aa | Distinct long subjects |
|---|---:|---:|---:|---:|---:|---:|
| DeepClust, all records searched; exact query copies excluded from hits | 22,788,145,167 | 896 | 3,475 | 3,334 | 6 | **1** |
| LOGAN50 representatives | 3,009,461,468 | 122 | 305 | 299 | 4 | 2 |

**Exact-sequence exclusion.** Compare the complete subject against all five complete query proteins, ignoring only an optional terminal stop. Remove every alignment to an identical subject, even when another query produced the alignment or the subject has a different accession. A short 100%-identity segment alone does not qualify. Four subject accessions were exact copies: `NR_WP_147661429.1`, `NR_MCF2141045.1`, and both `NR_RLI63054.1` and `Environmental_JGI_Aquatic_Ga0164318_100163671` for RLI63054.1. This removed 23 of the 3,498 original HSPs.

**Remaining long subject.** `Engineered_Metagenomes_JGI_Ga0116241_100076223` (2,783 residues plus a terminal stop, reported as `slen=2784`) had six HSPs from four queries. Its lowest E-value was 0.00428 against MHA1613029.1, outside the seed domain. A second hit, to RLI63054.1 residues 2,046–2,222 within the seed domain, had E = 0.00431.

## 3. Expand clusters and locate the parent contigs

Use the selected subject IDs to retrieve cluster members, including short members. Keep protein accession, source, parent nucleotide ID, observed parent length, and gene coordinates where available. Preserve multiple parent records for a protein. Measure flanks directly from the annotation: for gene endpoints `lo ≤ hi` on a scaffold of length `L`, the left and right flanks are `lo − 1` and `L − hi` bp. For a minus-strand gene, the right flank is upstream. [Cluster retrieval workflow](workflow.md) · [IMG protein-to-scaffold mapping](img-local-metadata.md)

The retained DeepClust hit seeded one cluster of **59 proteins**. The seed was its only member longer than 2,000 aa.

| Source | Members of the retained cluster | Parent lengths resolved |
|---|---:|---:|
| JGI IMG | 46 | 46 |
| MGnify | 13 | 6 |
| **Total** | **59** | **52** |

For `Ga0116241_100076223`, the annotated gene spans bases 2,847–11,198 on scaffold `Ga0116241_10007622`. Seven MGnify members have a parent identifier but lack a verified length. The historical mapping file also includes clusters expanded before the exact-sequence exclusion (130 proteins across four cluster IDs). To reproduce the 59-member result from that file, select rows whose `cluster_id` is `Engineered_Metagenomes_JGI_Ga0116241_100076223`.

The DIAMOND search found 299 distinct LOGAN50 representatives at E < 10. Two exceeded 2,000 aa and seeded the first cluster expansion. The longest of the other 297 representatives had a reported subject length of 1,619. In this LOGAN50 release, the representative length bounds the length of its members, so these 297 clusters can be omitted when selecting proteins longer than 2,000 aa. `DRR438494_73236_7` matched three queries, best E = 2.12 × 10⁻¹⁰, in the conserved region. The only hit to `SRR26425196_478450_1` was to WP_147661429.1 residues 896–1,124 (E = 5.88), outside the seed domain. Both were retained under the requested discovery threshold.

### Can the representative length be used as an upper bound?

**LOGAN50 nonhuman c1.0.** The published pipeline uses MMseqs2 Linclust with target coverage (`--cov-mode 1 -c 0.9`) in both the 90% and 50% identity stages. The MMseqs2 version used by LOGAN selects greedy, length-ordered clustering for this setting. Each round therefore keeps a longest member as representative, with ties possible. Passing those representatives to the next round preserves the upper bound. In a separate completed expansion of 361 LOGAN50 clusters containing 18,747 proteins, all 228 multi-member clusters had a longest representative. In 89 of those clusters, another member tied it. The other 133 clusters were singletons. [LOGAN methods §3.13](https://rolandfaure.github.io/docs/logan.pdf#page=27) · [LOGAN50 clustering command](https://github.com/leejoey0921/cluster-logan/blob/master/batch/logan-cluster-shuffled.sh#L146) · [MMseqs2 mode selection](https://github.com/soedinglab/MMseqs2/blob/62a2ad/src/workflow/Linclust.cpp#L67-L75) · [MMseqs2 clustering modes](https://github.com/soedinglab/MMseqs2/wiki#clustering-modes)

**DeepClust.** All four clusters expanded in this five-query study had a longest representative. The released member database contains counterexamples. In a 14-member cluster, representative `AGNOSTOS_GB_GCA_000276965.1_AKKQ01000013.1_39_+_28421_34387_orf-39` has **1,988 aa** and member `Environmental_JGI_Aquatic_Ga0499479_0002_216169_222306` has **2,045 aa**. The records share the same cluster ID in row group 5 (zero-based) of `joined_with_index_RowGroupFinal.parquet`; `clust_index_RowGroup.parquet` lists 14 members. Lengths here exclude a terminal stop. A 2,000-aa representative filter would miss this member. Step 2 searched all DeepClust records and applied its length filter to the subjects themselves. [DeepClust release files](https://objectstore.hpccloud.mpcdf.mpg.de/deepclust/index.html) · [DeepClust methods](https://doi.org/10.1038/s41592-026-03030-z)

## 4. Search with the conserved-domain profile

Build an amino-acid HMM from the original 456-column alignment. HMMER 3.4 selected 334 model positions.

```bash
hmmbuild --amino -n five_protein_conserved_domain conserved_domain.hmm data/five-protein-domain.afa
```

For this pass, the first filter was **target protein length >1,800 aa**. This broader threshold allows recovery of shorter predictions. Read sequence lengths from each volume before loading qualifying targets. Exclude previously seen subject and member accessions and the five seed accessions, including their NR-prefixed forms (3,695 distinct identifier strings). Score the remaining sequences with `hmmsearch --max`, using a score floor of −10³⁰ for sequence and domain reporting and inclusion. Set `-Z` and `--domZ` to the full database record count. One hundred workers per database processed disjoint ranges. At these permissive settings, a reported score alone is weak evidence; inspect the domain alignment and its E-value.

* **LOGAN50 completed.** Of 3,009,461,468 records, 3,008,777,657 failed the length filter and two eligible known IDs were excluded. HMMER scored 683,809 proteins and reported 351,863. One additional candidate, `DRR438509_15730_2`, scored 45.8 bits (sequence E = 8 × 10⁻⁷). The alignment covered model positions 56–328 of 334 and protein residues 1,593–1,898.
* **DeepClust completed across all 896 volumes.** The first search stopped on `metaclust_all_UPI000745AC2E` (179,598 aa). A fresh 100-worker run checked all 22,788,145,167 records. Before HMMER, it rejected 22,778,332,500 records at or below 1,800 aa, logged the one record above 100,000 encoded residues, and excluded seven eligible records by previous-hit accession. HMMER scored the remaining 9,812,659 and reported sequence scores for 5,897,539. The permissive search retained all scores. Two previously unseen subjects had sequence E < 10.

| DeepClust profile hit | Length (aa) | Sequence bits | Sequence E | Best independent domain E | Model positions aligned (of 334) |
|---|---:|---:|---:|---:|---|
| NR_MBD3215057.1 | 1,890 | 32.7 | 0.062 | 4.7 | 133–203 |
| SRC_SRR6266851_7975810 | 2,225 | 26.2 | 5.8 | 2 × 10⁸ | 4–18 |

Only the SRC protein passed the requested >2,000-aa selection. The 15-position domain alignment provides little evidence for membership in the seed family. The [Asgard comparison](five-protein-asgard-hits.md) includes its independent ClusteredNR result.

### Full membership of the three selected LOGAN50 clusters

All three selected c1.0 nonhuman LOGAN50 clusters were singletons. For each one, the cluster-to-protein index returned only the representative, and the matching c1.0 protein FASTA returned the same ID and sequence used in the Asgard comparison. Retrieve each parent from c1.0 to retain its coordinates. Step 5 uses v1.2 for new run searches. Lengths below exclude a terminal stop. [Indexed cluster retrieval](../scripts/deepclust/providers/logan/retrieve_indexed_clusters.py) · [Source contig retrieval](../scripts/deepclust/providers/logan/retrieve_logan50_contigs.py)

| Recovery | Protein | Length (aa) | Parent contig length (bp) | Gene coordinates (bp) | Left / right flank (bp) |
|---|---|---:|---:|---|---:|
| DIAMOND | DRR438494_73236_7 | 3,741 | 17,633 | 6,392–17,617 (+) | 6,391 / 16 |
| DIAMOND | SRR26425196_478450_1 | 3,555 | 11,715 | 82–10,749 (−) | 81 / 966 |
| Conserved-domain HMM | DRR438509_15730_2 | 2,013 | 7,229 | 149–6,190 (−) | 148 / 1,039 |

## 5. Use SRA STAT to select other runs, then search their DNA

For each of the three source runs, retain the 100 taxa with the highest positive STAT `self_count`, breaking ties by smaller taxid, and normalize the retained counts to sum to one. Treat absent taxa as zero. Compare each query with all usable STAT profiles, excluding all three source runs. Rank candidates by the square root of base-2 Jensen–Shannon divergence. Smaller distances indicate more similar taxonomic profiles. Choosing the nearest run for each input gave the following targets. Only the last one was within 0.05. [STAT profile and distance procedure](sra-stat-logan-hit-profiles.md)

| Source run | Nearest other run | Distance | LOGAN v1.2 result, five-query TBLASTN at E < 10 |
|---|---|---:|---|
| DRR438494 | DRR438497 | 0.068834 | 84 HSPs on 63 contigs |
| SRR26425196 | SRR26424692 | 0.213440 | Unitigs only in v1.0 and v1.2; IMG had an assembly |
| DRR438509 | DRR438508 | 0.049608 | 87 HSPs on 57 contigs |

The earlier STAT neighbor study streamed each available v1.2 contig FASTA from S3 through zstd into TBLASTN with `-subject -`, the five full protein queries and SEG enabled. It checked the transfer, decompression and BLAST exit codes and recovered the complete hit-bearing contigs. Both strongest matches covered MCF2141045.1 residues 2,558–2,642. Their contigs were 3,769 bp (E = 7.74 × 10⁻¹⁴) and 5,843 bp (E = 5.30 × 10⁻¹⁴), respectively. Neither can encode a 2,000-aa protein. The longest contigs with any hit were 28,528 and 12,700 bp, with much weaker E-values of 4.6 and 0.56. [Run-level TBLASTN implementation](../scripts/deepclust/providers/logan/run_to_proteins.py) · [LOGAN v1.2 release](https://github.com/IndexThePlanet/Logan/blob/main/Stats-v1.2.md)

## 6. Recover the IMG proteome for the run without LOGAN contigs

ENA connects `SRR26424692` to experiment `SRX22129542` and BioSample `SAMN37864954`. The same experiment occurs in the IMG sample export and the GOLD sequencing project `Gp0648940`. GOLD links the assembly `Ga0558119` to IMG taxon `3300056825`, an activated-sludge metagenome from Madison, Wisconsin. The assembly has 24,945 scaffolds and 1,052,629,354 bp. The local Parquet export supplies coordinates. JGI's final `Ga0558119_proteins.faa` supplied the amino-acid sequences. [ENA run](https://www.ebi.ac.uk/ena/browser/api/xml/SRR26424692) · [GOLD sequencing project](https://identifiers.org/gold:Gp0648940) · [GOLD analysis project](https://identifiers.org/gold:Ga0558119)

Of 1,039,203 FASTA proteins, 2,643 were longer than 2,000 aa. BLASTP of the five full queries against these 2,643 targets gave nine distinct proteins at E < 10. E-values here use the length-filtered proteome as the search space. Compare the aligned query residues with the domain coordinates in step 1 before counting a candidate as a domain match. The following commands reproduce the protein filter and search using the original query FASTA and the downloaded IMG FASTA.

```bash
python3 - Ga0558119_proteins.faa > Ga0558119_gt2000.faa <<'PY'
import sys
from Bio.SeqIO.FastaIO import SimpleFastaParser

with open(sys.argv[1]) as source:
    for header, sequence in SimpleFastaParser(source):
        protein = sequence.rstrip("*")
        if len(protein) > 2000:
            print(f">{header}\n{protein}")
PY
blastp -query queries.faa -subject Ga0558119_gt2000.faa -seg yes -evalue 10 \
  -max_target_seqs 2643 -outfmt '6 qseqid sseqid evalue bitscore pident length qstart qend sstart send qlen slen' \
  | awk -F '\t' '$3 < 10' > img_hits.tsv
```

| IMG protein | Length (aa) | Query | E-value | Aligned query residues | Overlaps seed domain |
|---|---:|---|---:|---:|---|
| Ga0558119_00262_133712_139876 | 2,054 | RLI63054.1 | 0.030 | 1,206–1,337 | No |
| Ga0558119_00235_229343_252730 | 7,795 | MHA1747002.1 | 1.4 | 531–625 | No |
| **Ga0558119_17768_2279_13495** | **3,738** | **RLI63054.1** | **1.7** | **2,181–2,237** | **Yes** |
| Ga0558119_00234_149240_155767 | 2,175 | MCF2141045.1 | 2.2 | 2,811–2,890 | No |
| Ga0558119_15869_100_15969 | 5,290 | WP_147661429.1 | 2.3 | 451–549 | No |
| Ga0558119_14664_521_14806 | 4,761 | MCF2141045.1 | 3.0 | 2,846–2,924 | No |
| Ga0558119_00255_280025_286126 | 2,033 | MHA1613029.1 | 3.4 | 246–345 | No |
| Ga0558119_10807_12105_21551 | 3,148 | MHA1747002.1 | 9.3 | 658–729 | No |
| Ga0558119_00195_157026_163550 | 2,174 | MCF2141045.1 | 9.5 | 2,811–2,890 | No |

The one domain overlap spans 57 query residues (2.4% of the full query) at E = 1.7. This provides limited support for membership in the seed family. The nine full proteins were saved separately for characterization. JGI accepted a tape-restoration request for the full assembly FASTA, `Ga0558119_contigs.fna`. The nine proteins still require locus-level assessment of their flanks.

## 7. Compare the candidates with Asgard proteins

ClusteredNR BLASTP found a direct Asgard match for 12 of the 13 candidates. Only one of the nine IMG candidates matched the original seed domain, and its six Asgard alignments fell elsewhere in the protein. For LOGAN50 protein `DRR438509_15730_2`, the Asgard alignment overlapped 301 of the 306 seed-matching residues. The companion report gives the database build, scores, coordinates, taxonomy and member-only matches. [Asgard results for all 13 candidates](five-protein-asgard-hits.md)

## Screening additional runs by direct Asgard counts

A separate search ranked runs by the sum of positive direct STAT `self_count` values over Asgard taxon IDs (NCBI 1935183 and descendants), counting repeated identical run–taxon records once. The full local STAT snapshot yielded **56,946 runs**. Restricting each run to its 100 most abundant taxa retained **4,723**. This ranking measures absolute Asgard assignments. Step 5 instead ranks runs by the similarity of their normalized taxonomic profiles.

For the ten highest-ranked runs, Prodigal screened v1.2 contigs long enough to encode a protein over 2,000 aa (at least 6,003 nt). HHsearch scored all 111 predictions over 2,000 aa, including partial CDSs. The known 2,090-aa query copy recovered in DRR915101 passed the positive control. None of the other 110 predictions had an alignment satisfying both ≥90% HHsearch probability and ≥50% coverage of the 334-position profile. Ranks 11–20 contributed another 350 predictions from nine available contig objects. Rank 19 (`SRR41237461`) returned HTTP 404. None of these 350 passed. The combined score table and paired protein/CDS FASTAs contain all 460 nonidentical predictions in the same descending HHsearch score order. [Streaming Prodigal and HHsearch implementation](../scripts/deepclust/providers/logan/search_prodigal_profile.py)

### Effect of using only archaeal STAT assignments

Among the 190 pairs of the 20 screened runs, 45 were closer using the
Archaea top 10 than using the global top 100. The largest decrease was
SRR31926139 / DRR915101, from 0.724229 to 0.179336. The distance remained
low relative to the global comparison at 0.191405 with all positive archaeal
taxa. None of the 190 pairs fell below 0.05. The earlier three query runs
and their saved neighbors form a separate comparison. See the
[Asgard distance tables and full archaeal control](sra-stat-logan-hit-profiles.md#asgard-run-distances-with-and-without-other-groups)
and [group-specific index documentation](sra-stat-logan-hit-profiles.md#group-specific-stat-indexes).

## Finding the outputs

| Output name in the search workspace | Contents |
|---|---|
| `hits_lt10_over2000aa.tsv` in each sequence-search directory | Original long-subject alignments with query and subject coordinates |
| `long_hit_clusters/protein_to_contig.tsv` in the DeepClust results | Member, source database, parent record, length and mapping evidence |
| `selected_members.faa`, `source_contigs.fna`, `source_contigs.mapping.tsv` in the LOGAN50 results | The three LOGAN proteins, complete source contigs and protein-to-contig links |
| `profile_gt1800/seed.afa`, `conserved_domain.hmm`, `exclude_ids.txt` | Conserved-domain input, model and previous-hit exclusions |
| `profile_gt1800/stat_neighbors/nearest.tsv` and `tblastn_v12_e10/<run>/hits.tsv` | STAT-ranked runs and their TBLASTN evidence |
| `Ga0558119_gt2000_blastp_Elt10_hits.faa` | The nine full IMG proteins in increasing order of their original BLASTP E-values |
| `whole_sra_asgard_full_stat.tsv.gz` | All Asgard-positive runs in the full STAT snapshot, ranked by direct assignments |
