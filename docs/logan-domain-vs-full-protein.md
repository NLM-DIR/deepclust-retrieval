# Why a domain profile missed most of a long gene in LOGAN

[Current paired-read workflow](#workflow-from-contigs-to-a-validated-protein) · [SRR39104750 alignments](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/SRR39104750_profile_hits.html) · [Profile coverage plot](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/SRR39104750_profile_hits.png)

**Use full-length proteins to find fragments and the conserved domain to evaluate assembled proteins.** The current paired Illumina workflow searches the translated LOGAN contigs with TBLASTN. It maps reads directly to every matching contig and uses SPAdes to assemble the selected pairs. Prodigal and HHsearch follow assembly.

**Earlier recovery experiment.** We recovered all 2,926 amino acids of MCF2141045.1 from SRR15988955. Five full-length DIAMOND queries identified 27 LOGAN contigs. Reads selected by those contigs produced one exact protein with an HHsearch alignment covering 326 of 334 profile positions (97.60%). [Earlier DIAMOND and SAUTE commands](logan-diamond-reassembly.md).

**One LOGAN contig encoded the first 1,944 amino acids of a 2,926-aa protein. The domain used for discovery starts at residue 2,375.** Even a perfect match to the first 1,944 residues gives that profile no evidence for the target domain.

## One gene, two representations

In GenBank, [MCF2141045.1](https://www.ncbi.nlm.nih.gov/protein/MCF2141045.1) is the translation of one complete 8,781-bp coding sequence (CDS), including the stop codon, on the [reverse strand of JAIZWK010000001.1](https://www.ncbi.nlm.nih.gov/nuccore/JAIZWK010000001.1?from=3159382&to=3168162&strand=2). A domain hit on that protein gives access to the whole sequence through one accession.

In LOGAN v1.2, the same gene is split across contigs from [Illumina run SRR15988955](https://www.ncbi.nlm.nih.gov/sra/SRR15988955). Our 334-position profile uses residues 2,375–2,759 of this protein in its training alignment. The exact N-terminal match on `SRR15988955_5657` ends before that region. Relaxing the E-value cutoff cannot supply the missing domain.

## How much of the gene did we find?

PyHMMER searched all 217,031 predicted proteins, including partial predictions. Nine contigs passed the sequence E-value cutoff of 0.01. We then used BLASTN to compare an 11,708-bp SPAdes contig assembled from reference-selected reads with all 274,974 LOGAN contigs from the run.

| LOGAN contigs compared | Strong matches overlapping the CDS | CDS bases covered | CDS coverage |
|---|---:|---:|---:|
| Nine selected by the domain profile | 7 | 2,275 / 8,781 | 25.91% |
| 27 selected by full-length DIAMOND queries | 14 | 8,755 / 8,781 | 99.70% |
| Entire run | 21 | 8,780 / 8,781 | 99.99% |

All three rows count each CDS position once across BLASTN alignments with E ≤ 10⁻¹⁰, excluding gaps. Coverage includes mismatches. Across the entire run, 8,747 positions had at least one identical base.

## Why the search query matters

Using the nine contigs to recruit reads yielded 1,209 pairs. Providing five full proteins to SAUTE **after** read selection did not recover the complete protein. An assembler can only use the reads it receives.

For a separate check, we used the GenBank CDS plus 1,000 bp on each side to select 4,570 pairs from the same run. SPAdes received those pairs alone and assembled the 11,708-bp contig. Its translation matched **2,926 of 2,926 residues**. This supports the coding sequence. Expression remains untested. Both the read selection and assembler changed, so the comparison cannot isolate their individual effects.

[Profile control](five-protein-homology-search.md#srr15988955-results) · [Supporting counts](../data/project-evidence.json) under `LOGAN_five_protein_DIAMOND_reassembly`, `SRR15988955_logan_cds_coverage` and `SRR15988955_pyhmmer_saute`.

<a name="proposed-test-with-five-full-length-diamond-queries"></a>

## Results with five full-length DIAMOND queries

Both discovery methods used the same run and prediction counts. We mapped the complete run against each selected contig set separately. For a matched comparison, both assemblies used the same five protein baits, genetic code 11 and `--min_hit_len 1`.

| Measurement | Domain profile | Full-length DIAMOND |
|---|---:|---:|
| Selected contigs | 9 | 27 |
| Recruited pairs | 1,209 | 63,179 |
| Final nucleotide paths | 3 | 9 |
| Accepted proteins | 0 | 1 |
| Longest exact contiguous match | 625 aa | 2,926 aa |

Eight contigs were shared. The 19 additional DIAMOND contigs contributed 6,480 previously uncovered CDS bases. The one profile-only contig had no strong nucleotide alignment to this CDS. The full-length MCF2141045.1 query itself found all 14 DIAMOND contigs with strong CDS overlap. This is a known-target recovery test. It does not measure performance on an unknown homolog.

| Score distribution | Observations | Bit score, min / median / max | E-value, min / median / max |
|---|---:|---|---|
| Selected PyHMMER predictions | 9 | 19.53 / 36.50 / 134.44 | 6.49e−38 / 4.04e−8 / 0.00583 |
| DIAMOND local alignments | 34 | 30 / 49.45 / 3,884 | 0 (rounded) / 1.18e−6 / 6.93 |

The searches use different statistical models and reporting units. Compare the recovered sequence and contigs directly. Many weak alignments may be incidental.

**Final validation.** One SAUTE path matched all 8,778 protein-coding bases exactly, with zero substitutions or missing residues. The GenBank CDS also includes a three-base stop codon absent from that path. HHsearch aligned residues 2,375–2,759 with 326 aligned columns, probability 100.00%, E-value 9.7 × 10⁻⁸³ and score 655.64. The other eight paths failed the final criteria.

## Which assembler worked better on the same reads?

**SAUTE was faster for protein recovery. SPAdes recovered the surrounding DNA.** Both assemblers received the same 63,179 read pairs. Each produced an exact 2,926-aa protein with 326/334 HHsearch positions aligned and E-value 9.7e−83. SPAdes assembled the reads without a reference or bait. The reads themselves had already been selected using the five protein queries.

| Assembler | Assembly time | Target-containing sequence | Upstream | Stop codon | Downstream |
|---|---:|---:|---:|---|---:|
| SAUTE protein-guided | 8.79 s | 8,778 bp | 0 bp | Absent | 0 bp |
| SPAdes | 82.21 s | 12,677 bp | 3,472 bp | TGA | 424 bp |

The target is on the reverse strand of SPAdes contig `NODE_7_length_12677_cov_40.061984`. Flank lengths follow the direction of transcription. These are [matched timings on one run](logan-diamond-reassembly.md#matched-assembler-benchmark), with a measured pause excluded. The shared read recruitment step took 907.74 seconds, so the 9.35-fold assembly speed difference has a much smaller effect on total runtime.

## Other source runs

All three paired Illumina runs yielded one exact full-length protein each. They cover two distinct query proteins. [Source records for the five queries](../reports/five-protein-sra-sources.pdf) explain why some accessions lack a verified genomic run.

| Run | DIAMOND contigs | Pairs retained | Exact protein recovered | HHsearch positions | HHsearch E-value |
|---|---:|---:|---|---:|---:|
| [SRR15988955](https://www.ncbi.nlm.nih.gov/sra/SRR15988955) | 27 | 63,179 | MCF2141045.1, 2,926 aa | 326/334 | 9.7e−83 |
| [DRR915101](https://www.ncbi.nlm.nih.gov/sra/DRR915101) | 17 | 579,445 | WP_147661429.1, 2,090 aa | 304/334 | 1.5e−73 |
| [DRR915102](https://www.ncbi.nlm.nih.gov/sra/DRR915102) | 14 | 22,807 | WP_147661429.1, 2,090 aa | 304/334 | 1.5e−73 |

DRR915101 already contained a complete prediction. In DRR915102, five separate LOGAN predictions together matched the full protein. Both assemblies recovered one uninterrupted path identical to all 6,270 coding bases, excluding the stop codon.

For [SRR15988949](https://www.ncbi.nlm.nih.gov/sra/SRR15988949), the Nanopore branch examined 32 DIAMOND-hit predictions on 26 LOGAN contigs. The longest prediction in that set was 423 aa. The best profile coverage was 85/334. None passed. That initial screen stopped at the LOGAN predictions. The paired-read workflow below excludes Nanopore runs. The LOGAN v1.2 contig object for [SRR6479061](https://www.ncbi.nlm.nih.gov/sra/SRR6479061) returned HTTP 404, so that run remains untested.

## What changed on SRR39104750?

For [SRR39104750](https://www.ncbi.nlm.nih.gov/sra/SRR39104750), TBLASTN returned 24 qualifying alignments on 23 full contigs. A separate Prodigal and DIAMOND check found matches on just 17 of the 23. An example is `SRR39104750_22864854`, where the TBLASTN alignment spans nucleotides 253–453 and the predicted coding sequence begins at 488. Requiring a predicted protein before read recruitment would discard this match.

We used all 23 contigs to select 1,152 pairs from 401,182,059 pairs. With these same reads, protein-guided SAUTE reported no starting k-mers for the five targets. SPAdes assembled 69 contigs totaling 36,732 bp. It warned that coverage estimates for distinguishing erroneous k-mers were uncertain. The longest contig was 2,700 bp, too short to encode a protein longer than 2,000 aa.

Prodigal predicted 75 proteins. HHsearch reported alignments for 62, including weak matches. Only the first prediction on `NODE_2` reached the profile coverage threshold. Its 497-aa sequence starts at a contig edge. Residues 266–468 align across profile positions 53–331, with **195 aligned positions out of 334 (58.4%)**, probability 97.15% and E-value 4.7 × 10⁻¹¹. The span includes gaps. This fragment failed the length criterion. No full-length candidate passed in this run.

[Inspect the 62 alignments against the profile consensus](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/SRR39104750_profile_hits.html) · [View the distribution of aligned positions](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/SRR39104750_profile_hits.png)

These experiments test different questions. The earlier DIAMOND comparison measured recovery of a known protein. The SRR39104750 screen shows that short profile matches can persist even when a guided assembler produces no sequence. Neither result guarantees recovery of a distant homolog.

## Workflow from contigs to a validated protein

Use one SRA run accession per analysis. The shared configuration supplies the LOGAN release, five full-length queries, domain profile, thresholds, executables, compute limits and output root. Each run has separate inputs and results.

1. **Check the run.** Resolve the accession through NCBI SRA. Verify paired Illumina DNA, expected spots and bases, and the availability of live LOGAN v1.2 contigs. Report unavailable inputs separately from a successful search with zero hits.
2. **Search translated contigs.** Stream the live compressed FASTA through zstd and TBLASTN with `-subject -`. Search with `WP_147661429.1`, `RLI63054.1`, `MHA1613029.1`, `MCF2141045.1` and `MHA1747002.1`. Use SEG and **E < 1**. Use the full run’s nucleotide count for every batch. Verify transfer, decompression and search exit codes.
3. **Collect whole contigs.** Preserve each qualifying alignment and each distinct full matching contig with its original identifier. Include exact copies and short fragments. No protein prediction, DIAMOND or profile filter intervenes here. With zero hits, record the outcome and finish without downloading reads.
4. **Get the reads.** Only after a hit, obtain or reuse the matching SRA Lite file and verify its size and checksum. Stream all read pairs from that run into minimap2 in short-read mode.
5. **Recruit both mates.** Map against the selected contigs. Keep both reads once per spot if either mate maps, including secondary or supplementary placements. Check the total input, paired identifiers and retained counts. With no recruited pairs, record that outcome and finish.
6. **Assemble the selected pairs together.** Use SPAdes in `--only-assembler` mode with automatic k-mer selection. Supply only the paired FASTQs, without protein baits or a reference. Save contigs, graph, parameters and warnings.
7. **Predict and score every protein.** Run Prodigal in metagenomic mode on assembled contigs. Save coordinates, strand, partial status and protein sequences. Score all predictions with HHsearch against the 334-position profile before filtering by length.
8. **Classify predictions.** Require an uninterrupted sequence **longer than 2,000 amino acids** and **at least 167 of 334 profile positions** in one alignment. Count residue pairs, excluding gaps. Use the alignment with the most aligned columns per prediction. Do not combine separate alignments. Record probabilities and E-values without an additional probability threshold.
9. **Report results.** Keep accepted and rejected FASTAs, individual rejection reasons, a classification table, run summary, logs, a profile-position plot and an HTML alignment view. Distinguish no contigs, no reads, no predicted proteins and no passing proteins. An accepted sequence is a candidate. Confirming a particular full-length protein requires a separate sequence comparison.
