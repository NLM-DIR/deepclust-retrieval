# Why a domain profile missed most of a long gene in LOGAN

**One LOGAN contig encoded the first 1,944 amino acids of a 2,926-aa protein. The domain used for discovery starts at residue 2,375.** Even a perfect match to the first 1,944 residues gives that profile no evidence for the target domain.

## One gene, two representations

In GenBank, [MCF2141045.1](https://www.ncbi.nlm.nih.gov/protein/MCF2141045.1) is the translation of one complete 8,781-bp coding sequence (CDS), including the stop codon, on the [reverse strand of JAIZWK010000001.1](https://www.ncbi.nlm.nih.gov/nuccore/JAIZWK010000001.1?from=3159382&to=3168162&strand=2). A domain hit on that protein gives access to the whole sequence through one accession.

In LOGAN v1.2, the same gene is split across contigs from [Illumina run SRR15988955](https://www.ncbi.nlm.nih.gov/sra/SRR15988955). Our 334-position profile uses residues 2,375–2,759 of this protein in its training alignment. The exact N-terminal match on `SRR15988955_5657` ends before that region. Relaxing the E-value cutoff cannot supply the missing domain.

## How much of the gene did we find?

PyHMMER searched all 217,031 predicted proteins, including partial predictions. Nine contigs passed the sequence E-value cutoff of 0.01. We then used BLASTN to compare an 11,708-bp SPAdes contig assembled from reference-selected reads with all 274,974 LOGAN contigs from the run.

| LOGAN contigs compared | Strong matches overlapping the CDS | CDS bases covered | CDS coverage |
|---|---:|---:|---:|
| Nine selected by the domain profile | 7 | 2,275 / 8,781 | 25.91% |
| Entire run | 21 | 8,780 / 8,781 | 99.99% |

Both rows count each CDS position once across BLASTN alignments with E ≤ 10⁻¹⁰, excluding gaps. Coverage includes mismatches. Across the entire run, 8,747 positions had at least one identical base.

## Why the search query matters

Using the nine contigs to recruit reads yielded 1,209 pairs. Providing five full proteins to SAUTE **after** read selection did not recover the complete protein. An assembler can only use the reads it receives.

For a separate check, we used the GenBank CDS plus 1,000 bp on each side to select 4,570 pairs from the same run. SPAdes received those pairs alone and assembled the 11,708-bp contig. Its translation matched **2,926 of 2,926 residues**. This supports the coding sequence. Expression remains untested. Both the read selection and assembler changed, so the comparison cannot isolate their individual effects.

[Workflow and profile hits](five-protein-homology-search.md#srr15988955-results) · [Supporting counts](../data/project-evidence.json) under `SRR15988955_logan_cds_coverage` and `SRR15988955_pyhmmer_saute`.

## Proposed test with five full-length DIAMOND queries

**Planned experiment on paired Illumina run `SRR15988955`.** Can full-length queries find the missing N-terminal fragment and recruit enough reads to reconstruct all 2,926 residues of MCF2141045.1? The DIAMOND experiment is pending. The 99.99% above comes from BLASTN across the entire LOGAN run.

1. **Retrieve the run.** Stream the complete LOGAN v1.2 contig FASTA for `SRR15988955` from the live source. Record the release and object identifier. Check the transfer and decompression status and compare the contig count with the original 274,974.
2. **Predict proteins.** Run Prodigal in metagenomic mode on every contig. Collect all predictions before searching, including short and partial proteins. Link each prediction to its original contig ID, coordinates and strand. The previous run yielded 217,031 predictions.
3. **Search with full-length queries.** Run DIAMOND BLASTP against the complete set of predicted proteins using [all five proteins](five-protein-homology-search.md#assembly-inputs) from `queries.faa` — `WP_147661429.1`, `RLI63054.1`, `MHA1613029.1`, `MCF2141045.1` and `MHA1747002.1`. Keep every alignment with **E-value < 10**, including exact matches. Apply no length, domain or coverage filter at this stage.
4. **Collect whole contigs.** Save the query and prediction IDs, alignment coordinates, bit scores and E-values. Retrieve each matching parent contig once, preserving its original header. Check whether the set includes `SRR15988955_5657`. Keep all qualifying contigs regardless of their match to GenBank.
5. **Recruit reads and mates.** Map all 119,786,071 read pairs from the same SRA run to the selected contigs with minimap2 in short-read mode. If either mate maps anywhere on a selected contig, retain both mates once in paired FASTQ files. Include secondary and supplementary placements. Verify the input and retained pair counts.
6. **Reassemble the recruited reads.** Give the paired FASTQs to `saute_prot` with the same five full-length targets and genetic code 11. Match the SAUTE settings to the profile-based comparison. Save the graph and all nucleotide paths. Report an empty result explicitly if no reads or paths survive.
7. **Translate and validate.** Translate each path using code 11. Reject paths with internal stops, record the stop positions and score the uninterrupted segments separately. Search with the original 334-position HHsearch profile. Count covered positions in the best single alignment without combining separate hits or segments.
8. **Classify every reconstruction.** Accept an uninterrupted protein only if it is **longer than 2,000 aa** and covers **at least 167 of 334 profile positions (50%)**. Save accepted and rejected FASTAs and a table with each ID, length, covered positions, percentage and all rejection reasons. Record zero coverage for a missing profile hit.
9. **Compare the two searches.** Report shared and method-specific contigs, score and E-value distributions, recruited pairs, assembly paths and accepted proteins. Compare with the nine profile-selected contigs and 1,209 pairs. Measure CDS coverage for both sets with the same BLASTN alignments and counting rule used above. The permissive DIAMOND cutoff can admit chance matches, so report how much CDS coverage the additional contigs contribute.
10. **Check full-length recovery against GenBank.** Compare the reconstructed sequences with the 8,781-bp CDS and the 2,926-aa protein. Report exact matches, substitutions, missing intervals and whether a single path encodes the entire protein. Keep the reference-selected SPAdes assembly as a separate control. Passing the domain and length thresholds alone does not establish full-length recovery.
