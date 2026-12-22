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

## Proposed test with five full-length DIAMOND queries

**Can we recover the missing N-terminal fragment before selecting reads?** Test this on the same Illumina run, `SRR15988955`. A full-length query can align locally to a fragment anywhere along the protein, including regions outside the conserved domain.

1. Use [all five full-length proteins](five-protein-homology-search.md#assembly-inputs) as DIAMOND BLASTP queries against the same 217,031 Prodigal predictions from LOGAN v1.2.
2. Keep every hit with **E-value < 10**, including identical matches and short or partial predictions. Collect each matching parent contig once. Reserve the domain profile for checking reconstructed proteins.
3. Check whether DIAMOND finds `SRR15988955_5657`. Report how many contigs overlap the nine profile hits, how many each method finds alone and how much of the GenBank CDS each set covers. Use the same BLASTN alignments and counting rule as in the table.

The permissive cutoff can admit chance matches. The key measure is how much additional CDS sequence the selected contigs cover. **The DIAMOND result is pending.** The 99.99% figure measures coverage across the entire LOGAN run.

[Workflow and profile hits](five-protein-homology-search.md#srr15988955-results) · [Supporting counts](../data/project-evidence.json) under `SRR15988955_logan_cds_coverage` and `SRR15988955_pyhmmer_saute`.
