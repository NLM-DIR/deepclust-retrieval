# Why long Asgard proteins are hard to recover from the SRA

*Research summary for Kira · 24 December 2026*

**A failed search tells us little about biological rarity unless we know how much of the source genome was sequenced.** We recovered a known 2,926-residue protein from a run absent from our Asgard-positive STAT list. Even in that run, contigs selected with the conserved domain alone covered only 26% of the coding sequence. We also recovered a 2,140-residue candidate outside the five queries. Its host and database novelty remain unresolved.

**Recommendation.** Prioritize independent samples from relevant habitats with evidence distributed across an Asgard genome. Use both taxonomic and sequence evidence to find candidates. Measure genome representation separately before interpreting a negative result. A complete chromosome is useful but unnecessary for recovering one intact gene.

## Three sources answer different questions

| Evidence | Observation | What it tells us |
|---|---|---|
| [NCBI STAT](https://www.ncbi.nlm.nih.gov/sra/docs/sra-taxonomy-analysis-tool/) | 56,946 runs had direct hits to Asgard TaxID 1935183 or descendants. The median was three. | These are reference-dependent k-mer counts. Three hits cannot establish genome-wide coverage. |
| [PebbleScout](https://pebblescout.ncbi.nlm.nih.gov/) | Seven genomic intervals representing five proteins returned 194,315 matches across 85,895 runs. Only 1,081 runs also appeared in the STAT-positive list. | Short exact matches can come from flanks. Divergence and collection dates can hide real homologs. The lists have different search populations. Their overlap cannot estimate prevalence or sensitivity. |
| [SRA metadata](https://www.ncbi.nlm.nih.gov/Traces/study/) | Our 69 selected Asgard-labelled runs with LOGAN contigs represented 48 BioSamples. Only 30 runs were labelled WGS, covering 21 BioSamples in 12 projects. The rest were 22 RNA-seq, 16 amplicon and one other library. | Runs can share DNA, and library design determines what can be reconstructed. Count independent samples and projects separately. |

We searched both metagenomic volumes and SRA microbe in PebbleScout Summary mode, using each CDS plus up to 5 kb on either side. Percentages below describe the fraction of considered query k-mers found in the run. They do not measure identity, read depth or continuity. [PebbleScout methods](https://doi.org/10.1038/s41592-024-02280-z)

- **Strong sequence evidence without a positive STAT entry.** [SRR15988955](https://www.ncbi.nlm.nih.gov/sra/SRR15988955) and [SRR15988949](https://www.ncbi.nlm.nih.gov/sra/SRR15988949) scored 100% and 99.90% coverage for the FW102 interval. They share [one BioSample](https://www.ncbi.nlm.nih.gov/biosample/SAMN21379713). [SRR6479061](https://www.ncbi.nlm.nih.gov/sra/SRR6479061) scored 100% for a different interval, [QMYW01000183.1](https://www.ncbi.nlm.nih.gov/nuccore/QMYW01000183.1). That entire contig is a partial CDS without flanks. Even perfect coverage cannot establish either missing end.
- **Strong taxonomic evidence without a PebbleScout match.** DRR915101 and DRR915102 had 3,863,837 and 1,221,476 direct hits. These [culture runs](https://www.nature.com/articles/s41597-026-08866-w) were released after the metagenomic volumes we searched. Absence from those results is uninformative.

## A known gene exposes the recovery problem

The conserved region of [MCF2141045.1](https://www.ncbi.nlm.nih.gov/protein/MCF2141045.1) lies near its C-terminus. One LOGAN fragment encoded the first 1,944 residues and ended before the domain began. No improvement in domain sensitivity could identify that fragment from the missing region.

For SRR15988955, we used the same saved nucleotide alignments to measure how much of the 8,781-bp CDS each set of LOGAN contigs represented. We counted each covered base once, using BLASTN E ≤ 10⁻¹⁰.

| Contig selection | Contigs | CDS bases covered | Longest uncovered stretch |
|---|---:|---:|---:|
| Domain PyHMMER, E ≤ 0.01 | 9 | 2,275 (25.91%) | 5,807 bp |
| Full-protein TBLASTN, E < 1, all five queries | 23 | 8,780 (99.99%) | 1 bp |
| Same saved hits with MCF2141045.1 rows removed | 7 | 8,008 (91.20%) | 420 bp |

The last row tests dependence on the exact query. We did not reassemble the four-query subset. The methods also differ in translation and thresholds, so the comparison cannot isolate the effect of query length. [Detailed control and workflow](logan-domain-vs-full-protein.md)

## What the literature adds

- [Wu et al., Nature Microbiology](https://pmc.ncbi.nlm.nih.gov/articles/PMC8813620/) recovered FW102 from an enrichment and used complementary long and short reads to close two Heimdallarchaeum genomes. Extended Data Fig. 7 shows fragmented homologs of giant genes and other unrelated large proteins. This is a close precedent for the assembly problem. It does not establish that our candidate belongs to those families.
- [A coastal wetland survey in Nature](https://www.nature.com/articles/s41586-025-08955-7) recovered 223 Asgard genomes from 14 sites. Habitat-focused metagenomics can recover substantial diversity outside hydrothermal vents. Restricting discovery to cultured strains or closed genomes would lose that opportunity.
- [Liu et al., Nature](https://pubmed.ncbi.nlm.nih.gov/33911286/) found variable distributions and domain arrangements among Asgard eukaryotic signature proteins. A conserved domain alone gives limited evidence for the architecture of the rest of a protein.
- [The Xander study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4526283/) showed that low-coverage sequence can be lost during bulk assembly and that targeted recovery varies by gene. Its benchmarks involved other families. We need controls specific to our own long proteins.

## How to select the next samples

1. **Identify independent sources.** Combine habitat, enrichment history, library strategy, read layout, bases, BioSample, parent sample and BioProject. Prioritize anaerobic sediment, cold seep, vent and wetland studies. Check that short and long reads came from the same material before combining them.
2. **Check what was deposited.** Nine of the 21 WGS BioSamples linked directly to NCBI Assembly. For the other 12, NCBI ELink returned no Assembly link via BioSample, SRA or BioProject. Two peat experiments ([SRR18214480](https://www.ncbi.nlm.nih.gov/sra/SRR18214480) and [SRR18214589](https://www.ncbi.nlm.nih.gov/sra/SRR18214589)) explicitly describe reconstructed genomes. Seven deep-sea libraries in [PRJNA1337902](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1337902) and [PRJNA1337911](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1337911) have bin labels and only 134–637 spots each. Verify parent reads and indirect deposits before treating these as unassembled samples.
3. **Rank evidence separately.** Retain samples supported by either STAT or PebbleScout and include habitat-selected controls missed by both. Check coding and flanking matches separately. Give priority to independent projects with unreported assemblies once provenance has been checked.
4. **Measure genome representation.** Compare the breadth and depth of support across dispersed Asgard markers and suitable reference genomes. Record ambiguous mappings and reference divergence. Target-recruited reads alone cannot supply this denominator. This step remains to be done.
5. **Test recovery and novelty separately.** Use full proteins to find fragments and score the assembled predictions against the 334-position profile. Our screen requires >2,000 aa and ≥167 aligned positions in one alignment. Inspect both ends, read support, domain order and genomic context. Repeat with the closest query withheld and assess results by independent project.

## What the additional candidate establishes

The **2,140-aa candidate** covered 318/334 positions (95.21%, HHsearch E = 2.4 × 10⁻⁴¹). Three assemblies yielded the identical sequence. They reuse SRR15988961 reads, with SRR15988950 and SRR15988960 added in the hybrid comparisons. All three runs share [one sample](https://www.ncbi.nlm.nih.gov/biosample/SAMN21379711). That supports reproducibility within the sample. It does not demonstrate three independent discoveries, expression, or assignment to a specific archaeal host.

[Five query proteins and source records](../reports/five-protein-sra-sources.pdf) · [STAT distribution](sra-stat-logan-hit-profiles.md#asgard-hit-distribution-across-sra-runs) · [Supporting counts and checksums](../data/project-evidence.json) under `Asgard_long_protein_recovery`
