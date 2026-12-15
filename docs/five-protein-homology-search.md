# Use case: finding long homologs from five divergent proteins

The aim was to find proteins longer than 2,000 amino acids and recover enough DNA on **both** sides of each gene to study its neighbors. These are separate questions. A local alignment can identify a conserved domain in a long protein, while the parent contig can still end at the gene boundary.

One useful candidate was `Ga0116241_100076223`, a 2,784-aa IMG protein found through DeepClust. Its 13,421-bp scaffold has 2,846 bp before the annotated gene and 2,223 bp after it. Another 2,401-aa hit, `Ga0164318_100163671`, has only 2 bp on each side. The second protein passes the same length filter and offers essentially no neighboring sequence.

## 1. Start with the full proteins and the conserved-domain alignment

Retrieve the full-length protein FASTA by the five versioned accessions below. Use this FASTA as the sequence-search query. The supplied alignment covers one conserved region in each protein and serves as the input to a separate profile search. Coordinates throughout this use case are one-based and inclusive. [Download the five-sequence alignment](../data/five-protein-domain.afa)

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
| DeepClust, all records | 22,788,145,167 | 896 | 3,498 | 3,338 | 29 | 5 |
| LOGAN50 representatives | 3,009,461,468 | 122 | 305 | 299 | 4 | 2 |

Three of the five long DeepClust subjects carry the original NR query accessions `MCF2141045.1`, `RLI63054.1` and `WP_147661429.1`. The two other subject IDs are the IMG proteins in the opening example. Comparing their full sequences with the queries showed that the 2,401-aa IMG protein is identical to RLI63054.1. Its IMG accession supplies a genomic placement for a known sequence. The 2,784-aa IMG protein differs from all five queries.

## 3. Expand clusters and locate the parent contigs

Use the selected subject IDs to retrieve cluster members, including short members. Keep protein accession, source, parent nucleotide ID, observed parent length, and gene coordinates where available. Preserve multiple parent records for a protein. Measure flanks directly from the annotation: for gene endpoints `lo ≤ hi` on a scaffold of length `L`, the left and right flanks are `lo − 1` and `L − hi` bp. For a minus-strand gene, the right flank is upstream. [Cluster retrieval workflow](workflow.md) · [IMG protein-to-scaffold mapping](img-local-metadata.md)

| Source | DeepClust members retrieved | Members >2,000 aa |
|---|---:|---:|
| JGI IMG | 113 | 2 |
| MGnify | 13 | 0 |
| NR | 4 | 2 |
| **Total** | **130** | **4** |

The saved membership table contains four cluster IDs. Of the five original search subjects, `NR_RLI63054.1` has a search hit but no entry under that ID in the recovered member FASTA. Parent lengths were resolved for 123 of 130 proteins. Seven MGnify members still lack a verified length. The mapping table has 135 rows because some NR proteins have several nucleotide records.

The two initial LOGAN50 representatives each yielded one cluster member. `DRR438494_73236_7` matched three queries, best E = 2.12 × 10⁻¹⁰, in the conserved region. The only hit to `SRR26425196_478450_1` was to WP_147661429.1 residues 896–1,124 (E = 5.88), outside the seed domain. Both were retained under the requested discovery threshold.

## 4. Search with the conserved-domain profile

Build an amino-acid HMM from the original 456-column alignment. HMMER 3.4 selected 334 model positions.

```bash
hmmbuild --amino -n five_protein_conserved_domain conserved_domain.hmm data/five-protein-domain.afa
```

For this pass, the first filter was **target protein length >1,800 aa**. This broader threshold allows recovery of shorter predictions. Read sequence lengths from each volume before loading qualifying targets. Exclude previously seen subject and member accessions and the five seed accessions, including their NR-prefixed forms (3,695 distinct identifier strings). Score the remaining sequences with `hmmsearch --max`, using a score floor of −10³⁰ for sequence and domain reporting and inclusion. Set `-Z` and `--domZ` to the full database record count. One hundred workers per database processed disjoint ranges. At these permissive settings, a reported score alone is weak evidence; inspect the domain alignment and its E-value.

* **LOGAN50 completed.** Of 3,009,461,468 records, 3,008,777,657 failed the length filter and two eligible known IDs were excluded. HMMER scored 683,809 proteins and reported 351,863. One additional candidate, `DRR438509_15730_2`, scored 45.8 bits (sequence E = 8 × 10⁻⁷). The alignment covered model positions 56–328 of 334 and protein residues 1,593–1,898.
* **DeepClust remained incomplete.** Ninety-nine of 100 tasks completed. One stopped at HMMER's 100,000-residue target limit. The saved checkpoints account for 22,787,145,167 records, leaving one million records outside completed ranges. No final merged DeepClust profile result was available.

Retrieve full parent contigs for the three LOGAN proteins using the release that produced the IDs. Protein lengths below exclude a terminal stop. Use the explicit c1.0 contig source for these IDs and use v1.2 explicitly for the new run searches in step 5. [Streaming contig retrieval](../scripts/deepclust/providers/logan/retrieve_logan50_contigs.py)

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

For each available v1.2 assembly, stream the remote S3 contig FASTA through zstd into TBLASTN with `-subject -`, the five full protein queries and SEG enabled. Check the transfer, decompression and BLAST exit codes, then recover the complete hit-bearing contigs. Both strongest matches covered MCF2141045.1 residues 2,558–2,642. Their contigs were 3,769 bp (E = 7.74 × 10⁻¹⁴) and 5,843 bp (E = 5.30 × 10⁻¹⁴), respectively. Neither can encode a 2,000-aa protein. The longest contigs with any hit were 28,528 and 12,700 bp, with much weaker E-values of 4.6 and 0.56. [Run-level TBLASTN implementation](../scripts/deepclust/providers/logan/run_to_proteins.py) · [LOGAN v1.2 release](https://github.com/IndexThePlanet/Logan/blob/main/Stats-v1.2.md)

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

## 7. Characterize the nine IMG proteins against ClusteredNR

Search the nine complete proteins against NCBI `clustered_nr` with BLASTP 2.17.0+, E ≤ 10. The December 11, 2026 build contained 584,286,262 representatives across 160 physical volumes. Use the full database length (185,535,049,686 amino acids) for every shard. Retain the subject accession, bit score, E-value, identity, query and subject coordinates and lengths, taxids and title. These searches ask which reference proteins resemble each IMG protein. Step 6 separately tests its similarity to the original five queries.

For each query, compare the best bacterial and eukaryotic alignments. Record how much of the query each covers and whether their coordinates overlap. A high score over a shared domain has a different interpretation from coverage of an entire multidomain protein. ClusteredNR aligns a representative; a cluster can include organisms other than the one named in the representative's title. [NCBI ClusteredNR documentation](https://blast.ncbi.nlm.nih.gov/doc/blast-help/FAQ.html)

The taxonomy search was submitted on December 15, 2026. The completed comparison will be reported here.

## Finding the outputs

| Output name in the search workspace | Contents |
|---|---|
| `hits_lt10_over2000aa.tsv` in each sequence-search directory | Original long-subject alignments with query and subject coordinates |
| `long_hit_clusters/protein_to_contig.tsv` in the DeepClust results | Member, source database, parent record, length and mapping evidence |
| `selected_members.faa`, `source_contigs.fna`, `source_contigs.mapping.tsv` in the LOGAN50 results | The three LOGAN proteins, complete source contigs and protein-to-contig links |
| `profile_gt1800/seed.afa`, `conserved_domain.hmm`, `exclude_ids.txt` | Conserved-domain input, model and previous-hit exclusions |
| `profile_gt1800/stat_neighbors/nearest.tsv` and `tblastn_v12_e10/<run>/hits.tsv` | STAT-ranked runs and their TBLASTN evidence |
| `Ga0558119_gt2000_blastp_Elt10_hits.faa` | The nine full IMG proteins in increasing order of their original BLASTP E-values |
