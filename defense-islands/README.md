# Defense islands

`islands.py` finds defense islands in one prokaryotic genome or a collection of nucleotide contigs. It assigns arCOG domains with PSI-BLAST, runs DefenseFinder on proteins in gene order, and reports every stretch between housekeeping genes that contains at least one defense seed. There is no fixed flank length and no manual seed list.

**Full pipeline guide** · [Download the PDF](PIPELINE.pdf) · [Read on GitHub](ALGORITHM.md)

The guide covers installation, model data, the three input routes, search parameters, island boundaries, output formats and how to investigate differences in gene counts. For setup alone, see [installation](INSTALL.md). The program is a single Python file. Its reference data live in a separate local bundle. No other project scripts or user home directories are required.

[Download the model bundle](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands/islands-models-20261219.tar.gz) · [SHA-256 checksum](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands/islands-models-20261219.tar.gz.sha256)

The archive contains the profile ZIP, family lists, manifest and both system-model packages. Follow the [download and verification steps](INSTALL.md#2-download-the-model-bundle) before running the tool.

## NZ_AP046305.1 results

[View HTML report on NCBI FTP](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands/NZ_AP046305.1.html) · [Download from GitHub](https://github.com/NLM-DIR/deepclust-retrieval/raw/refs/heads/main/defense-islands/NZ_AP046305.1.html) · [Report source](NZ_AP046305.1.html) · [Browse the preserved files](results/NZ_AP046305.1/)

The report shows each changed island. The chromosome-only run recovered **all 101 reference seeds** and added one at gene 2286. Of 70 reference islands, 61 matched exactly, one gained a seed with unchanged boundaries, seven shortened and one split into two. The fresh run produced 71 islands containing 327 genes.

The original Perl scripts and Python both retained gene 3804 for arCOG00751 on this chromosome. That direct check covered one family. The reason the archived candidate table lacks the match remains unresolved.

| Result | File |
|---|---|
| [Reference islands](results/NZ_AP046305.1/reference.islands.tsv) | `reference.islands.tsv` |
| [Fresh islands](results/NZ_AP046305.1/islands.tsv) | `islands.tsv` |
| [Gene annotations](results/NZ_AP046305.1/annotations.tsv) | `annotations.tsv` |
| [arCOG domains](results/NZ_AP046305.1/ArchProt.csv) | `ArchProt.csv` |
| [DefenseFinder genes](results/NZ_AP046305.1/defense_finder_genes.tsv) | `defense_finder_genes.tsv` |
| [Compare islands](results/NZ_AP046305.1/comparison.islands.tsv) | `comparison.islands.tsv` |
| [Compare loci](results/NZ_AP046305.1/comparison.loci.tsv) | `comparison.loci.tsv` |
| [Summary statistics](results/NZ_AP046305.1/summary.json) | `summary.json` |
| [Perl verification](results/NZ_AP046305.1/normalized_comparison.tsv) | `normalized_comparison.tsv` |
| [Checksums](results/NZ_AP046305.1/SHA256SUMS) | `SHA256SUMS` |

From the [results directory](results/NZ_AP046305.1/), run `sha256sum -c SHA256SUMS` to verify the nine data files.

## NZ_AP046306.1 results

[View HTML report on NCBI FTP](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands/NZ_AP046306.1.html) · [Download from GitHub](https://github.com/NLM-DIR/deepclust-retrieval/raw/refs/heads/main/defense-islands/NZ_AP046306.1.html) · [Report source](NZ_AP046306.1.html) · [Browse the preserved files](results/NZ_AP046306.1/)

All **3,978 ordered coding loci** and **3,967 distinct protein sequences** matched the archive for *Promethearchaeum syntrophicum* MK-D3. The chromosome-only run recovered all 106 reference seeds and added gene 2294. Of 74 reference islands, 65 matched exactly, one gained that seed without changing length, seven shortened and one split in two. The fresh run produced 75 islands containing 346 genes.

Replaying the grouping code with the archived seed and boundary lists recovered all 74 original ranges. Nine new housekeeping calls fell inside eight reference islands. One was `WP_147661563.1` at gene 3888, the same protein that shortened an island at gene 3804 on NZ_AP046305.1.

| Result | File |
|---|---|
| [Reference islands](results/NZ_AP046306.1/reference.islands.tsv) | `reference.islands.tsv` |
| [Fresh islands](results/NZ_AP046306.1/islands.tsv) | `islands.tsv` |
| [Gene annotations](results/NZ_AP046306.1/annotations.tsv) | `annotations.tsv` |
| [arCOG domains](results/NZ_AP046306.1/ArchProt.csv) | `ArchProt.csv` |
| [DefenseFinder genes](results/NZ_AP046306.1/defense_finder_genes.tsv) | `defense_finder_genes.tsv` |
| [Compare islands](results/NZ_AP046306.1/comparison.islands.tsv) | `comparison.islands.tsv` |
| [Compare loci](results/NZ_AP046306.1/comparison.loci.tsv) | `comparison.loci.tsv` |
| [Summary statistics](results/NZ_AP046306.1/summary.json) | `summary.json` |
| [Checksums](results/NZ_AP046306.1/SHA256SUMS) | `SHA256SUMS` |

From the [results directory](results/NZ_AP046306.1/), run `sha256sum -c SHA256SUMS` to verify the eight data files.

## NZ_AP043858.1 results

[View HTML report on NCBI FTP](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands/NZ_AP043858.1.html) · [Report source](NZ_AP043858.1.html) · [Browse the preserved files](results/NZ_AP043858.1/)

*Haloarchaeobius amylolyticus* JCM 18642 had identical ordered coding annotations and protein sequences in both inputs. The chromosome-only analysis retained **all 25 seeds**. Of 23 reference islands, 21 matched exactly. Two new boundaries shortened islands, reducing total island membership from 64 genes to 58.

| Reference gene order | Fresh gene order | Fresh boundary |
|---|---|---|
| 2564–2559 | 2559 alone | 2560 · [WP_267642060.1](https://www.ncbi.nlm.nih.gov/protein/WP_267642060.1) · arCOG01981 |
| 2556–2551 | 2555–2551 | 2556 · [WP_267642055.1](https://www.ncbi.nlm.nih.gov/protein/WP_267642055.1) · arCOG03242 |

Rebuild this report from the saved tables with the verification notes supplied on standard input.

```bash
python3 generate_report.py \
  --results results/NZ_AP043858.1 \
  --data-base 'https://github.com/NLM-DIR/deepclust-retrieval/blob/main/defense-islands/results/NZ_AP043858.1' \
  --output NZ_AP043858.1.generated.html \
  --notes /dev/stdin <<'JSON'
{
  "organism": "Haloarchaeobius amylolyticus JCM 18642",
  "verification": "All 3,546 ordered coding loci and 3,544 distinct protein sequences matched the archive. The fresh search used 13,105 arCOG profiles against this chromosome alone and ran DefenseFinder on the ordered proteins. The chromosome is circular and grouping was linear. A boundary at 2560 left only the seed at 2559 in its island. A boundary at 2556 shortened the other island by one gene."
}
JSON
```

## NZ_AP046305.1 from nucleotide FASTA alone

[WP_147663042.1 start analysis](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands/WP_147663042.1_v2.html) · [New two-gene island](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands/WP_147663042.1_v2.html#island) · [Report source](WP_147663042.1.html)

The 166-aa Pyrodigal translation matches [GenBank BHS54684.1](https://www.ncbi.nlm.nih.gov/protein/BHS54684.1) at the same MK-D2 locus. Homologs support the 28-residue extension relative to [RefSeq WP_147663042.1](https://www.ncbi.nlm.nih.gov/protein/WP_147663042.1). The longer protein passed the arCOG00719 threshold, giving the block at 1,562,145–1,563,014 its only seed.

[View HTML report on NCBI FTP](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands/NZ_AP046305.1_fasta.html) · [Report source](NZ_AP046305.1_fasta.html) · [Download comparison tables](results/NZ_AP046305.1_fasta/) · [Comparison script](compare_fasta.py)

The MK-D2 FASTA run used the same 4,325,792 bases with only the nucleotide ID in the header. Pyrodigal 3.3.0 predicted 3,904 coding loci using metagenomic models restricted to code 11. The predicted proteins formed a new chromosome-only search index. No native CDSs, public protein IDs or previous seed calls entered prediction. The baseline is the [previous native CDS run](results/NZ_AP046305.1/islands.tsv).

| Measure | Native CDSs | FASTA only |
|---|---:|---:|
| Coding loci | 3,894 | 3,904 |
| Seed genes | 102 | 101 |
| Islands | 71 | 73 |
| Genes within islands | 327 | 331 |

Both calls agreed on coordinates and strand at 3,282 genes. Another 538 genes had the same unique stop and strand with a changed start. Of the original 102 seed loci, 86 matched exactly and 14 were retained at a different start. Two native seeds had no paired prediction, [WP_147661445.1](https://www.ncbi.nlm.nih.gov/protein/WP_147661445.1) and [WP_147661458.1](https://www.ncbi.nlm.nih.gov/protein/WP_147661458.1). The FASTA run added a seed at predicted gene 1473.

Of 71 native islands, 52 had the same nucleotide span and 38 had exactly the same members and seed marks by coordinate. Allowing the changed-start pairs gave 56 islands with the same gene membership. Two native islands overlapped two predicted islands each. One island on either side had no overlap.

| Native order | FASTA order | Observed result |
|---|---|---|
| 3812–3805 | 3822–3815 | Same eight genes and both seeds |
| 3801–3797 | 3811–3807 | Five genes retained. The predicted counterpart of [WP_497583688.1](https://www.ncbi.nlm.nih.gov/protein/WP_497583688.1) starts 21 bases earlier |
| 3788–3787 | 3798–3797 | Two paired genes and a shorter span |
| 3734–3733 | 3744–3743 | Same two genes and seed |

### Rebuild the FASTA comparison

Run this from `defense-islands/` with Python 3.11. Keep `generate_report.py` next to `compare_fasta.py`. The following command reads the saved tables and creates a new directory and HTML file. It runs offline and does not repeat gene prediction. For a fresh pair of results, supply the corresponding annotation and island directories, the predicted domain table in the predicted directory, the DefenseFinder gene table and the correct data links. Both runs must use the same nucleotide sequence, accession and linear coordinates. The script checks accession and order. Sequence identity must be verified from the original FASTAs.

```bash
python3 compare_fasta.py \
  --native results/NZ_AP046305.1 \
  --predicted results/NZ_AP046305.1_fasta \
  --finder-genes results/NZ_AP046305.1_fasta/defense_finder_genes.tsv \
  --output NZ_AP046305.1_fasta.generated \
  --html NZ_AP046305.1_fasta.generated.html \
  --data-base 'https://github.com/NLM-DIR/deepclust-retrieval/blob/main/defense-islands/results/NZ_AP046305.1_fasta' \
  --native-base 'https://github.com/NLM-DIR/deepclust-retrieval/blob/main/defense-islands/results/NZ_AP046305.1' \
  --note 'The FASTA prediction used only the unchanged 4,325,792 nucleotide sequence of MK-D2 with an ID-only header. Pyrodigal 3.3.0 ran in metagenomic mode with code 11. Both chromosome-only analyses used the same 13,105 arCOG profiles, DefenseFinder settings, automatic seeds and linear grouping. The native baseline is the previous chromosome-only result.'
```

[Gene comparison](results/NZ_AP046305.1_fasta/comparison.loci.tsv) uses unique exact coordinates and strand first, then unique same-stop and strand pairs. Unpaired genes remain separate. The [island comparison](results/NZ_AP046305.1_fasta/comparison.islands.tsv) reports each span overlap and retains unmatched islands. Gene orders belong to their individual runs. The [summary](results/NZ_AP046305.1_fasta/summary.json) counts each native island once per measure.

## Generate an HTML comparison

Use [generate_report.py](generate_report.py) with Python 3.11 and its standard library. From `defense-islands/`, render either saved comparison to a new file. The commands below use relative links so you can open the report directly from this checkout.

```bash
python3 generate_report.py \
  --results results/NZ_AP046305.1 \
  --data-base results/NZ_AP046305.1 \
  --output NZ_AP046305.1.generated.html

python3 generate_report.py \
  --results results/NZ_AP046306.1 \
  --data-base results/NZ_AP046306.1 \
  --output NZ_AP046306.1.generated.html
```

For a report hosted separately from the data, set `--data-base` to the HTTPS directory containing the tables, such as `https://github.com/NLM-DIR/deepclust-retrieval/blob/main/defense-islands/results/NZ_AP046306.1`. The output path must be new. The generator runs offline, embeds its styles and links versioned protein accessions to NCBI.

The input directory must contain one chromosome comparison with matching gene orders. It needs `SHA256SUMS` covering `reference.islands.tsv`, `islands.tsv`, `annotations.tsv`, `ArchProt.csv`, `defense_finder_genes.tsv`, `comparison.islands.tsv`, `comparison.loci.tsv` and `summary.json`. The optional `normalized_comparison.tsv` is linked when listed. A prediction directory alone lacks the reference and comparison tables.

The generator verifies checksums, matches islands by shared gene positions and checks the summary against the tables. Expand **All island ranges** to see seed proteins for every range. A boundary inside a reference island identifies where grouping changed. The report cannot determine why an upstream assignment changed.

To include separately verified context, pass `--notes notes.json` with either or both of these plain-text fields. The two original reports contain additional hand-written analysis.

```json
{
  "organism": "Promethearchaeum syntrophicum MK-D3",
  "verification": "All 3,978 ordered coding loci matched the archive."
}
```

Run `python3 -B -m unittest -v test_generate_report` to test the renderer against the saved comparisons without writing reports.

## Run

Run from this directory with the environment activated and `islands.local.json` configured as described in the installation guide. Use a **new directory** for each output. Its parent must already exist. Set `DB` to the prefix of a **full indexed protein database** as described in [installation](INSTALL.md#4-prepare-the-search-database). The public model archive contains no target protein database. Matching an earlier analysis requires the same target population and order, reporting limits and DefenseFinder input batch.

### Unannotated nucleotide FASTA

```bash
python islands.py --config islands.local.json \
  --database "$DB" --add-input-proteins \
  --fasta contigs.fna --out-dir runs/contigs
```

This route predicts genes on every record. `--add-input-proteins` indexes missing sequences alongside the full database. An existing identifier with a different sequence stops the run. Use the same command for nucleotide FASTA exported from LOGAN, IMG or MGnify. It does not require a GFF file or a protein accession.

### NCBI nucleotide accession only

```bash
python islands.py --config islands.local.json \
  --database "$DB" --nucleotide NZ_AP046305.1 --out-dir runs/native
```

Supply only the versioned nucleotide accession. With network access, the program fetches the full GenBank flat file via NCBI EFetch (`db=nuccore`, `rettype=gbwithparts`, `retmode=text`). It reads the DNA and CDS features together. Each qualifying CDS provides its native `/protein_id` and `/translation`, with `/locus_tag` and `/product` when present. If there are no CDSs with protein IDs, the program runs Pyrodigal.

The program writes `nucleotide.fna`, `proteins.faa`, `ordered.faa` and the annotation and island tables. You do not need a separate GenBank file, gene table, GFF or protein FASTA. See the [annotated record example](ALGORITHM.md#b-ncbi-accession-only).

### Optional rerun from saved outputs

```bash
python islands.py --config islands.local.json \
  --database "$DB" --gene-table runs/native/annotations.tsv \
  --protein-fasta runs/native/proteins.faa --out-dir runs/reanalysis
```

This reuses gene order and sequences. It recalculates the assignments and islands. Old seed and island columns are ignored.

For a clean run start from nucleotide data, with the full reference database and models. Run both external searches. Keep earlier results separate until the new outputs have been saved and hashed.

For diagnostic replays only, `--profile-paths DIR` reads one `FAMILY.p.tab` file per listed arCOG in place of PSI-BLAST. It cannot be combined with `--add-input-proteins`. The option `--finder-genes FILE` reads existing DefenseFinder calls for the input loci in place of a fresh system search. The program checks IDs and lengths. Verify the source database and batch independently before interpreting a replay.

For all routes, add `--circular` to join island blocks across the origin. The default is linear even for a circular GenBank record. The flag applies to every contig in the run. Use separate runs for different topologies.

## Read the results

| File | Contents |
|---|---|
| `islands.tsv` | Eight-column table with descending gene order within each block. A row beginning with `===` closes the preceding block. |
| `annotations.tsv` | All loci, first arCOG, DefenseFinder membership, seed, boundary, island anchor and edge status. |
| `proteins.faa` | One sequence per protein ID. |
| `ordered.faa` | One sequence per locus, including repeated accessions, for DefenseFinder. |
| `ArchProt.csv` | All accepted domains, including additional domains beyond the first one. |
| `results/ordered_defense_finder_genes.tsv` | DefenseFinder system-associated gene calls. The same directory contains systems and HMM matches. |
| `profiles.jsonl`, `paths.tsv` | Input fingerprints and retained alignments per profile, then candidate domain paths. |
| `settings.json`, `defensefinder.log` | Run options, resolved paths, DefenseFinder invocation and log. Keep these private because they can contain local paths. |

Fresh runs retain the DefenseFinder index and any additional BLAST volume. The full database stays in place. A run can take hours and DefenseFinder can create thousands of temporary files. Use a writable filesystem with adequate space and inodes. A failed run can leave partial outputs. The CLI refuses to overwrite or resume a directory. Treat a successful exit and the final tables as the completion signal.

## Verify a completed run

The replay check reads a real run and the local model bundle. It checks the protein FASTA and either the alignment hashes or the retained path digests, reconstructs domain assignments, recalculates islands from the DefenseFinder genes, verifies closing rows and compares the island TSV byte for byte. It runs no new sequence searches. Pass `--circular` if used in the original run.

```bash
run=runs/native
python test_islands.py --config islands.local.json \
  --gene-table "$run/annotations.tsv" --protein-fasta "$run/proteins.faa" \
  --finder-genes "$run/results/ordered_defense_finder_genes.tsv" \
  --checkpoint "$run/profiles.jsonl" --paths "$run/paths.tsv" \
  --domains "$run/ArchProt.csv" --islands "$run/islands.tsv"
```

This checks computational consistency. Biological interpretation still depends on the reference families, model releases, protein calls and search context.
