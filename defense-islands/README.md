# Defense islands

`islands.py` finds defense islands in one prokaryotic genome or a collection of nucleotide contigs. It assigns arCOG domains with PSI-BLAST, runs DefenseFinder on proteins in gene order, and reports every stretch between housekeeping genes that contains at least one defense seed. There is no fixed flank length and no manual seed list.

**Full pipeline guide** · [Download the PDF](PIPELINE.pdf) · [Read on GitHub](ALGORITHM.md)

The guide covers installation, model data, the three input routes, search parameters, island boundaries, output formats and how to investigate differences in gene counts. For setup alone, see [installation](INSTALL.md). The program is a single Python file. Its reference data live in a separate local bundle. No other project scripts or user home directories are required.

[Download the model bundle](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands/islands-models-20261219.tar.gz) · [SHA-256 checksum](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands/islands-models-20261219.tar.gz.sha256)

The archive contains the profile ZIP, family lists, manifest and both system-model packages. Follow the [download and verification steps](INSTALL.md#2-download-the-model-bundle) before running the tool.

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
