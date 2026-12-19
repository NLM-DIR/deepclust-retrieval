# Defense island pipeline

## From nucleotide sequence to defense islands

**What the program reports.** For each contig, `islands.py` finds consecutive runs of genes between housekeeping boundaries. It keeps a run if at least one gene is a defense seed. Every gene in that run appears in the island table. The length is the number of included genes.

> To explain a change in length, compare the boundary calls on either side of the seeds. Changing a seed inside an existing island can change the island identifier while leaving the length unchanged.

### Where the evidence comes from

| Stage | Action | Main result |
|---|---|---|
| 1. Read | Read nucleotide FASTA, fetch a nucleotide record or reuse saved genes. | One ordered list per contig |
| 2. Translate | Keep native CDS translations or predict proteins with Pyrodigal. | Protein and locus FASTAs |
| 3. Detect systems | Run DefenseFinder on proteins in genomic order. | System membership by locus |
| 4. Assign families | Search arCOG profiles against the full reference protein database with PSI-BLAST. | Domains by protein ID |
| 5. Classify | Combine the first domain, family lists and system calls. | Seeds, boundaries and neighbors |
| 6. Group | Split at excluded genes and discard runs without a seed. | Annotated loci and island table |

### Choose the file that answers your question

**Where are the islands?** Open `islands.tsv`. Start at a gene row and read down to the next `===` row. That row closes the block above it.

**Why did an island stop there?** Open `annotations.tsv`. It includes the intervening genes omitted from the island table. Inspect `excluded_negative`, `first_arCOG` and `defensefinder` for the adjacent loci.

**Which domains support the call?** Find the protein accession in field 3 of `ArchProt.csv`. For system evidence, look up the locus in the DefenseFinder genes table.

### Scope

This guide describes the standalone [Python implementation](https://github.com/NLM-DIR/deepclust-retrieval/blob/main/defense-islands/islands.py). It uses automatic seeds. It accepts nucleotide records or saved gene calls. Protein-to-contig discovery, manual seed lists, HHsearch and fixed flank windows are outside this workflow.

## Install the software

Work inside the `defense-islands/` directory of [deepclust-retrieval](https://github.com/NLM-DIR/deepclust-retrieval/tree/main/defense-islands). The examples assume a Linux shell with Conda and a writable working directory. Commands in this guide use the files in that directory.

### Create the environment

```bash
conda create -n defense-islands --override-channels \
  -c conda-forge -c bioconda python=3.11 pip blast=2.17.0 hmmer=3.4
conda activate defense-islands
python -m pip install -r requirements.txt
python -m pip check
```

| Component | Version in the example | Purpose |
|---|---|---|
| Python and Biopython | 3.11 and 1.81 | Input records, identifiers and pipeline logic |
| Pyrodigal | 3.3.0 | Predict and translate genes in unannotated DNA |
| NCBI BLAST+ | 2.17.0 | Build, verify and search a protein database |
| DefenseFinder | 3.0.0 | Identify defense systems in ordered proteins |
| MacSyFinder | 2.1.4 | Evaluate system models and gene organization |
| HMMER and PyHMMER | 3.4 and 0.12.0 | Profile search components for system detection |

### Check the environment

```bash
python -c 'import Bio, pyrodigal, pyhmmer, macsypy, defense_finder'
makeblastdb -version
blastdbcmd -version
psiblast -version
hmmsearch -h | head -n 3
defense-finder version
python islands.py --help
```

The Python package pins are in `requirements.txt`. Pip resolves transitive dependencies. Existing installations can also be used. The executable paths and the environment passed to DefenseFinder must point to working installations.

> The software installation does not supply the project’s arCOG alignments or family lists. Download the matching reference bundle in the next step.

### Plan storage

Choose a new output directory under an existing writable parent. Keep the reference bundle separate from job output. DefenseFinder can create thousands of intermediate files before normal cleanup. The program retains the BLAST database and checkpoint. Large analyses can run for hours.

## Download the model bundle

[Download the model bundle](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands/islands-models-20261219.tar.gz) · [SHA-256 checksum](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands/islands-models-20261219.tar.gz.sha256)

The 2026-12-19 release is 248 MB compressed. It contains 2,610 files and occupies about 540 MB after extraction. Allow space for both copies. Start from a fresh project directory with curl, GNU tar and sha256sum.

```bash
base=https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands
file=islands-models-20261219.tar.gz
mkdir -p data && (
  cd data &&
  curl -fSLO "$base/$file" &&
  curl -fSLO "$base/$file.sha256" &&
  sha256sum -c "$file.sha256" &&
  tar -xzf "$file" --keep-old-files -C .. &&
  cd islands &&
  sha256sum --check --quiet SHA256SUMS
) && export ISLANDS_DATA="$PWD/data/islands"
```

Stop on error. The first check verifies the archive and the second verifies its contents. The expected archive SHA-256 is

```text
d889c2f93ec65dfe39a0f2ce2a9ff9ad80212d3740c492ccb32e0726c5597bc1
```

### Contents of data/islands/

| File or directory | Purpose |
|---|---|
| `models.json` | Manifest. Its data paths must resolve inside the bundle. |
| `arcog.zip` | 13,105 aligned FASTAs, read directly from the ZIP. Each member has a consensus first, equal aligned row lengths and a name like `arCOG11399.FASTA`. |
| `arcog.lst` | Unique ordered profile IDs without extensions. Each ID is `arCOG` followed by five digits. |
| `arCOGs_defense.lst` | One defense family ID per line. Blank lines and comment lines starting with # are allowed. |
| `arCOGs_house_keeping.lst` | The corresponding boundary families, one ID per line. |
| `defimo/` | Unpacked CasFinder and DefenseFinder models, release 3.1.0. Preserve the bundled license and citation files. |

If you already have the verified bundle, set `ISLANDS_DATA` to the absolute path of the folder containing `models.json`. The manifest’s release field records provenance. Use the checksums to verify the actual files.

## Configure a run

Start in the project directory with the environment active and `ISLANDS_DATA` exported. The following command copies the example settings into a new JSON file, inserts absolute tool paths and connects the local bundle. It refuses to overwrite an existing configuration.

```bash
python - <<'PY'
import json, os, shutil
from pathlib import Path

cfg = json.loads(Path("islands.example.json").read_text())
bundle = Path(os.environ["ISLANDS_DATA"])
cfg["model_config"] = str((bundle / "models.json").resolve(strict=True))
for key, command in [("makeblastdb", "makeblastdb"),
                     ("blastdbcmd", "blastdbcmd"),
                     ("psiblast", "psiblast"),
                     ("defensefinder", "defense-finder")]:
    path = shutil.which(command)
    if not path:
        raise SystemExit(f"Missing {command}")
    cfg[key] = os.path.abspath(path)
for command in ("hmmsearch", "macsyfinder"):
    if not shutil.which(command):
        raise SystemExit(f"Missing {command}")
cfg["defensefinder_path"] = os.environ["PATH"]
with open("islands.local.json", "x") as f:
    json.dump(cfg, f, indent=2)
PY
mkdir -p runs
```

### Resources and paths

| Setting | Meaning |
|---|---|
| `model_config` | Path to the model manifest. Relative paths resolve from the run configuration’s directory. |
| `workers` | Number of concurrent PSI-BLAST profile jobs. The example uses four, each with one thread. |
| `defensefinder_workers` | Number of DefenseFinder workers. The example uses four. The stages run sequentially. |
| `defensefinder_path` | Executable search path passed to DefenseFinder. Include the correct MacSyFinder and HMMER directories. |

### Before launching

The program validates executable paths, profile IDs, model paths and numerical settings. It creates the output directory once and writes `settings.json`. Keep local configuration, input data and run files private. Settings may contain local filesystem paths.

## Choose one input route

Set `DB` to your full BLAST database prefix. The next database section explains how to build it. Choose one command below.

### A. Unannotated nucleotide FASTA

```bash
python islands.py --config islands.local.json \
  --database "$DB" --add-input-proteins \
  --fasta contigs.fna --out-dir runs/contigs
```

Use this for local FASTA from any source, including LOGAN, IMG and MGnify. The first token of each header is the contig ID. Use unique IDs, nonempty records and DNA sequences. No GFF file is required. This route always predicts genes and leaves the assembly field empty.

### B. NCBI accession only

```bash
python islands.py --config islands.local.json \
  --database "$DB" --nucleotide NZ_AP046305.1 \
  --out-dir runs/native
```

The accession identifies the query genome. Python calls [NCBI EFetch](https://www.ncbi.nlm.nih.gov/books/NBK25499/) with `db=nuccore`, `rettype=gbwithparts` and `retmode=text`. This returns a GenBank flat file with both FEATURES and the DNA sequence. An abbreviated CDS from this record looks like this.

```text
     CDS             complement(4227095..4229464)
                     /locus_tag="AC6H68_RS19325"
                     /protein_id="WP_147661566.1"
                     /translation="..."
```

The translation has 789 amino acids, shortened here for display. Biopython reads these fields automatically. The program saves `nucleotide.fna` and creates the protein FASTAs. No separate annotation or protein files are needed. One accession retrieves one nucleotide record.

### C. Optional rerun from saved outputs

```bash
python islands.py --config islands.local.json \
  --database "$DB" --gene-table runs/native/annotations.tsv \
  --protein-fasta runs/native/proteins.faa \
  --out-dir runs/reanalysis
```

The tab-separated header must contain `contig_id`, `gene_order`, `protein_id`, `locus_tag`, `assembly`, `start`, `end`, `strand` and `product`. Assembly may be blank and must be consistent. Gene order must start at 1 on each contig, increase without gaps and agree with coordinates. Supply exactly one protein sequence per distinct ID. Previous family, seed and island calls are ignored.

> All routes use linear grouping unless you add `--circular`. The flag applies to every contig in the run, even when the GenBank topology says otherwise. Run mixed topologies separately.

## Build the gene and protein records

### Select the genes

For the NCBI route, the program reads the downloaded GenBank record in memory. It counts only CDS features with a `/protein_id` qualifier, reads the protein sequence from `/translation`, and keeps the locus tag and product when present. Other features do not consume an order number. A multipart CDS occupies one row with its outer genomic coordinates.

If no CDS has a protein ID, use the same prediction procedure as for raw DNA. If an individual retained CDS lacks a translation, stop with an error. The program also stops on inconsistent translations for the same protein ID, unsupported remote locations or an unknown strand.

For unannotated DNA, Pyrodigal uses metagenomic mode with models restricted to genetic code 11. It translates each prediction and removes terminal stop symbols. The generated ID `contig_order` serves as both protein ID and locus tag. The program stops if no proteins are predicted across the entire input.

### Number and identify loci

Sort each contig by increasing genomic start and then end. Coordinates are 1-based and inclusive on either strand. Order starts at 1. The minus strand does not reverse the numbering. Saved annotations must already satisfy this ordering.

| Identifier | Example | Meaning |
|---|---|---|
| Nucleotide | `NZ_AP046305.1` | Versioned chromosome or contig |
| Gene order | `3807` | Position among retained coding genes on this contig |
| Ordered locus | `NZ_AP046305.1_3807` | Key used by DefenseFinder |
| Tag | `AC6H68_RS19325` | Native locus tag when available |
| Protein | `WP_147661566.1` | Key used for arCOG assignments |

The island locus ID joins the ordered locus and the tag with a vertical bar. A missing tag leaves the suffix empty. Changing the CDS selection or prediction method can change gene order, even if a sequence is unchanged.

### Prepare two FASTAs

**`proteins.faa`** has one entry per distinct protein ID. Two different IDs with identical sequences remain distinct. **`ordered.faa`** has one entry per genomic locus in order, including repeated copies of a protein. Each entry uses its ordered locus ID.

> A protein family call can be shared by multiple copies. A system call belongs to one specific locus. Keep both keys when joining results.

## Verify the database and detect systems

### Supply the complete target collection

The model bundle excludes the target database. For a fresh index use the full reference FASTA in its original order. Set `DB` before running any input command. Here `$run` denotes the new output directory.

```bash
DB="$PWD/ArchProt"
makeblastdb -in ArchProt.fsa -dbtype prot -parse_seqids -out "$DB"
blastdbcmd -db "$DB" -dbtype prot -info
```

Python verifies all input accessions and sequences by indexed lookup. Missing IDs require `--add-input-proteins`, which builds an additional volume and searches both together. Conflicting sequences stop the run. Adding proteins changes the ranking population.

### Run DefenseFinder

```bash
defense-finder run --db-type gembase \
  --models-dir "$ISLANDS_DATA/defimo" \
  --workers 4 --coverage 0.4 --index-dir "$run" \
  --out-dir "$run/results" --skip-model-version-check \
  "$run/ordered.faa"
```

The example uses the configured model directory and coverage value. The wrapper sets the working directory, home directory and temporary directory to the run directory for this process. It records the command and program output in `defensefinder.log`.

### Read the three result tables

| Table suffix under `results/` | Interpretation |
|---|---|
| `_defense_finder_genes.tsv` | Source of seed calls. Check `hit_id`, `replicon` and `hit_seq_len` against the ordered FASTA. Collapse duplicate locus IDs. |
| `_defense_finder_systems.tsv` | System-level evidence for interpretation. |
| `_defense_finder_hmmer.tsv` | Individual profile matches for diagnosis. A match here alone does not mark a seed. |

The expected prefix is `ordered`. The resulting set of ordered locus IDs has priority during classification. A locus in this set becomes a seed even if its first arCOG belongs to the housekeeping list.

## Search arCOG profiles with PSI-BLAST

**Search direction matters.** Each arCOG supplies the query. Search the full population and keep input proteins only after ranking. The historical index contained 15,424,150 proteins and 4,337,221,891 residues. Python reads the aligned FASTA for each listed family from the ZIP and sends query data to standard input.

### Two queries per eligible family

1. Strip gaps and unsupported symbols from the first alignment row to obtain the consensus query. Run PSI-BLAST with `-query -`.
2. When the alignment contains more than two rows, run a second search using `-in_msa - -ignore_msa_master -threshold 9`. The first row is the master. The remaining rows contribute to the profile.
3. Use the installed single-iteration default for both searches. Pool their retained high-scoring segment pairs, called HSPs. A profile search may report that it uses standard composition statistics.

### Length-dependent thresholds

Let **L** be the number of amino acids in the cleaned consensus. **T** is the final path threshold and **P** is the preliminary segment threshold.

```text
T = evalue × (300 / L)^q300
P = T × 10^prun
PSI-BLAST reporting E-value = 10 × P
```

| Example setting | Value | Effect |
|---|---|---|
| `evalue`, `q300`, `prun` | 0.0001, 2, 3 | At L = 300, T = 0.0001 and P = 0.1. The BLAST reporting threshold is 1. |
| `dbsize` | 20,000,000 | Effective database length in residues. This does not change the actual proteins searched. |
| `maxb` | 10,000 | Each query passes twice this value to `-max_target_seqs`, giving 20,000 targets per query. |
| `seg`, `composition` | no, d | Low-complexity masking and requested composition statistics. |
| `threshold` | 9 | Word threshold for the alignment-based query. |

### Retain and check hits

Keep segments with E ≤ P. Require positive scores and coordinates within the profile and protein. Bound extremely small E-values below by 10⁻²⁰⁰. Each checkpoint entry records the family, the alignment digest and retained HSPs. Parallel jobs can finish out of order. The program assembles results in profile-list order before processing.

## Convert alignments into domains

A path groups segments that follow the same order in a profile and protein. The program builds candidate paths first, then resolves competition between families on the same protein.

### 1. Build compatible paths

Group HSPs by profile, protein and their lengths. Starting with the highest bit score, accept a segment when its starts are in the same relative order on both sequences and its overlap with every accepted segment is at most `othr` (0.25) of the shorter respective span on each sequence.

Trim small overlaps in proportion to bit-score density and scale the affected scores to the retained lengths. If the next start minus the previous end exceeds `lgap` (1,500) on either side, retain only the strongest segment of that chain. Remove alternatives overlapping the selected protein path beyond the allowed fraction. Repeat to find other copies.

### 2. Score and filter each path

Sum the retained scores and take the minimum segment E-value. Round scores to one decimal and E-values to three significant digits. A side is incomplete when coverage is below `cthr` (0.75) or a terminal or internal gap exceeds the smaller of `mind` (60) and half the length of the shorter sequence.

| Match code | Profile | Protein |
|---|---|---|
| 0 | Complete | Complete |
| 1 | Complete | Incomplete |
| 2 | Incomplete | Complete |
| 3 | Incomplete | Incomplete |

The special case of identical family and protein IDs uses code −1. Write all candidate paths to `paths.tsv`. Retain candidates with code ≤ `mcod` (3) and rounded E ≤ T.

### 3. Resolve competition

Rank by decreasing score, increasing code and decreasing aligned protein length. Reject a candidate when overlap with a retained path exceeds `pthr` (0.333) of the shorter aligned protein length. Sum actual segment intersections.

In mode 0, project unmatched profile ends and internal gaps onto available protein residues for codes 0 and 1. Split internal extensions by neighboring profile span lengths. Resolve overlaps and short gaps by score density. Suppress a segment’s weight when at least half of it overlaps and less than half of the other segment overlaps. Smooth within the smaller of 60 residues and half the protein length. Merge contiguous pieces and repeat without extending again until paths are disjoint.

## Classify genes and delimit islands

### Use the first domain

Sort resolved domains by protein ID and then position on the protein. Write every retained domain to `ArchProt.csv`. For classification use the first row for that protein. A stronger downstream domain can remain in the CSV without determining the locus classification. An unassigned protein has a blank first arCOG.

### Apply the first matching rule

| Order | Condition | Consequence |
|---|---|---|
| 1 | DefenseFinder includes this ordered locus in its genes table. | Seed. Include it and mark `+`. |
| 2 | The first arCOG is in the housekeeping list. | Boundary. Stop the block and omit this gene. |
| 3 | The first arCOG is in the defense list. | Seed. Include it and mark `+`. |
| 4 | None of the above. | Neighbor. Include only in a block with a seed. |

If a family occurs in both lists, rule 2 takes priority over rule 3. A DefenseFinder call still takes precedence over both.

### Walk each contig

1. Traverse in ascending gene order. Collect all genes between successive excluded boundaries. Never cross into another contig.
2. Keep each maximal block containing at least one seed. Discard seedless blocks. Multiple seeds in a block share one island. There is no flank parameter.
3. On a linear contig, flag a retained block touching either end as partial. On a circle, start after one boundary and traverse one lap. If no boundary exists, a circle with seeds yields one partial island containing every gene.
4. Emit the blocks in reverse traversal order. Inside each block list genes in descending order, wrapping across the origin if needed. Mark each seed and close the block with its count and the lowest-numbered seed locus.

> On a linear contig with excluded boundaries at orders B and C, where B < C, the number of internal genes is C − B − 1. The two excluded genes do not count. This is a gene count, independent of nucleotide spacing or strand.

## Read the eight-column island table

The first line is the header. Every subsequent line has exactly eight tab-separated fields. Preserve trailing tabs. A closing line belongs to the genes above it, even when an excerpt starts with that line.

| Field | Gene row | Closing row |
|---|---|---|
| 1 | Ordered locus ID, vertical bar and locus tag | `===` |
| 2 | Inclusive nucleotide coordinates `start..end` | Locus ID of the lowest-order seed |
| 3 | Coding strand, `+` or `-` | Number of genes in this block |
| 4 | Assembly accession or empty | Same assembly field |
| 5 | Nucleotide accession or contig ID | Same contig field |
| 6 | Gene order on the contig | Empty |
| 7 | Protein accession or generated ID | Empty |
| 8 | `+` for a defense seed, otherwise empty | Empty |

The historical column 8 heading refers to an original input protein. This implementation marks automatic defense seeds. The protein ID in field 7 is an output. The plus sign in field 3 refers only to DNA strand.

### Worked example with two adjacent seeds

Suppose orders 3808 and 3807 are seeds. With excluded boundaries at 3813 and 3802, the output starts at 3812 and ends at 3803. Both seeds are marked. The closing row names 3807 and reports 10 genes.

```text
Order    3813 3812 3811 3810 3809 3808 3807 3806 3805 3804 3803 3802
Case A     B    .    .    .    .    +    +    .    .    .    .    B
Case B     B    .    .    .    .    +    +    .    .    B    .    B
```

Here B is a boundary, + is a seed and a dot is a neighbor. In case B, a new boundary at 3804 shortens the island to 3812 through 3805. It contains eight genes. Gene 3803 lies in a separate seedless block and disappears too.

> In both cases the anchor is 3807. Compare the full set of included locus IDs before using the anchor as a key. The same anchor can identify blocks of different sizes.

## Trace the intermediate files

### Gene annotations

`annotations.tsv` includes every retained locus in ascending order, including excluded boundaries. The first nine columns are the saved-gene input fields. The following columns explain classification and membership.

| Column | How to interpret it |
|---|---|
| `first_arCOG` | First domain in coordinate order. Blank when there is no accepted domain. |
| `defensefinder` | A plus sign indicates membership in the DefenseFinder gene calls. |
| `seed` | Final positive designation after applying precedence. |
| `excluded_negative` | A plus sign identifies an excluded housekeeping boundary. |
| `island` | Anchor locus of the containing block. Blank outside reported islands. |
| `partial` | A plus sign marks membership in a partial block. |
| `gene_source`, `topology_used` | Gene provenance and the linear or circular grouping choice. |

### Domains and paths

`ArchProt.csv` is a headerless, 14-field domain table. Fields 1, 2, 8 and 14 are empty. Field 3 is protein ID, 4 protein length, 5 protein span, 6 aligned protein length and 7 arCOG ID. Fields 9 through 13 contain match code, score, E-value, profile length and profile span. Within a span, `=` joins segments such as `1-50=80-120`. Values at or above 0.001 are printed to three decimal places in the CSV. Use the path table for more precision.

`paths.tsv` has no header. Its 11 fields are score, code, protein span, profile span, aligned protein length, aligned profile length, full protein length, full profile length, protein ID, family ID and E-value. It includes paths that fail later filters. The final protein span can change during reconciliation.

### Search records

`profiles.jsonl` begins with the search settings and SHA-256 digests for the protein FASTA, profile list and PSI-BLAST executable. Each later record contains one family ID, its alignment digest and the retained HSP lines. Those lines contain family ID, protein ID, both lengths, profile start and end, protein start and end, E-value and bit score.

Fresh runs retain `settings.json`, the ordered FASTA index, `defensefinder.log`, `results/` and any additional BLAST index. The full database remains external.

**Diagnostic reuse.** `--profile-paths DIR` reads one 11-field `FAMILY.p.tab` per profile. Its checkpoint stores source and selected-path hashes and the selected rows. This option excludes `--add-input-proteins`. The independent option `--finder-genes FILE` reuses a genes TSV for these loci. Neither route verifies the original search population.

## Verify a run and compare island lengths

### Replay the saved evidence

Use the same configuration, protein IDs and topology as the completed run. The input files in this example are all from the same output directory. Add `--circular` for a circular run.

```bash
run=runs/native
python test_islands.py --config islands.local.json \
  --gene-table "$run/annotations.tsv" \
  --protein-fasta "$run/proteins.faa" \
  --finder-genes "$run/results/ordered_defense_finder_genes.tsv" \
  --checkpoint "$run/profiles.jsonl" \
  --paths "$run/paths.tsv" --domains "$run/ArchProt.csv" \
  --islands "$run/islands.tsv"
```

Replay checks the FASTA, family list, search settings and alignment or selected-path hashes. It repeats domain selection and island calling and compares the TSV byte for byte. For an independent reproduction, regenerate both searches on the same inputs and freeze the new files before opening historical results.

### Investigate a discrepancy in this order

1. **Match the loci.** Verify contig version, topology, strand, coordinates, protein sequence and CDS filtering. Gene numbers can shift when ORFs are re-predicted.
2. **Compare membership.** Match islands by contig and included loci. Record the two endpoints and the number of genes. An intervening new boundary can shorten a block or split it into two seeded blocks.
3. **Check seed marks separately.** A new lowest-order seed changes the closing locus. If both endpoints are unchanged, the length stays the same.
4. **Find the first changed boundary.** In `annotations.tsv`, compare the first family, housekeeping membership and DefenseFinder override. Check all domains for the protein in `ArchProt.csv`.
5. **Trace the hit upstream.** Check `paths.tsv` and then the family entry in `profiles.jsonl`. A missing HSP points upstream of domain resolution. A retained HSP can still fail the path threshold or lose to an overlapping domain.
6. **Compare search contexts.** Check profile digests, target database membership, BLAST version, reporting limits and DefenseFinder batch composition. Keep these factors separate when testing possible causes.

> A fixed effective database length does not fix an alignment’s rank among competing targets. A protein can pass the E-value test and still fall outside the set of returned targets.

## Troubleshooting and reproducibility

| Observation | Check or corrective action |
|---|---|
| The program rejects an output directory. | Use a fresh directory with an existing parent. The standalone CLI has no resume or overwrite option. |
| An NCBI record is rejected. | Check that the accession includes its version. Inspect the record for missing translations, multiple assembly IDs or unsupported CDS locations. |
| No ORFs are predicted. | Confirm that the input contains nonempty nucleotide sequences and that the installed Pyrodigal provides code-11 metagenomic models. |
| FASTA and BLAST IDs disagree. | Check for duplicate IDs, whitespace, reserved separators and identifiers that BLAST parses differently. Verify that one ID always maps to one sequence. |
| DefenseFinder fails. | Read `defensefinder.log`. Check package layout, coverage, `PATH`, executable versions, writable space and available inodes. |
| A profile fails. | Match the family ID to its ZIP member. Check the master row, aligned lengths and PSI-BLAST error. A failed profile prevents a complete result. |
| Only the header appears. | Check that the run succeeded. Inspect the seed and boundary columns. Blocks without any seed are intentionally omitted. |
| The same DNA gives different islands. | Compare native versus predicted CDSs, topology, exact model data, target collection and the first-domain decisions. A different assignment can change a boundary far from a seed. |

### What to preserve

Keep the original DNA or ordered gene table and protein FASTA, software versions, model checksums, configuration and output directory. Check for a successful exit and completed output tables. A checkpoint alone is insufficient. Keep local paths out of public reports.

### Methods and software

The [2011 defense-island study](https://doi.org/10.1128/JB.05535-11) provides biological background. The rules and parameter values in this guide describe this implementation. The arCOG lists, DefenseFinder calls and precedence rules are required to interpret this pipeline’s results.

Consult the [NCBI BLAST+ manual](https://www.ncbi.nlm.nih.gov/books/NBK279690/), [Pyrodigal 3.3.0 documentation](https://pyrodigal.readthedocs.io/en/v3.3.0/api/gene_finder.html) and [DefenseFinder 3.0.0 documentation](https://pypi.org/project/mdmparis-defense-finder/3.0.0/) for the external programs. The [project directory](https://github.com/NLM-DIR/deepclust-retrieval/tree/main/defense-islands) contains the source, settings examples, test and installation files.
