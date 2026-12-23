# Reconstructing a long protein from LOGAN hits and paired SRA reads

[Results and interpretation](logan-domain-vs-full-protein.md) · [Python driver](../scripts/deepclust/providers/logan/reassemble_diamond.py) · [Example configuration](../config/logan-diamond-reassembly.example.json)

This workflow uses five complete proteins to find relevant fragments in a LOGAN assembly. It recruits both mates from the original Illumina run, gives the selected reads to `saute_prot`, then tests the resulting proteins against one conserved-domain profile. The LOGAN contigs determine which reads enter assembly. The GenBank DNA and the SPAdes control enter only the comparison.

## Run the workflow

Use the repository checkout so the driver can import [the shared helper](../scripts/deepclust/providers/logan/reassemble_profile.py) and its sibling modules. The validation run used Python 3.11, Biopython 1.81, PyHMMER 0.10.4 (imported by the shared helper), curl, Zstandard, Prodigal 2.6.3, DIAMOND 2.1.0, SRA Toolkit 3.4.1, minimap2 2.26, SAUTE 1.3.0 and HHsearch (banner 3.1.0).

Copy the example JSON to a private location. Set all executable and data paths to absolute paths on the compute host. Choose a **new output directory** on storage that can hold the predictions, protein database, matching contigs and both recruited FASTQs. DIAMOND uses that directory for temporary files. The example uses 12 CPUs, eight prediction workers, eight mapping threads and a 64 GiB address-space limit for the selected-read workflow.

Required inputs for this example are the following.

- A local, verified SRA Lite object for `SRR15988955` with paired reads. The example records its byte count, number of spots and total bases. The run streams FASTQ from this file.
- A FASTA with the [five full protein accessions](five-protein-homology-search.md#assembly-inputs) as the first tokens in the configured order. Discovery and assembly use the same file.
- The original conserved-domain HHsearch database. Set `database` to its prefix, with the corresponding `_hhm.ffdata` and `_hhm.ffindex` present. Set `hhlib` to the HH-suite installation. The profile has 334 match positions.
- The live LOGAN v1.2 URL, ETag, object size and expected prediction counts in the example are specific to this run. For a different run provide its own values and inputs. In `expected_predictions`, supply at least `contigs`. Include `bases`, `proteins` and `partial` when known. The driver checks every supplied count.
- The optional `comparison` object points to prior results described below. Remove the entire object when those controls are unavailable. Discovery, assembly and HHsearch validation still run.

From the repository root, set `CONFIG` to the edited JSON and `LOG` to a new external log file. The driver records subprocess arguments in the log. The first command checks local paths and prints the DIAMOND commands. The second runs all stages. A launcher can also prepare the output directory with only `reassemble.json`, `run.pid`, `run.log` and the configured SRA input. Existing analysis outputs block a rerun.

```bash
DRIVER=scripts/deepclust/providers/logan/reassemble_diamond.py
python3 -B "$DRIVER" --config "$CONFIG" --check
python3 -B -u "$DRIVER" --config "$CONFIG" > "$LOG" 2>&1
```

### Other runs and sequencing platforms

For a paired run, check the local SRA metadata. Set `expected_spots` from `spot_count` and `expected_bases` from `base_count_bio`. The driver always takes a local SRA file. We reused the available inputs for SRR15988955 and DRR915101. For DRR915102 the launcher retrieved the SRA Lite object into a fresh path, checked its byte count and verified its recorded MD5 with Python's `hashlib.file_digest`. The download command applies only when a local input is missing. Supply the authorized URL and a new path.

```bash
curl --silent --show-error --location --fail --output "$SRA_PATH" "$SRA_URL"
sra-stat --quick --xml "$SRA_PATH"
```

For a direct comparison with a standalone GenBank CDS, keep only `protein`, `genbank_region`, `region_cds` and `strand` in `comparison`. If the CDS FASTA is already in coding orientation, use `+` even when the original genomic feature was on the reverse strand. The driver checks that the translated reference agrees with the named query.

For `platform` set to `OXFORD_NANOPORE` and `layout` set to `SINGLE`, omit `comparison` and the paired-read inputs. The driver performs the live LOGAN search and applies the same HHsearch test directly to each distinct DIAMOND-hit prediction. It preserves the prediction IDs in `hit_predictions.faa` and the classification files. It stops there, without fetching reads or running SAUTE. A missing LOGAN object prevents this test for either platform.

## Commands in execution order

The original run used a Python driver in memory with the same shared functions. The committed script packages those steps and adds configuration checks. The following Bash snippets show the programs, arguments and pipes. **Run the Python driver once.** The snippets alone omit the Python work between programs. Paths use the JSON field names in uppercase, such as `OUTPUT` for `output`, `SRA_PATH` for `sra_path` and `BAIT_FASTA` for `bait_fasta`. Program names stand for the configured executables. The value of `ETAG` includes the double quotes sent by S3.

### 1. Retrieve live LOGAN contigs and predict proteins

```bash
set -o pipefail
curl --silent --show-error --fail --location --head "$SOURCE_URL"
curl --fail --location --silent --show-error --retry 0 --max-time 0 \
  --header "If-Match: $ETAG" "$SOURCE_URL" | zstd -dc
```

The driver checks the HTTP headers and reads decompressed FASTA without a persistent LOGAN cache. It groups complete records into batches of up to 4,194,304 bases, allowing a single larger record. For each batch it runs the next command with that batch on standard input.

```bash
prodigal -i /dev/stdin -a /dev/stdout -o /dev/null -p meta -q
```

Python reads protein FASTA from standard output and writes `predictions.faa.gz` and `predictions.tsv.gz`. The table preserves prediction ID, parent, coordinates, strand, partial status and length. A terminal stop is removed. Short predictions remain eligible. Inspect `prediction.json` for contig, base, protein and partial counts.

### 2. Search the entire prediction set once

```bash
diamond makedb --in "$OUTPUT/predictions.faa.gz" \
  --db "$OUTPUT/predictions.dmnd" --threads 12
diamond blastp --query "$BAIT_FASTA" --db "$OUTPUT/predictions.dmnd" \
  --threads 12 --tmpdir "$OUTPUT" --ultra-sensitive --no-ranking \
  --max-target-seqs 0 --max-hsps 0 --evalue 10 \
  --outfmt 6 qseqid sseqid qlen slen qstart qend sstart send pident nident \
  length mismatch gapopen gaps evalue bitscore score qseq sseq \
  --out "$OUTPUT/reported.tsv"
```

`reported.tsv` preserves the original DIAMOND rows. Python filters the reported E-value strictly below 10 and joins each alignment to its prediction record in `hits.tsv`. It retains identical sequences, multiple alignments and hits from different queries. Only the list of parent contig IDs is deduplicated. `discovery.json` reports the counts.

### 3. Collect whole contigs and recruit read pairs

The second live stream uses the same ETag. Python selects full sequences by the original contig ID and writes the original headers to `hit_contigs.fna`. It checks both stream exit codes, the contig and base counts, and retrieval of every selected ID.

```bash
curl --fail --location --silent --show-error --retry 0 --max-time 0 \
  --header "If-Match: $ETAG" "$SOURCE_URL" | zstd -dc
fastq-dump --split-spot --skip-technical --defline-seq '@$ac.$si/$ri' \
  --defline-qual '+' -Z "$SRA_PATH" | \
  minimap2 -ax sr --frag=yes --secondary=yes -t 8 "$OUTPUT/hit_contigs.fna" -
```

The single quotes around the SRA defline preserve the literal dollar signs. Python consumes the SAM stream in spot order. Any reported alignment with aligned bases qualifies the pair, including secondary and supplementary placements. It writes the two primary reads once in their original orientations with their qualities to `mates_1.fastq` and `mates_2.fastq`. The full FASTQs and SAM are never written. `mapping_settings.json` and `mapping.json` record the input commands, exit codes and counts. The driver checks both mate IDs, spot order, total input bases and retained pairs before assembly.

### 4. Assemble using full-length protein targets

```bash
saute_prot --reads "$OUTPUT/mates_1.fastq,$OUTPUT/mates_2.fastq" \
  --targets "$BAIT_FASTA" --genetic_code 11 --cores 12 --min_hit_len 1 \
  --gfa "$OUTPUT/assembly.gfa" --all_variants "$OUTPUT/assembly.fna" \
  > "$OUTPUT/saute.log" 2>&1
```

This uses the same minimum reportable length as the paired profile control. End extension is off. The full SRA file is used only for read recruitment. The assembly graph and all emitted paths are preserved. If a search returns no hits, no pairs or no paths, `summary.json` identifies the stage.

### 5. Check assembled proteins against the domain profile

Python translates each nucleotide path with genetic code 11, removes a terminal stop if present and records internal stop positions. Each uninterrupted amino acid segment is submitted as a separate single-sequence FASTA on standard input. For the example, `MAXRES` is the larger of the segment length and 334, plus 64.

```bash
HHLIB="$HHLIB" hhsearch -i stdin -d "$DATABASE" -o stdout \
  -M a2m -p 0 -E 1000000 -v 1 -b 1 -B 10 -z 1 -Z 10 \
  -maxmem 1 -cpu 1 -maxres "$MAXRES"
```

The classifier uses the most aligned columns in **one** alignment. It never joins hits across stops. A path must be uninterrupted, longer than 2,000 aa and cover at least 167 of the 334 positions. There is no probability filter. `classification.tsv` contains the best alignment, probability, E-value, score, exact bait matches and every rejection reason. For interrupted paths, `length_aa` reports the longest uninterrupted piece. `assembly.faa` preserves the full translations with internal stop symbols. `accepted.faa` and `rejected.faa` partition the paths.

### 6. Compare discovery methods and verify complete recovery

When `comparison` is configured, the driver writes `comparison.json`. To recompute it on a completed run and print JSON without contacting LOGAN, use the following command.

```bash
python3 -B "$DRIVER" --config "$CONFIG" --compare-only
```

- `profile_control` holds `prediction.json` and `profile_hits.tsv.gz`. `profile_assembly` holds the matching SAUTE `summary.json`. The two methods use different score scales. The comparison preserves separate distributions of DIAMOND alignments and selected PyHMMER predictions.
- `blast_query` is the saved single-record SPAdes control. `alignments` is the existing tab-separated BLASTN table with a header and at least `qseqid sseqid qstart qend evalue qseq sseq` as individual columns. Both sets use exactly the same alignments with E ≤ 10⁻¹⁰. The script counts the union of CDS positions paired with a subject base, including mismatches and excluding gaps. Identical bases are counted separately.
- `genbank_region` is the saved [GenBank nucleotide interval](https://www.ncbi.nlm.nih.gov/nuccore/JAIZWK010000001.1?from=3158382&to=3169162) in genomic orientation. Each coordinate pair is 1-based and inclusive within its own FASTA. The two controls must agree on the oriented CDS. Compare each assembled path to the translated CDS separately. A complete protein may omit the terminal stop codon in the nucleotide FASTA. The report distinguishes these cases. It reports substitutions for equal-length sequences and missing intervals for exact fragments, without inferring coordinates for ambiguous paths.

## Matched assembler benchmark

The one-off benchmark used the two FASTQs from the SRR15988955 DIAMOND run. For a repeat, set `SPADES` and `TIMED` to fresh directories, and set `OUTPUT` to the completed DIAMOND run. Create the two empty destinations before redirecting the logs. This extra comparison runs separately from the driver.

```bash
mkdir "$SPADES" "$TIMED"
spades.py --only-assembler -1 "$OUTPUT/mates_1.fastq" -2 "$OUTPUT/mates_2.fastq" \
  -t 12 -m 64 --tmp-dir "$SPADES/tmp" -o "$SPADES" > "$SPADES/run.log" 2>&1
saute_prot --reads "$OUTPUT/mates_1.fastq,$OUTPUT/mates_2.fastq" \
  --targets "$BAIT_FASTA" --genetic_code 11 --cores 12 --min_hit_len 1 \
  --gfa "$TIMED/assembly.gfa" --all_variants "$TIMED/assembly.fna" \
  > "$TIMED/run.log" 2>&1
```

We ran SPAdes 4.3.0 first with automatic k-mer sizes 21, 33, 55 and 77. We then repeated SAUTE with the original settings. Each ran with 12 CPUs and a 64 GiB address-space limit. We measured each process from launch to exit with Python's monotonic clock. The timings exclude read recruitment, sequence comparison and HHsearch.

SPAdes took 161.30 seconds including a 79.09-second administrative pause, giving 82.21 seconds of active elapsed time. SAUTE took 8.79 seconds. These single observations include startup and file I/O. Run order and filesystem caching may affect them. We checked both orientations of every output record for an exact coding sequence, translated the matching interval and repeated the HHsearch command in step 5. The SPAdes match was on the reverse strand and the SAUTE match was on the forward strand. [See the flank and accuracy comparison](logan-domain-vs-full-protein.md#which-assembler-worked-better-on-the-same-reads).

## Where to test speed improvements

The time-consuming step on SRR15988955 was streaming, mapping and selecting read pairs. These three operations overlap, so their combined wall time cannot identify the bottleneck by itself. The following are proposals for benchmarking. The run described here used the original streaming implementation.

1. **Test two independent spot ranges first.** The installed `fastq-dump` supports `-N` and `-X` for the first and last SRA spot. Divide the spot IDs into disjoint, consecutive ranges. Run one extraction, minimap2 and pair-selection pipeline per range within the same CPU budget. Adapt the current spot-order check to each range's first ID. Merge retained pairs in range order. Keep the entire set of hit contigs in every mapper so alternative placements stay comparable.
2. **Benchmark extraction separately.** [NCBI documents `fasterq-dump`](https://github.com/ncbi/sra-tools/wiki/HowTo%3A-fasterq-dump) with split-spot output to standard output. Check temporary space first. Test the exact SRA layout, headers, qualities and read order before substituting it for `fastq-dump`.
3. **Measure the cost of SAM parsing.** If parsing limits throughput, benchmark a compiled pair selector that reads minimap2 output and emits both original mates whenever either has an alignment. Dropping unmapped records before grouping can lose an unmapped mate.

Compare wall time, CPU time, peak memory and temporary storage. Require the same retained spot IDs, sequences, qualities and mate order, then compare the final nucleotide paths, protein translations and HHsearch classifications. A higher processing rate alone is insufficient.
