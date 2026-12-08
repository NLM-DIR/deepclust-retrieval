# Search a protein FASTA against DeepClust representatives on the farm

This workflow runs directly from the shell. **Codex is not required.** It uses
DIAMOND `blastp` against the existing representative BLAST database, with one SGE
task per physical volume and a dependent merge job.

## Inside NCBI: use the installed database on {{site.hosts.compute_short}}

Connect to `{{site.hosts.compute}}` with your own account and approved
SSH route. Set the job configuration's `database` field to:

```text
{{site.paths.representatives}}
```

This representative alias lists 53 volumes. Reuse it in place, subject to your
account's read permissions. Use your own writable VAST output directory and
approved SGE resources. Run the launcher from your own checkout.
`database` is a read-only input, while
`output_root` must be in your own allocation. Job logs, copied inputs/configs,
receipts and merged results go under that output root. Configure any writable
scratch separately in your own allocation or approved scheduler work area;
never use the database directory as scratch.
The [NCBI quickstart](getting-started.md#case-1-inside-the-ncbi-perimeter--{{site.hosts.compute_short}}-and-existing-databases)
lists the separate full-database and Parquet paths; neither should replace this
representative prefix for this example.

## Outside NCBI: connect through your configured gateway

From your local terminal, connect to the same server:

```bash
ssh -J YOUR_NCBI_USERNAME@{{site.hosts.gateway}} \
  YOUR_NCBI_USERNAME@{{site.hosts.compute}}
```

Use your configured `{{site.hosts.gateway}}` gateway alias and own account. See the
[outside-NCBI connection instructions](getting-started.md#case-2-outside-the-ncbi-perimeter--connect-through-the-ncbi-gateway).
Then use the same database prefix, tools and farm procedure below on `{{site.hosts.compute_short}}`.
Only the SSH route differs; no separate database installation is needed.

## 1. Prepare the inputs and software

You need an installed **representative** BLAST database, a protein FASTA with
unique query IDs, a DIAMOND build supporting BLAST databases, Python, and SGE
access. The query file can contain one or several proteins. Repository setup is
in the [quickstart](getting-started.md#2-clone-and-install-the-repository).

All input, output and executable paths must be accessible from compute nodes.
Use persistent shared storage for the database and results. Do not download the
whole DeepClust collection just to run this example: use an existing installation
or arrange the required representative assets first.

From your own writable repository checkout, with your Python environment active:

```bash
python scripts/deepclust/search/search_diamond_shards.py --help
command -v qsub
qstat -u "$USER"

# Replace these with your installed binary and representative database prefix.
/absolute/path/to/diamond-with-blast-support version
/absolute/path/to/diamond-with-blast-support dbinfo \
  --db /absolute/path/to/deepclust_reps
```

`database` is the BLAST **prefix**: if the master alias is `deepclust_reps.pal`,
use `deepclust_reps`, without `.pal`. It is not a directory, a compressed archive,
or the centroid FASTA. The launcher discovers volumes from the alias itself.

## 2. Configure the job

```bash
export DEEPCLUST_SEARCH=/absolute/persistent/path/my-representative-search
mkdir -p "$DEEPCLUST_SEARCH"
cp config/shard-search.example.json "$DEEPCLUST_SEARCH/job.json"
```

`DEEPCLUST_SEARCH` must be inside your own allocated writable storage. Edit
your copied JSON before submission:

| Field | Supply |
|---|---|
| `query` | Absolute path to your protein FASTA |
| `database` | Representative BLAST database prefix |
| `diamond`, `python` | Absolute executable paths available on compute nodes |
| `output_root`, `run_prefix` | Durable result parent directory and a descriptive run name |
| `threads` | CPU slots per shard |
| `scheduler.project` | NCBI default: `unified` (`qsub -P unified`) |
| `scheduler.queue` | NCBI default: `unified` (`qsub -q unified`) |
| `scheduler.parallel_environment` | NCBI default: `multicore` (`qsub -pe multicore THREADS`) |
| `scheduler.worker_resources`, `merge_resources` | Site-approved time and memory requests |
| `scheduler.max_parallel_jobs` | Your allowed number of concurrent shards |
| `resource_monitor` | Available timing command, such as `/usr/bin/time -v` |

The template uses `very-sensitive`, **E-value 0.01**, `max_target_seqs: 0`,
`max_hsps: 0`, and `no_ranking: true`. These retain all reported targets/HSPs
passing the search settings and disable adaptive ranking. They do not make
DIAMOND exhaustive. Keep or explicitly change these settings for your experiment.

The template's eight threads and 100 concurrent jobs are examples, not a
universal allocation. Requested slots can reach `threads × max_parallel_jobs`,
bounded by the number of volumes. Check account limits, memory, output size and
file count before submitting. DIAMOND intermediate scratch follows each worker's
`TMPDIR` when supplied by SGE; the reference database is read in place.

### NCBI SGE project, queue and alternatives

The copied template already sets `scheduler.project` and `scheduler.queue` to
`unified`, with `parallel_environment` set to `multicore`. Keep these for this
NCBI walkthrough unless your account or task requires a different allocation.
The launcher passes the project and queue to both the worker array and merge
job; the parallel environment applies to the threaded workers.

A **project** identifies the scheduling/accounting allocation; a **queue**
selects eligible execution resources. Their names are separate settings, even
though both are `unified` here. The NCBI `unified` queue accepts the `unified`
project and supports `multicore`.

Inspect the farm's current options from `{{site.hosts.compute_short}}`:

```bash
qconf -sprjl             # List project names
qconf -sql               # List queue names
qconf -spl               # List parallel environments
qconf -sprj unified      # Project configuration, including access lists
qconf -sq unified        # Queue configuration, accepted projects and PEs
qconf -sp multicore      # Parallel environment configuration
qquota -u "$USER"        # Applicable resource-quota rules and current usage
```

To inspect another listed option, substitute its name in `qconf -sprj NAME` or
`qconf -sq NAME`. Check project access lists (`acl`/`xacl`), queue access lists
(`user_lists`/`xuser_lists`), accepted projects (`projects`/`xprojects`) and
parallel environments (`pe_list`). Inspect a named access list with
`qconf -su ACL_NAME`. A name appearing in the inventory does not establish that
your account may use it, and quota output is not a guarantee of immediately
available slots. Keep concurrency and resource requests within your allocation.

These are read-only inspection commands. Other SGE installations may use
different names; override them in your copied JSON. Scheduler defaults belong
in configuration, not in the Python launcher.

Validate JSON syntax:

```bash
python -m json.tool "$DEEPCLUST_SEARCH/job.json" > /dev/null
```

## 3. Submit and monitor

```bash
python scripts/deepclust/search/search_diamond_shards.py submit --config "$DEEPCLUST_SEARCH/job.json"
qstat -u "$USER"
```

**`submit` really submits jobs; this launcher has no `--plan` option.** It first
checks the volumes, copies the query/configuration/runner into a timestamped run
directory, and prints that directory plus the array and merge job IDs. Keep the
printed run path. No Codex session needs to remain open after submission.

Every shard searches the same query FASTA. E-values use the summed representative
database size, not each shard's smaller size. The merge job waits for the array,
then validates every completion receipt, setting, row count and checksum. Failed
shards cannot silently become a successful merged result.

## 4. Read the results

Set `DEEPCLUST_RUN` to the run directory printed by submission:

```bash
export DEEPCLUST_RUN=/absolute/path/printed/by/submit
python -m json.tool "$DEEPCLUST_RUN/summary.json"
head -n 11 "$DEEPCLUST_RUN/diamond.with_headers.tsv"
```

The completed run contains:

- `diamond.with_headers.tsv`: alignments with column names.
- `diamond.tsv`: the same alignments without a header.
- `diamond.subject_ids.txt`: distinct hit representative IDs.
- `summary.json`: completion status, hit counts and coverage summaries.
- `manifest.json`, `submit_config.json`, `submission.json`: provenance and job details.
- `timing.tsv`, `logs/`, `shard_*/status.json`: runtime and failure diagnostics.

The output has the standard 12 BLAST fields plus **`qlen`, `slen`, `qcovhsp`,
`scovhsp`**. There is no coverage filter. Require `summary.json` to say
`"status": "complete"`; disappearance from `qstat` alone is insufficient.
During execution, final files may not exist yet. Check shard status and logs.

These are **representative hits only**. To obtain all cluster members, continue
with [cluster expansion](workflow.md#search-and-cluster-expansion), supplying the
sequence Parquet, cluster index and this run's manifest. Expanded members inherit
the representative's search evidence; they are not individually validated query
hits until searched themselves.
