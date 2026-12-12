# Getting started with DeepClust retrieval and Codex

On cbbdev12, an existing site configuration is available at
`/home/tolstoy/DEEPCLUST.dir/github/deepclust-discussions/config/site.json`.
The file is readable by users on cbbdev12; using the referenced databases and
tools requires separate access. For user-specific paths, create your own private
configuration from `config/site.example.json`; see the
[configuration README](../config/README.md) and [site setup](site-configuration.md).
Use your own writable locations for job outputs, scratch files and caches.
The shared file contains owner-specific values, including `ncbi.user`; use your
own account and settings in a private copy when running workflows.
Values written as `{{site...}}` below are configuration placeholders, not
literal shell arguments.

Use this repository to search DeepClust proteins, expand clusters, map protein
accessions to nucleotide records, and retrieve complete source sequences. Codex
can read the procedures, configure jobs, run scripts and explain results. The
scripts also work without Codex.

**The Git repository contains code and documentation, not the multi-terabyte
DeepClust databases, live caches or credentials.** Inside
NCBI, connect directly to `cbbdev12`; outside NCBI, connect through the `{{site.hosts.gateway}}`
SSH gateway. Both cases use the same server, VAST databases and farm workflow.

**Use the installed databases read-only.** Clone the repository into your own
writable workspace and put all generated files there.

## 0. Connect to cbbdev12

### Case 1: inside the NCBI perimeter — cbbdev12 and existing databases

Run the commands and Codex on **`cbbdev12`**, with your own
NCBI account. From a terminal with approved NCBI network access:

```bash
ssh YOUR_NCBI_USERNAME@cbbdev12
```

Replace `YOUR_NCBI_USERNAME`; preserve any gateway options required by your
normal SSH route. A Mac browser or terminal can be outside the perimeter while
the actual work runs inside it on `cbbdev12`. This case requires host access,
read permissions on the data, your own writable shared output location, and
SGE access for farm searches. Repository membership alone grants none of these.

Before looking up installed data locations, select a site configuration you can
read. For the existing configuration, run on cbbdev12:

```bash
export SITE_CONFIG=/home/tolstoy/DEEPCLUST.dir/github/deepclust-discussions/config/site.json
test -r "$SITE_CONFIG" || echo 'Configuration is not readable; create your own from config/site.example.json'
```

If the check fails, set `SITE_CONFIG` to your own completed private file. To
print the configured database paths, run:

```bash
python3 -c 'import json,os; p=json.load(open(os.environ["SITE_CONFIG"]))["paths"]; [print(k+"="+p[k]) for k in ("representatives","full_database","parquet")]'
```

**Installed data locations:** the command above prints the real paths from the
configuration. They are also available through these fields:

| Asset | Field in `SITE_CONFIG` | Use |
|---|---|---|
| Representative BLAST database **prefix** | `paths.representatives` | DIAMOND representative search |
| Full BLAST database **prefix** | `paths.full_database` | Direct search of the full collection |
| Sequence Parquet directory | `paths.parquet` | Cluster-member and sequence retrieval |

To see the entire configuration, run `cat "$SITE_CONFIG"` if you have read
access. For a representative search, copy the printed `representatives` value
into the `database` field of your job JSON. Do not append `.pal` or substitute
the full database. Check readability under your own account:

```bash
REPRESENTATIVES=$(python3 -c 'import json,os; print(json.load(open(os.environ["SITE_CONFIG"]))["paths"]["representatives"])')
test -r "$REPRESENTATIVES.pal" && echo 'Representative alias is readable'
```

The launcher also checks the volumes. Reuse the installed database in place;
do not download or copy it for each user or query. Put results and new caches
in your own explicitly allocated persistent VAST directory. Read access does
not authorize changing shared databases or using another user's credentials.

Use this separation throughout setup and execution:

| Read from the existing installation | Write only in your own allocated workspace |
|---|---|
| Representative/full BLAST databases and sequence Parquet | Your Git checkout, `.venv`, skill links and edited configs |
| Existing indexes when the reader supports read-only access | Results, logs, job receipts, temporary work files and new indexes |
| Explicitly supported read-only cache lookups | Your writable provider caches, including SQLite journals/lock files |

Do not point a writable cache argument at a read-only shared cache. Some cache
readers also update metadata or create lock/journal files. Check that access mode
before reuse; if read-only reuse is unsupported, configure your own writable
cache rather than changing permissions or copying a large cache automatically.
Use the actual VAST allocation assigned to you; do not infer its path from
the database location.

After installing Codex below, you can request:

```text
I am working inside NCBI on cbbdev12. Set up this repository at [MY_CHECKOUT]
using docs/codex-onboarding.md. Reuse the installed representative database
listed in docs/getting-started.md and check my read access. Use [MY_VAST_DIRECTORY]
for every generated file and writable cache. Treat the installed database paths as read-only.
Do not copy or download DeepClust. Check my farm tools; ask for any
missing job settings. Setup only for now; do not submit a search.
```

### Case 2: outside the NCBI perimeter — connect through your configured gateway

From your Mac or other local workstation, connect through the configured `{{site.hosts.gateway}}`
SSH gateway alias to the same internal server:

```bash
ssh -J YOUR_NCBI_USERNAME@{{site.hosts.gateway}} \
  YOUR_NCBI_USERNAME@cbbdev12
```

`{{site.hosts.gateway}}` is a local SSH gateway alias, not a public hostname to invent or expand.
Use your approved local SSH configuration and your own username. If the alias
is not configured, obtain the NCBI connection configuration before connecting.

**Only the connection route differs.** After login, run Codex and the repository
commands on `cbbdev12`, using the same database paths listed above and your
account's permissions and farm allocation. Do not install a separate DeepClust
copy on your Mac or replace the database paths. Continue with the same setup
instructions below. The Codex browser-login tunnel must also use the gateway.

## 1. Install Codex on the machine where you will work

In both connection cases, install and run Codex on `cbbdev12`; your Mac is the
terminal/browser. You need Git, Python 3.11, Node.js/npm, repository access, and writable persistent
storage. GitHub access, Codex access, and source-database logins are separate.

### Install on cbbdev12

Follow the internal [Configuring Codex CLI and GitHub Copilot CLI at NCBI](https://confluence.ncbi.nlm.nih.gov/pages/viewpage.action?pageId=622602143)
guide (source last reviewed October 2026). Codex uses the
**HHS Codex account setup**, separately from NCBI GitHub Copilot provisioning.
Review the NCBI AI Security and Agentic AI Security guidance linked there.
Keep sandboxing and command approvals enabled; do not use `--yolo`.

Enable Node.js:

```bash
grep -qxF 'facilities nodejs' ~/.ncbi_hints 2>/dev/null || echo 'facilities nodejs' >> ~/.ncbi_hints
```

Open a new shell, then install into a directory you own:

```bash
node --version
npm --version
mkdir -p "$HOME/.npm-global"
npm config set prefix "$HOME/.npm-global"
export PATH="$HOME/.npm-global/bin:$PATH"
npm install -g @openai/codex@latest
codex --version
```

Keep the `export PATH=...` line in your shell startup file.

### Sign in

On the machine running Codex:

```bash
codex login
```

For a remote host, leave login running. In a **second terminal on your Mac or
other local workstation**, forward the callback port:

```bash
# Inside NCBI: replace the username and BOTH ports with the actual login port.
ssh -N -L 1455:localhost:1455 YOUR_NCBI_USERNAME@cbbdev12
```

Outside NCBI, run the tunnel through the same gateway instead:

```bash
# Replace the username and BOTH ports with the actual login port.
ssh -J YOUR_NCBI_USERNAME@{{site.hosts.gateway}} -N -L 1455:localhost:1455 \
  YOUR_NCBI_USERNAME@cbbdev12
```

Both tunnels terminate at `cbbdev12`, where `codex login` is running.
Open the URL printed by `codex login`
in your local browser. Keep the tunnel open until login completes. Then run
`codex login status`; inside Codex, `/status` shows the active account.
Where permitted, `codex login --device-auth` is an alternative for headless
hosts; it may require account/admin enablement. See [authentication](https://developers.openai.com/codex/auth/).

## 2. Clone and install the repository

### Let Codex perform the setup

After installing and signing into Codex, start `codex` in your chosen working
directory and paste this request. Replace `[CHECKOUT]` with an absolute path
inside your own writable workspace:

```text
Set up https://github.com/NLM-DIR/deepclust-retrieval at [CHECKOUT].
Clone it if absent; otherwise inspect and reuse the checkout without discarding
changes. Read AGENTS.md and follow docs/codex-onboarding.md. Set up the Python
environment, install the repository skills for this checkout, and verify the
command-line entry points. Do the setup, not just explain the commands.
Write only in my own workspace; use the installed DeepClust data read-only.
Ask for missing access or choices. Do not download databases or submit jobs.
```

For an existing checkout, start Codex there and simply ask:

```text
Follow docs/codex-onboarding.md and set up this checkout for me.
```

Codex executes the [agent setup procedure](codex-onboarding.md), reports what
passed, and explains any remaining access requirement. Browser sign-in remains
your step; do not paste passwords or tokens into the request. A fresh Python
environment can contain thousands of files, so the procedure includes the
repository's required storage estimate and file-count approval before installation.

### Manual alternative

Run on `cbbdev12` under your own account. Use GitHub authentication if required by your environment. Replace the path below with your existing,
writable, allocated VAST directory, accessible from farm nodes. The check must
succeed before you clone or create files:

```bash
export DEEPCLUST_WORKSPACE=/absolute/path/to/your/allocated/vast/directory
test -d "$DEEPCLUST_WORKSPACE" && test -w "$DEEPCLUST_WORKSPACE" \
  && test -x "$DEEPCLUST_WORKSPACE" && echo 'Workspace is writable'
```

For a new checkout:

```bash
git clone https://github.com/NLM-DIR/deepclust-retrieval.git \
  "$DEEPCLUST_WORKSPACE/deepclust-retrieval"
cd "$DEEPCLUST_WORKSPACE/deepclust-retrieval"
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/deepclust/retrieval/retrieve_nucleotides.py --help
git rev-parse HEAD
```

Record that commit with your results. If cloning reports “not found,” check
repository access and Git authentication. Read [AGENTS.md](../AGENTS.md): it
contains project conventions, including durable storage and explicit job paths.
Tell Codex your own account, email, storage paths and available resources.

## 3. Make the repository skills available to Codex

Skills are procedures in `skills/*/SKILL.md`, with supporting provider memos.
They do not install programs, databases, or credentials. From the root of
**your own checkout** (these commands write skill links and Git configuration):

```bash
mkdir -p .agents/skills
for skill_dir in skills/*; do
  [ -f "$skill_dir/SKILL.md" ] || continue
  skill_name=$(basename "$skill_dir")
  skill_link=".agents/skills/$skill_name"
  if [ ! -e "$skill_link" ] && [ ! -L "$skill_link" ]; then
    ln -s "../../$skill_dir" "$skill_link"
  fi
done
printf '\n/.agents/\n' >> .git/info/exclude
codex
```

This links the complete skill set, preserving cross-skill references and following
future Git updates. In Codex, run `/skills` or type `$deepclust-retrieval`.
Restart Codex if skills do not appear. Current Codex also supports personal
skills under `~/.agents/skills`; choose one scope to avoid duplicate entries.
See [official skill discovery instructions](https://developers.openai.com/codex/skills/).

A useful first prompt:

```text
Use $deepclust-retrieval. Read AGENTS.md and docs/getting-started.md.
Explain the available workflows and check my installed tools. Do not download
databases or submit jobs. Ask me for missing input and persistent cache paths.
```

## 4. First example: protein IDs → full nucleotide records

This example uses **public NCBI only**, without NIH internal services, a local NR
database, or a farm. Run these commands in the repository root, with the venv
active. Replace the persistent path before continuing; use your allocated VAST
directory at NCBI. Never place project databases or caches in `/tmp`.

```bash
export DEEPCLUST_WORK=/absolute/persistent/path/my-first-retrieval
mkdir -p "$DEEPCLUST_WORK"
cp config/protein-id-retrieval.public-nr.example.json "$DEEPCLUST_WORK/retrieval.json"
```

Edit `retrieval.json`: replace `you@example.org` with **your contact email**.
Create `proteins.txt`, one exact protein accession per line. For example:

```bash
printf 'NR_XPO98011.1\n' > "$DEEPCLUST_WORK/proteins.txt"
```

Use your own IDs for real work. Current availability is determined at retrieval;
an example accession is not a guarantee of successful recovery.

**Inspect the plan first:**

```bash
python scripts/deepclust/retrieval/retrieve_nucleotides.py \
  --input "$DEEPCLUST_WORK/proteins.txt" \
  --output "$DEEPCLUST_WORK/results" \
  --cache "$DEEPCLUST_WORK/cache" \
  --config "$DEEPCLUST_WORK/retrieval.json" --plan
```

`--plan` makes no provider requests and creates no output/cache files. It checks
routing and configuration, not remote availability or total download size.
To execute, repeat the command **without `--plan`**.

| Output in `results/` | What to inspect |
|---|---|
| `protein_to_nucleotide.tsv` | Protein/parent relationships, lengths and evidence |
| `nucleotides.fna` | Complete returned nucleotide records, not trimmed CDSs |
| `unresolved.tsv` | Missing mappings, failed retrievals or incomplete context |
| `report.json` | Counts, status and output checksums |

Repeat the same command to resume. For a different input/configuration, use a
new output directory and reuse the same cache. Exit code zero does not guarantee
every protein was recovered: read the report and unresolved table.

To have Codex perform this example, supply the **actual absolute paths**:

```text
Use $deepclust-retrieval and $deepclust-nr. Use the public_only configuration
at [CONFIG], IDs at [INPUT], durable cache at [CACHE], and output at [OUTPUT].
Inspect the plan, then retrieve full nucleotide records for this list. Preserve
IDs and report unresolved reasons. Summarize requested/recovered proteins and
distinct nucleotide records. Reuse cached results when resuming.
```

## 5. Move to your real workflow

Once setup is complete, you can ask Codex to run a search directly. Supply real
paths and the resources allocated to you; the configuration file must contain
the representative database prefix, executable paths and SGE settings:

```text
Use $deepclust-retrieval. Run my protein FASTA at [QUERY] against the existing
DeepClust representative database on SGE using [CONFIG], with results in
[OUTPUT]. Check the query, database, tools and configured resources first,
then submit the DIAMOND jobs and their merge job. Preserve coverage columns.
Report the submission and where to find the merged results. Ask if a required
setting is missing; do not substitute another database or download one.
```

If you do not have a configuration yet, ask Codex to prepare one from
`config/shard-search.example.json`, providing your query, database prefix,
executable paths, output location and farm allocation. The
[farm walkthrough](search-representatives.md) explains each setting. Installing
Codex or this repository does not itself provide farm or database access.

**Without Codex:** all commands above are ordinary shell commands. For a protein
FASTA → representative hits on SGE, follow the [manual farm walkthrough](search-representatives.md):
copy `config/shard-search.example.json`, set your paths and queue/resources, then
run `python scripts/deepclust/search/search_diamond_shards.py submit --config /absolute/path/job.json`.
The launcher submits and merges the jobs; it does not need an AI session.

| Task | Additional requirements and instructions |
|---|---|
| Mixed-provider protein list | Edit [provider configuration](../config/protein-id-retrieval.example.json); see [workflow](workflow.md). Enable only configured providers. |
| IDs and scaffold lengths only | Same entry point with `--mapping-only`; provider support differs. |
| IMG/M or IMG/VR | [Installed IMG mapping Parquet](img-local-metadata.md) and shared caches; credentials for remote IMG retrieval, separate indexes for IMG/VR; [IMG guide](img-scaffold-retrieval.md), `$deepclust-img`, `$deepclust-img-vr`. |
| MGnify batches | Reuse the release-specific metadata/indexes; [MGnify structure](mgnify-database-structure.md), `$deepclust-mgnify`. |
| DIAMOND/HMM search and cluster expansion | Installed DeepClust assets, compatible DIAMOND/BLAST+ or HMMER, and explicit scheduler configuration; [workflow](workflow.md) and [HMM procedure](../skills/deepclust-retrieval/references/search/hmm-library-scans.md). |
| Figures and model-overlap trees | Relevant plotting scripts additionally require NumPy, Matplotlib, SciPy, NetworkX and, for model trees, Graphviz; see [code layout](code-layout.md). |

Keep credentials in private files outside Git. Large catalogue downloads and
searches need a storage/file-count estimate before execution. Skills retain
historical findings; check the configured release and current provider response.
Missing cache entries do not prove source deletion. LOGAN/SAUTE candidates are
not automatically equivalent to original source contigs.

NCBI's optional host-local XDG tool caches are **not** a replacement for durable
project caches or databases. Configure persistent data paths explicitly.

To update, finish active jobs, review `git status`, then use `git pull --ff-only`
and reinstall requirements if changed. The skill links update with the checkout.
For results and limitations, start with the [report directory](../reports/project_report.pdf).
