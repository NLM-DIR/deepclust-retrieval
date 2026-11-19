# Getting started with DeepClust retrieval and Codex

Use this repository to search DeepClust proteins, expand clusters, map protein
accessions to nucleotide records, and retrieve complete source sequences. Codex
can read the procedures, configure jobs, run scripts and explain results. The
scripts also work without Codex.

**The Git repository contains code and documentation, not the multi-terabyte
DeepClust databases or the original operator's caches and credentials.** Start
with a small accession list; the example below does not need DeepClust installed.

## 1. Install Codex on the machine where you will work

Use a Linux data host for large jobs; a Mac can be your terminal/browser. You
need Git, Python 3.11, Node.js/npm, repository access, and writable persistent
storage. GitHub access, Codex access, and source-database logins are separate.

### NCBI Linux hosts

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

Keep the `export PATH=...` line in your shell startup file. Outside NCBI, use
your existing Node.js/npm installation and the same npm command, or another
method in the [official Codex installation guide](https://github.com/openai/codex#quickstart).

### Sign in

On the machine running Codex:

```bash
codex login
```

For a remote host, leave login running. In a **second terminal on your Mac or
other local workstation**, forward the callback port:

```bash
# Replace the host and BOTH port numbers with your actual host/login port.
ssh -N -L 1455:localhost:1455 your-user@your-dev-host
```

Preserve your normal gateway/SSH options. Open the URL printed by `codex login`
in your local browser. Keep the tunnel open until login completes. Then run
`codex login status`; inside Codex, `/status` shows the active account.
Where permitted, `codex login --device-auth` is an alternative for headless
hosts; it may require account/admin enablement. See [authentication](https://developers.openai.com/codex/auth/).

## 2. Clone and install the repository

### Let Codex perform the setup

After installing and signing into Codex, start `codex` in your chosen working
directory and paste this request. Replace `[CHECKOUT]` with the absolute path
where you want the repository installed:

```text
Set up https://github.com/tolstoy-cbb/deepclust-retrieval at [CHECKOUT].
Clone it if absent; otherwise inspect and reuse the checkout without discarding
changes. Read AGENTS.md and follow docs/codex-onboarding.md. Set up the Python
environment, install the repository skills for this checkout, and verify the
command-line entry points. Do the setup, not just explain the commands.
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

Run on the same machine as your data and tools. Authenticate Git with an account
that has access to this private repository before cloning:

```bash
git clone https://github.com/tolstoy-cbb/deepclust-retrieval.git
cd deepclust-retrieval
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python retrieve_nucleotides.py --help
git rev-parse HEAD
```

Record that commit with your results. If cloning reports “not found,” check
repository access and Git authentication. Read [AGENTS.md](../AGENTS.md): it
contains project conventions, including durable storage and explicit job paths.
Tell Codex your own account, email, storage paths and available resources.

## 3. Make the repository skills available to Codex

Skills are procedures in `skills/*/SKILL.md`, with supporting provider memos.
They do not install programs, databases, or credentials. From the repository root:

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
python retrieve_nucleotides.py \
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
run `python search_diamond_shards.py submit --config /absolute/path/job.json`.
The launcher submits and merges the jobs; it does not need an AI session.

| Task | Additional requirements and instructions |
|---|---|
| Mixed-provider protein list | Edit [provider configuration](../config/protein-id-retrieval.example.json); see [workflow](workflow.md). Enable only configured providers. |
| IDs and scaffold lengths only | Same entry point with `--mapping-only`; provider support differs. |
| IMG/M or IMG/VR | Provider login/indexes and shared caches; [IMG guide](img-scaffold-retrieval.md), `$deepclust-img`, `$deepclust-img-vr`. |
| MGnify batches | Reuse the release-specific metadata/indexes; [MGnify structure](mgnify-database-structure.md), `$deepclust-mgnify`. |
| DIAMOND/HMM search and cluster expansion | Installed DeepClust assets, compatible DIAMOND/BLAST+ or HMMER, and explicit scheduler configuration; [workflow](workflow.md) and [HMM procedure](../skills/deepclust-retrieval/references/hmm-library-scans.md). |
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
