# Instructions for Codex: set up this repository on request

Apply this procedure when the user requests installation or setup. Execute the
authorized steps and verify the result; giving the user a command list alone
does not complete the request. Read `AGENTS.md` first. This procedure installs
software and exposes skills; scientific databases and jobs require their own
explicit inputs and authorization.

## Inspect and reuse

Establish where computation will run before choosing data paths. For users
inside NCBI on `{{site.hosts.compute_short}}`, follow the
[installed database locations](getting-started.md#case-1-inside-the-ncbi-perimeter--{{site.hosts.compute_short}}-and-existing-databases):
check access under their account and reuse the representative database in place.
For users connecting from outside NCBI, preserve the `{{site.hosts.gateway}}` SSH gateway route
to the same `{{site.hosts.compute_short}}` host, including the browser-login callback tunnel. Both
cases use the same installed databases and farm workflow; the local Mac is a
terminal/browser, not a separate data installation. Check the user's permissions
and allocation in either case. Ask only if the connection context is unknown.

Treat the installed database paths as read-only. Use the user's own writable
checkout, environment, skill links, configuration, results, logs, temporary work
and caches. Never attempt setup in
a shared read-only checkout, change its permissions, or use elevated privileges
to write there. Ask for the user's actual allocated VAST path; do not infer it by
substituting their username. Check write/search access to each output parent
and compute-node visibility before execution. Check configured cache access
modes too: a lookup can require writes or SQLite journals. Use shared caches
only through supported read-only routes; otherwise use the user's writable cache.
Do not automatically copy a large database or cache to work around permissions.

1. Use the checkout path supplied by the user, or the current checkout when they
   request setup here. Ask if the destination is unspecified. Check Git access
   before cloning `https://github.com/NLM-DIR/deepclust-retrieval.git`.
   For an existing checkout, inspect its remote, commit and `git status --short`.
   Preserve edits; do not reset, replace or update an existing checkout as an
   implicit part of setup. If the destination contains unrelated files, ask.
2. Check `git --version`, `python3.11 --version` and `codex --version`.
   Inspect any existing `.venv` before using it. Do not replace another
   environment or upgrade a working deployment without a request. If Python
   3.11 is unavailable, report the missing prerequisite and ask about its
   installation rather than silently selecting a different interpreter.
3. Check available storage and estimate installation file count and size from
   the dependency list and existing environment. A fresh environment may create
   thousands of files. Before that operation, follow the explicit file-count
   approval in `AGENTS.md`: state the estimate, destination, retained versus
   temporary files, and whether reusing an environment avoids the new files.
   Do not invent an exact size. Reuse already granted approval for the same
   disclosed operation. Keep database/cache locations out of system temporary
   directories; setup does not create scientific databases.

## Install Python dependencies

For a new environment, after the required approval, run from the checkout:

```bash
python3.11 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

Use `.venv/bin/python` explicitly in later commands; do not rely on shell
activation carrying between agent tool calls. For an existing environment,
compare installed versions with `requirements.txt` before changing it. Check
dependency consistency with `.venv/bin/python -m pip check`. If installation
fails, investigate the reported error; do not remove version pins as a workaround.

## Expose the complete skill set

Use repository-local `.agents/skills` links as requested by the quickstart.
Read the relevant skill before installing it. Inspect both local and personal
skill registrations for duplicate names. Reuse links to this checkout; ask
before replacing a conflicting installation. Preserve sibling references by
exposing all directories containing `skills/*/SKILL.md` together.

For each absent link, create this relative symlink from the repository root:

```text
.agents/skills/<skill-name> -> ../../skills/<skill-name>
```

Use the loop in [the quickstart](getting-started.md#3-make-the-repository-skills-available-to-codex),
but verify existing destinations rather than treating any existing link as
correct. Add `/.agents/` to the local Git exclude file only if absent. Resolve
that file with `git rev-parse --git-path info/exclude`, which also supports
worktrees. Do not commit local registrations or modify global Codex settings.

Confirm every link resolves to its expected `SKILL.md`. Ask the user to check
`/skills` in their interactive Codex session, restarting if necessary. Filesystem
validation alone is not proof that an already-running session loaded the skills.
See [official skill discovery documentation](https://developers.openai.com/codex/skills/).

## Verify and report

Run these lightweight checks from the checkout:

```bash
.venv/bin/python -m pip check
.venv/bin/python scripts/deepclust/retrieval/retrieve_nucleotides.py --help
.venv/bin/python scripts/deepclust/search/search_diamond_shards.py --help
git rev-parse HEAD
git status --short
```

These checks do not submit jobs or contact sequence providers. If the user also
supplied retrieval inputs and a configuration, inspect them using
`scripts/deepclust/retrieval/retrieve_nucleotides.py --plan` with explicit input/output/cache/config paths.
Do not manufacture a scientific test dataset or report remote retrieval as
validated by `--help` or `--plan`. DIAMOND's `submit` command is a real submission,
not a dry run; use it only when the user requests the search.

Report the checkout and commit, interpreter/environment, dependency-check result,
skill links verified, and any unresolved prerequisites. Distinguish software
setup from provider authentication and farm access. Use the new user's own
identity, allocated paths and access permissions. Do not configure Git
identity merely to run the software.

When the user requests a real task next, read the relevant provider skill or
[farm search procedure](search-representatives.md), check the supplied inputs
and configured resources, and execute within that scope. Ask only for information
or approval still missing; do not make the user repeat manual setup steps that
Codex has already completed.

For the NCBI representative-search walkthrough, the example configuration uses
`scheduler.project: unified`, `scheduler.queue: unified` and
`scheduler.parallel_environment: multicore`. Preserve explicit user overrides.
Inspect the live project/queue access rules and quotas using the
[SGE options section](search-representatives.md#ncbi-sge-project-queue-and-alternatives)
before submission; keep these site defaults in configuration rather than code.
