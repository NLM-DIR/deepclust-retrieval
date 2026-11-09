# Globus for JGI/IMG acquisition and cache reuse

Reviewed against official documentation on **2026-11-09**. This is an operating
guide, not a receipt of a successful Globus transfer. Project counts and measured
results remain in [the canonical evidence file](../data/project-evidence.json).

## What Globus provides

Globus manages transfers between storage collections. A collection identifies
accessible storage; it is not an arbitrary SSH host or a directory on this server.
File data travels directly between source and destination storage. Globus provides
task management, retries and progress reporting, rather than a new copy of the
IMG database. Closing a browser does not cancel a submitted managed transfer.
See [Globus transfer concepts and FAQ](https://docs.globus.org/faq/transfer-sharing/)
and [NIH's overview](https://hpc.nih.gov/docs/globus/setup.php).

For this project the intended route is:

```mermaid
flowchart LR
    A[JGI inventory: exact project and files] --> B[JGI tape restoration and Globus staging]
    B --> C[Ready JGI source collection and path]
    C --> D[Globus transfer task]
    D --> E[Destination collection: incoming files]
    E --> F[Verify source inventory, size and checksums]
    F --> G[Persistent IMG cache and full-project index]
    G --> H[Exact protein to full original scaffold retrieval]
```

Globus changes transport. Our project selection, source-release pinning, gene to
scaffold relationships and nucleotide validation still apply.

## Account, authorization and storage are separate

| Requirement | How to establish it |
|---|---|
| Globus identity | Sign in at [app.globus.org](https://app.globus.org/); NIH users can choose National Institutes of Health. |
| Server CLI authorization | Complete `globus login --no-local-server` on the machine controlling the workflow. |
| JGI authorization | Keep the independently authenticated JGI session/token for inventory, staging requests and status. |
| Source access | Use the collection and source path returned by JGI after staging. |
| Destination access | Identify a writable collection UUID and its collection-visible path; confirm that it maps to the intended disk. |

A browser sign-in does not authorize an unrelated server CLI. The official remote
login prints a URL, then accepts a one-time authorization code after browser
consent. No password or browser-cookie extraction is needed. Collections may ask
for additional consent or reauthentication; follow the exact CLI instruction.
See [CLI login](https://docs.globus.org/cli/reference/login/),
[collection consent](https://docs.globus.org/cli/quickstart/) and
[session renewal](https://docs.globus.org/cli/high-assurance/).

## Destination choices for this project

Prefer an institutional collection that exposes the persistent IMG cache's
filesystem. Confirm its mount mapping: the server path
`/netmnt/vast01/gp/home/tolstoy/IMG_cache` need not have the same name inside a
collection. Installing the CLI alone does not expose that directory through Globus.

NIH documents the **NIH HPC Data Transfer (Biowulf)** collection, UUID
`e2620047-6d04-11e5-ba46-22000b92c6ec`. Its documented storage is Biowulf home,
data and permitted shared directories. This does **not** establish access to our
VAST cache. Verify the actual collection and path before selecting a destination.
See [NIH collections](https://hpc.nih.gov/docs/globus/setup.php).

For a Mac destination, install and configure
[Globus Connect Personal for macOS](https://docs.globus.org/globus-connect-personal/install/mac/).
Enable the receiving folder in its access settings and keep the Mac and client
available during transfer. A Mac copy is separate from the server cache unless
explicitly imported. An existing institutional server collection avoids that
extra copy.

## JGI staging: browser and API

The [JGI FAQ](https://sites.google.com/lbl.gov/data-portal-help/home/faq) gives this
browser workflow: select files, choose **Download → Globus Download**, acknowledge
the data policy, enter the Globus username, and submit. After staging, use JGI's
link to choose the destination and start the transfer. JGI documents a 14-day
availability window; use the returned expiration date for each request.

The [JGI API tutorial](https://sites.google.com/lbl.gov/data-portal-help/home/tips_tutorials/api-tutorial)
describes a combined restoration/staging request containing `ids`,
`globus_user_name` and `api_version: "2"`. Organism context includes `file_ids`
and `top_hit`; obtain these from inventory, never derive them from a taxon number.
The download host is `https://files-download.jgi.doe.gov`. The current public
browser client uses `/filedownload/`; the live public API specification documents
`POST /download_files/` with `globus_user_name`. Both routes were tested below.
Recheck the live specification/browser request before automation. Save the returned request ID and status URL. Poll that
URL until ready; `globus_download_url` can appear before staging finishes. JGI
states include NEW, STAGING, PENDING, READY and EXPIRED. The tutorial inconsistently
mentions `send_email` in prose and `send_mail` in its payload; verify accepted
fields rather than treating the spelling as interchangeable. Our automation must
not enable notifications without authorization.

Use [JGI's download API reference](https://files-download.jgi.doe.gov/apidoc/)
to validate payloads. JGI's
[March 2026 announcement](https://sites.google.com/lbl.gov/data-portal-help/home/api-announcements)
recommends Globus for very large transfers and the download host for direct API
downloads.

## CLI procedure with explicit inputs

Install the official CLI into an explicitly chosen isolated environment; record
the resolved version for the actual run. Installation is not evidence of login.
See [installation guidance](https://docs.globus.org/cli/).

```bash
python3 -m venv /absolute/path/to/globus-venv
/absolute/path/to/globus-venv/bin/python -m pip install globus-cli
/absolute/path/to/globus-venv/bin/globus version
/absolute/path/to/globus-venv/bin/globus login --no-local-server
/absolute/path/to/globus-venv/bin/globus whoami
/absolute/path/to/globus-venv/bin/globus session show
```

The commands below assume this CLI is on PATH. Replace every uppercase placeholder
with the verified value from JGI or the destination collection. Use a dedicated
incoming directory. First list both locations:

```bash
globus ls 'SOURCE_COLLECTION_UUID:/JGI/STAGED/PATH/'
globus ls 'DESTINATION_COLLECTION_UUID:/CACHE/INCOMING/PATH/'
```

For one file, inspect the task before submitting:

```bash
globus transfer \
  'SOURCE_COLLECTION_UUID:/JGI/STAGED/PATH/FILE.tar.gz' \
  'DESTINATION_COLLECTION_UUID:/CACHE/INCOMING/PATH/FILE.tar.gz' \
  --verify-checksum --sync-level checksum --notify off --dry-run
```

After checking paths, submit the same command without `--dry-run`. Preserve its
task ID. For multiple files use an explicit reviewed batch manifest via `--batch`;
do not recursively copy an entire provider collection. A saved submission ID from
`globus task generate-submission-id`, supplied using `--submission-id`, supports
safe retries when task submission has an uncertain response. Check existing tasks
before submitting another. See [transfer options](https://docs.globus.org/cli/reference/transfer/).

Do not use destination mirroring/deletion options. Keep the existing cache intact.
Checksum synchronization can reuse identical destination files; transfer-level
verification does not establish biological mapping correctness.

## Monitoring and completion

```bash
globus task show 'TASK_UUID' --format json
globus task event-list 'TASK_UUID' --limit 10 --format json
globus task show 'TASK_UUID' --successful-transfers --format json
```

Inspect task status, bytes, faults and retrying/failed subtasks. A successful status
inspection command does not mean the task succeeded. Archive task JSON and file
events locally, along with JGI staging receipts. See
[task summaries](https://docs.globus.org/cli/reference/task_show/) and
[event logs](https://docs.globus.org/cli/reference/task_event-list/).

Report JGI staging, Globus transfer, local integrity checks and indexing separately.
The [Globus FAQ](https://docs.globus.org/faq/transfer-sharing/) currently documents
three active transfer tasks per user, with additional tasks queued, and automatic
transfer tuning. Hundreds of tiny tasks are not a throughput strategy. Preserve
receipts locally because provider task history has finite retention.

For unattended CLI use, the official tooling handles access/refresh credentials;
revocation, expired sessions or collection policies can still require interaction.
Keep credential stores outside Git. Do not reuse JGI tokens as Globus credentials.
The official [automation examples](https://github.com/globus/automation-examples)
illustrate OAuth and transfer workflows, but that repository is archived; use
current CLI/SDK references for implementation.

## Import into the IMG cache

After transfer, reconcile every file against the frozen JGI inventory: project,
taxon, source release, filename, expected byte size and provider checksum. Calculate
local SHA-256 and publish through the existing immutable cache machinery. Preserve
the original bundle or complete annotation/assembly pair. Build a full-project
GFF-to-scaffold index, then rerun exact original-scaffold retrieval. Merely copying
a bundle into a directory does not register or index it.

Retain a local manifest with configuration and inventory fingerprints, JGI request
and expiration, collection UUIDs and paths, Globus task/submission IDs, CLI version,
file checksums, integrity results and index receipts. Summarize measured outcomes
only in [project-evidence.json](../data/project-evidence.json). Follow
[cache publication and recovery](cache-and-recovery.md) and the
[IMG source memo](../skills/deepclust-img/references/memo.md).

## Verified boundary and remaining work

During the preceding investigation, authenticated JGI reads/downloads worked but
ordinary restoration submissions failed. JGI reported zero staging capacity;
the exact backend exception remains unknown. See
[restoration diagnostics](../skills/deepclust-img/references/restoration-diagnostics.md).
Globus has **not yet been demonstrated to bypass that admission blocker**.

Server CLI authorization subsequently succeeded as `tolstoy@nih.gov`. No owned
personal collections were returned. Listing the Biowulf collection requested
additional collection consent; its mapping to VAST remains unverified. Public
NCBI/NLM collection searches did not establish a destination for this cache.

The user selected the existing IMG cache disk. Globus Connect Personal 3.3.2 was
installed under `/home/tolstoy/.local/share/globus-connect-personal/` and registered
successfully with separate official `gcp_install` authorization.

| Receiving configuration | Verified value |
|---|---|
| Host | `cbbdev12.be-md.ncbi.nlm.nih.gov` |
| Collection name | `tolstoy-cbbdev12-IMG-incoming` |
| Collection UUID | `c9eb4d32-dc54-11f1-8b1d-0affd629e535` |
| Collection-visible and local directory | `/netmnt/vast01/gp/home/tolstoy/IMG_cache/globus_incoming` |
| Path permission | Read/write for that incoming directory, sharing disabled |
| Background receiver | Detached `globusconnectpersonal -start`; log outside repository at `/home/tolstoy/.local/share/globus-connect-personal/receiver.log` |

The receiver reported connected/idle, and an authenticated `globus ls` of the
incoming directory succeeded. `~/.globusonline/lta/config-paths` contains only the
incoming directory with flags `0,1`; the configuration root is mode 0700 and path
file mode 0600. Existing source objects and credentials are outside the exposed
path. No reboot autostart has been configured. Check receiver status after a host
restart before submitting transfers. This configuration is for this user's
account and does not establish a general institutional Globus service.
See [official Linux setup and path permissions](https://docs.globus.org/globus-connect-personal/install/linux/).

## Confirmed JGI Globus failure and controlled retry

The acquisition scope is **only the source IMG projects for the example proviral
parent-scaffold gap**. The full selected IMG/VR viral catalogue remains cached;
its referenced source taxon IDs are a different dataset. The proposed acquisition
of every source taxon in the entire catalogue was cancelled before launch.

A browser-submitted transfer from Globus Tutorial Collection 1 to our receiver
completed successfully, and its output was verified on VAST. This verifies the
external receiving data path. The correct public tutorial directory is
`/home/share/godata/`, not `/share/godata/`. Tutorial storage warnings describe
the demonstration source, not our cache.

Web-app consent and CLI consent are client-specific. A browser approval does not
necessarily grant the CLI a collection's `data_access` scope. A local-copy trial
within the unsubscribed Connect Personal collection was rejected with
`NotLicensedException`; this did not prevent the successful external tutorial
transfer and does not establish a need to purchase a subscription for JGI transfer.

JGI's identity check is `GET /globus/user_id/?username=...`, not the default
`/globus/username/` route with an added username parameter. It successfully resolved
the NIH username to the same Globus identity used by our CLI. The earlier 404
lookup therefore did not establish a missing account.

Fresh JGI inventory confirmed the exact archived bundle and restored GFF used in
the tests. Ordinary direct and grouped downloads of the restored GFF returned
success. An isolated comparison then used identical JSON against the documented
`POST https://files-download.jgi.doe.gov/download_files/` endpoint: ordinary
request succeeded, while adding only `globus_user_name` produced generic HTML
HTTP 500. The archived-file Globus request and browser-route request also failed.
No new JGI request was confirmed in history. Numerical results, task ID, request
trace IDs, exact runtime receipts and their fingerprints are consolidated in
[project-evidence.json](../data/project-evidence.json), record
`jgi_globus_diagnostics`.

This localizes the observed failure to JGI's Globus staging path. It rules out a
broken receiving directory and an unrecognized Globus username in these tests.
JGI also reports no staging capacity while personal daily quota remains unused.
The generic errors do not reveal whether that capacity state or another backend
fault causes the exception. Additional log access from JGI is required to establish
the exact exception. Replacing tokens or reinstalling the receiver is not supported
by the successful identity and ordinary-download controls.

For escalation to JGI, provide the ordinary-download success trace and the paired
Globus-failure trace from the evidence record, exact file and organism IDs, minimal
payload with no credentials, and the successful tutorial transfer task ID. Ask JGI
to inspect its Globus staging handler and capacity reporting. Contact is
[jdp@lbl.gov](mailto:jdp@lbl.gov). An explicitly authorized support message was submitted from tolstoy@nih.gov
and accepted by the NIH mail relay. A copy was subsequently submitted to
tolstoy@nih.gov. Relay acceptance does not establish delivery or a JGI reply.
Preserve the
runtime request journal and reconcile provider history before any further POST.
Existing source files and project indexing remain independent of failed staging.


## Large project listings versus selected downloads

Use the complete annotation/assembly bundle for each selected taxon rather than
selecting every file displayed under its project. Large SAM and protein-alignment
outputs are not needed for the gene-to-scaffold index. Inventory totals can cover
additional outputs/releases, so they are not unique assembly size estimates. The
selected transfer totals, inventory comparison and small-file failure controls
are documented in the main project PDF and records.imgvr_source_project_volume_20261109
in the one evidence file. Retain room for extracted FNA/GFF and derived indexes;
compressed source bytes alone do not establish peak local space requirements.


## Current account and replacement-token activation

Use **tolstoy@nih.gov** for this user's JGI account, Globus username, notifications
and replies. A newly uploaded OAuth response must be activated before workers
use it; saving credentials/jgi_login_response.json alone does not replace
jgi.token or the OAuth state. The replacement activated on November 9 identified
the intended NIH address in authenticated whoami. Its authorized one-file Globus
retry still returned HTTP 500 and created no request in history. The earlier
account mismatch is therefore not a sufficient explanation for that failure.

The renewal watcher holds the OAuth-state lock. Verify its recorded PID/command,
stop only that watcher, import the fresh response with the existing helper, and
restart detached renewal. Keep download/index workers and cached objects intact.
Full procedure: [JGI restoration diagnostics](../skills/deepclust-img/references/restoration-diagnostics.md).

The archive/delivery-delay banner precedes submission and is not acceptance.
Require a request ID/status URL and confirm it in My Requests. Neither a valid
token nor a successful Globus tutorial transfer proves that JGI has registered
its tape request.
