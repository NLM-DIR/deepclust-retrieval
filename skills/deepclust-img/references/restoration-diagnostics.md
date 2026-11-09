# Distinguish JGI restoration failures from local storage

Use this procedure when restoration submissions fail, files remain PURGED, or a
user cannot see supposedly submitted requests in My Requests. It does not authorize
local cache pruning or contact with JGI support on the user's behalf.

## Diagnose before submitting again

1. Check the batch's restoration SQLite journal and authenticated request history.
   A local plan or awaiting_restoration row is not an accepted provider request.
   Preserve submitting/submission_uncertain entries until reconciled with history.
2. Query authenticated `https://files.jgi.doe.gov/whoami/` and inspect only
   `available_disk_space` and `daily_disk_remaining` in user-facing diagnostics.
   The first is provider-side staging capacity; it is unrelated to local free disk.
   Missing/invalid values establish an unknown capacity response, not disk full.
3. JGI's current browser checks both values before submission. If staging capacity
   is zero, it takes its RESTORE_DISK_SPACE / "disk full" branch. If the personal
   daily allowance is zero, it takes a different quota branch. Do not conflate them.
4. A successful download validates download access, not restoration service health.
   Preserve HTTP status, backend version and `http_x_request_id` from each failed
   request. Do not log Authorization, cookies, OAuth responses or full user profiles.
5. For an authorized retry after reconciliation, use a small known project and
   exact file/context IDs. Stop POST retries when capacity is insufficient. Keep
   existing accepted-request polling and ready-file transfers independent.

## Verified observations and limits

On the 2026-11-09 investigation, the documented `/request_archived_files/` route
and the current browser's `/filerestore/` route both returned generic HTML HTTP500
responses, including a minimal documented payload. Authenticated whoami/history
reads and downloads worked. Capacity reporting independently showed no available
staging capacity, with unused personal daily allowance. This establishes a current
provider-side admission blocker. It does not expose the precise exception behind
the generic HTTP500, or distinguish a physically full disk from broken capacity
reporting. The browser endpoint was NOT a successful workaround.

The browser route and capacity gate were verified in the publicly served frontend
`https://data.jgi.doe.gov/static/js/main.cbda27ac.js`, rather than guessed. Recheck
current frontend/docs before reusing that version-specific observation. Public
API docs are `https://files.jgi.doe.gov/apidoc/?format=openapi`.

`manage_img_restoration.check_restoration_capacity` now performs the provider
capacity gate before new submissions. It skips new-staging requirements for files
already cached or covered by accepted requests, so existing polling can continue.
The capacity endpoint is in external source_releases.json. Errors preserve the
cache and cannot create a false successful/uncertain submission receipt when no
POST was attempted. Runtime diagnostic artifacts remain in the affected batch;
numerical findings are in the one data/project-evidence.json evidence file.

## What the user can do

My Data Portal → My Requests is at https://data.jgi.doe.gov/mydata?mdp=My+Requests.
No user cleanup/cancel/purge operation was found in the public API specification or
reviewed help pages. Do not invent one, delete local data, or imply downloading a
file immediately releases JGI's copy. JGI documents a normal 14-day restored-file
availability period. Direct provider-side capacity/reporting problems to
jdp@lbl.gov with request trace IDs and affected file IDs; send nothing without the
user's authorization. A user-interface option not exposed in reviewed docs cannot
be ruled out, so describe the boundary as "no documented cleanup control found."

References: [JGI FAQ](https://sites.google.com/lbl.gov/data-portal-help/home/faq),
[My Data Portal help](https://sites.google.com/lbl.gov/data-portal-help/home/tips_tutorials/my-data-portal),
[API tutorial](https://sites.google.com/lbl.gov/data-portal-help/home/tips_tutorials/api-tutorial).


## Controlled Globus probe

See repository docs/globus-jgi.md and records.jgi_globus_diagnostics in the one
evidence file. A successful real tutorial transfer into VAST verifies receiver
connectivity. JGI's /globus/user_id/ lookup verifies username resolution. Compare
the same restored file's grouped ZIP request with and without globus_user_name
using the documented /download_files/ endpoint. Record traces and provider history;
never accept an HTML HTTP500 as a registered request. Ordinary HTTP200/ZIP paired
with Globus HTTP500 isolates the staging branch, not its precise internal error.
The 2026-11-09 controlled retry reproduced that distinction.

## Account identity and activating a replacement response

The user's current instruction is to use tolstoy@nih.gov for JGI, Globus,
notifications and replies. Do not choose an alternate account from historical
ORCID/contact metadata. Check authenticated whoami/email_address after activating
new credentials and compare with the intended identity. Use
/globus/user_id/?username=tolstoy%40nih.gov to validate the Globus username.

A replacement credentials/jgi_login_response.json is an upload, not automatically
the live jgi.token or OAuth state. Compare file modification times without
printing secrets. Validate that the replacement response is usable before
changing a running renewal process. The current refresh watcher holds its OAuth
state lock for its lifetime, so a second importer cannot run alongside it:

1. Read the renewal launch receipt and verify the exact live PID/command line.
2. Stop only that matching renewal watcher; leave download/index workers intact.
3. Run jgi_token_refresh.py with explicit --state-file, --token-file and
   --import-response paths to atomically activate the uploaded response.
4. Restart --watch detached with explicit timing settings and record its launch.
   Preserve a working renewal watcher even if import fails; do not silently lose
   automatic renewal. Never re-import an older response after token rotation.
5. Verify authenticated profile and request history. Reconcile uncertain prior
   submissions before an authorized small retry; save response and trace ID.

The replacement activated on 2026-11-09 identified the intended NIH account.
Globus staging still returned generic HTTP500, staging capacity remained zero,
personal quota remained unused, and history showed no new request. This rules out
the previously observed account mismatch as a sufficient explanation of that
retry. It does not identify the provider's precise server exception. Current
receipts and numerical results are in the consolidated evidence file.

The web warning about archived files and delivery taking up to a day appears
before acceptance. It does not establish a registered restoration request.
Require an accepted request ID/status URL and confirm it in My Requests.

## Support correspondence

The user explicitly authorized an email to JGI. It was submitted as Igor Tolstoy
<tolstoy@nih.gov> to jdp@lbl.gov with Reply-To tolstoy@nih.gov through the local
NIH relay. The send receipt and complete message are private runtime artifacts
under the batch's globus/support_mail directory. Relay acceptance and absence
from the local queue do not prove delivery to JGI or a support reply. Do not send
duplicate messages or assume authorization for future correspondence.
