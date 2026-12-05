# Checking UniProt accession status in batches

The [UniProt REST API documentation](https://www.uniprot.org/help/api_queries)
describes search, pagination and fields. To check current UniProtKB status for
explicit accessions, query `https://rest.uniprot.org/uniprotkb/search` with an
expression such as `accession:(P21405 OR A0A023IZF3 OR Q15086)`, JSON format,
`fields=accession` and a sufficient page size. URL-encode the query. The JSON
results include `primaryAccession`, `entryType` and, for inactive entries,
`inactiveReason` when available. Keep the original input identifier even if
UniProt reports a merge or replacement; do not silently substitute identifiers.

In a live 2026-11-28 test, 100 accession conditions worked and 200 returned
HTTP 400: the API reported a maximum of 100 OR conditions. Paginate if a
response has more results than its page size; check `x-total-results` and the
release header. Report an omitted input as **not returned**, not as deleted,
unless an authoritative entry explicitly reports deletion. HTTP or parsing
failures remain errors. Record release identifiers, retries, completeness and
per-status counts; use explicitly configured request and concurrency limits.

UniProt returned HTTP 429 during a BFVD batch run with ten concurrent requests.
On rate limiting, use a shared cooldown across workers, honor `Retry-After` when
present, and reduce concurrency within the user's authorized settings. If
retries continue to receive 429, stop submitting new batches and preserve the
completed-batch journal. Resume failed and unfinished batches; never classify a
request error as a deleted or missing protein. Record concurrency changes and
keep source identity and batch membership stable when resuming.

The tested response identified `P21405` as active, `A0A023IZF3` as inactive
and deleted, and `Q15086` as inactive and merged. A separate
`/uniprotkb/accessions` test did not return inactive records, so it alone is
not suitable for counting deletions. The bulk ID Mapping API is documented by
[UniProt](https://www.uniprot.org/help/id_mapping_prog), with up to 100,000
input identifiers per job. On 2026-11-28 a small test returned a server-side
I/O error; a submitted job or an omitted ID is not proof of a biological status.

For BFVD, distinguish the current UniProtKB status of an accession from whether
its BFVD sequence hash was found in the historical IPG export. The latter is a
digest-set comparison with an older index and does not prove current NR or
GenBank absence. BFVD Foldseek modeled sequences can omit `X` residues present
in the original UniProt sequences, making a missing-hash selection invalid for
the original proteins. Retrieve the version-appropriate source sequences before
repeating the source-protein comparison. See [BFVD v3 analysis](bfvd-v3.md).
