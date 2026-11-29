# Internal IPG protein hash lookup

This is a separate, NCBI-internal route for requests that explicitly authorize
using the IPG table to compare protein sequences. It does not replace the
public-IPG-first nucleotide retrieval procedure in the NR skill.

## Table and query

The Cassandra table `ipg_storage.ipg_info` has `hash` (blob primary key),
`accession` (ASCII), `ipg` (integer), `length`, `sequence` (blob) and `created`
(timestamp). A parameterized lookup by a 32-byte digest returns at most one
table row:

```sql
SELECT accession, ipg, length, sequence
FROM ipg_storage.ipg_info WHERE hash = ?;
```

Use an explicitly configured, authorized NCBI connection. Keep credentials
outside scripts, command output, logs, and the repository. Pass the binary
SHA-256 digest, not its 64-character hexadecimal string. Batch requests with
bounded concurrency and preserve per-item failures separately from no-row
results; record the source, settings and collection time.

The table returns **one representative accession**, not all accessions in
the IPG group. Its representatives are not necessarily GenBank accessions.
An IPG group can contain multiple source proteins and nucleotide records. To
retrieve all occurrences or filter to a source, use an explicitly authorized
group-expansion procedure. A table miss means only that this table returned no
row; it does not prove absence from NR, GenBank or historical releases.

## A20 compatibility and verification

The established A20 procedure uppercases the sequence, removes one terminal
`*`, preserves internal stops and other ASCII residue symbols, and hashes the
resulting bytes with SHA-256. The historical IPG export did not document the
upstream normalization or its exact biological coverage. For each live hit,
compare the stored `sequence` and `length` with the normalized input before
reporting an exact sequence mapping. Record mismatches and query failures
separately. Do not use an unverified digest-only match to claim exact sequence
identity.

On 2026-11-28, a sequential test of the first 100 BFVD v3 proteins returned
91 rows and 9 no-row responses. All 91 returned sequences matched the inputs.
For example, BFVD `A0A023JJJ4` matched representative `AHJ39159.1`, IPG
`48451265`, length 121. This is a small test, not an estimate of total coverage.
The tested BFVD inputs were modeled sequences; some omit `X` residues present
in the original UniProt proteins. A missing modeled-sequence hash is therefore
not evidence that the source protein is missing. See the separate
[BFVD v3 reference](../../deepclust-retrieval/references/bfvd-v3.md).

## Historical hash-only export

The local index at `/netmnt/vast01/cbb01/tolstoy/IPG/ID-9406/exact_index_v1`
contains sorted binary hashes and a prefix index. It was built from a 2026-10-29
internal export that selected **only `hash`**; neither that export nor the
binary index contains accessions or IPG identifiers. Its manifest reports
1,328,153,131 distinct hashes and an undocumented upstream hash encoding.
Comparing with it is useful as a digest-set comparison, but its misses and hits
cannot by themselves establish GenBank presence or exact sequence equivalence.
Use the live table or an explicitly authorized hash-and-accession export to
obtain representative accession mappings.
