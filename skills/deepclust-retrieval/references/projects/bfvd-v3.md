# BFVD v3 analysis

## Publication and release

Kim RS, Pimenova O, Levy Karin E, Mirdita M and Steinegger M. **BFVD v3—the
atlas of predicted viral protein structures.** *Nucleic Acids Research*,
published 23 November 2026, gkag1206.
[doi:10.1093/nar/gkag1206](https://doi.org/10.1093/nar/gkag1206).

The [official BFVD v3 distribution](https://bfvd.steineggerlab.workers.dev/)
identifies release `2025_03_v3`: 5,776,417 predicted structures based on
individual UniProt 2025_03 viral sequences, each at most 2,000 amino acids.
Its metadata identifies sequences by UniProt accession. It does not contain a
cluster-membership column or a GenBank protein-to-nucleotide map.

## Modeled sequences versus original UniProt proteins

**Do not assume that the Foldseek database contains the complete original
UniProt sequence.** Its sequence records describe modeled residues and can omit
unknown `X` residues. BFVD `A0A0B4VFB8` has 300 residues in the Foldseek
database, whereas the UniProt 2025_03 sequence (UniSave entry version 35),
current UniProt sequence and GenBank `AJD19984.1` have 302 residues, including
`X` at positions 168–169. The 300-residue BFVD sequence equals the source
sequence after removing those two `X` residues. The source protein's A20 hash
is present in the IPG index; the modeled-sequence hash is absent.

In the 395,789-accession modeled-hash-missing selection, 34,711 accessions were
active in UniProt release 2026_04. Their modeled sequences were identical to
the current UniProt sequence for 245 accessions, equaled that sequence after
removing `X` for 33,034, and differed in other ways for 1,432. These are counts
within this selection, not estimates for the entire BFVD release. Retrieve the
original, version-appropriate UniProt sequence before calculating its hash.

## Modeled-sequence A20 hashes

The published Foldseek database contains the protein sequence and header
databases. Extract the required database components and export FASTA with a
compatible `mmseqs convert2fasta`; do not assume the metadata itself contains
protein sequences. These are **modeled**, not necessarily full source,
sequences. Preserve each original BFVD accession and validate the exported
sequence count and modeled lengths against the metadata.

Use the existing DeepClust A20 implementation: uppercase amino acids, remove
one terminal `*`, preserve internal stops and other ASCII symbols, and hash the
normalized sequence bytes with SHA-256. Record invalid sequences separately.
Do not infer accession identity from a hash alone without checking source and
coverage. In the November 2026 BFVD dataset all 5,776,417 FASTA records matched
the metadata accession and length, none had a terminal `*`, and there were
3,577,986 distinct A20 hashes.

The 3,577,986 distinct-hash count and any duplicate-sequence histogram derived
from these records describe modeled sequences, not necessarily complete original
UniProt sequences. In particular, the 10,037 accessions sharing the most
common modeled sequence have not yet been shown to have identical full source
sequences.

The explicitly configured example project directory is
`{{site.paths.cbb_root}}/BFVD_v3`; its compressed FASTA and accession/hash
table are `bfvd_v3_proteins.faa.gz` and `bfvd_v3_protein_sha256.sorted.tsv.gz`.
The accession-to-hash table retains all 5,776,417 entries and is sorted by
SHA-256, then accession; its columns are accession, hash and modeled length.
Do not assume this machine-specific path is writable by other users.

The GenBank protein-to-A20 mapping is kept separately in the configured
`genbank_sha256.sqlite` database. Its `genbank_to_sha256` view exposes distinct
protein accession and hexadecimal hash pairs. New lookups retrieve only IPG
group IDs and the requested protein accessions. Match
these hashes to `bfvd_v3_protein_sha256.sorted.tsv.gz` to obtain BFVD modeled-sequence
matches without duplicating the two mappings. The modeled-sequence caveat
above still applies; the independently retrieved current UniProt hashes in
`bfvd_missing_source_mapping_with_methods.tsv.gz` are distinct evidence.

The builder looks up each distinct hash directly in the live IPG `ipg_info`
table and retrieves protein accessions from the matching `ipg_report` group.
It does not retrieve or rehash the stored IPG sequence for each lookup. NCBI's Seq-id choices
identify GenBank/EMBL/DDBJ and third-party records by codes 5, 6, 13, 16, 17
and 18. In a 91-group check against public IPG rows, observed codes 5, 6, 13,
16 and 18 corresponded to INSDC protein accessions. Code 17 was not observed
in that check. Source filtering is performed inside the IPG query; unresolved
hash/group results remain visible. The live data are not a pinned snapshot.

## Website clusters

The publication describes MMseqs2 sequence clusters at 30% minimum sequence
identity and 90% coverage. These are separate from structural-similarity
neighbors and from the older BFVD v2 representative collection.

The website API exposes an entry and its `cluster_id` at
`https://bfvd.foldseek.com/api/cluster/<accession>` and a cluster's member
accessions at
`https://bfvd.foldseek.com/api/cluster/<accession>/members?format=accessions`.
Its taxon-search API can return accession and cluster ID in batches; apply
explicit request limits and validate against the complete metadata. A
taxon-filtered query can omit entries whose cluster LCA is missing: for this
release, 135 omitted entries were recovered by individual entry lookups. The
validated consolidated table has 5,776,417 unique accession assignments, no
missing accessions and no duplicates. It is available in the example project
as `bfvd_v3_website_clusters.tsv`.

The website's reported `len` did not always match the metadata; for
`A0A023IZF3` it reported 390 while its downloaded FASTA and release metadata
both gave 388 residues. Use the actual protein sequence and release metadata
for sequence-length validation, and document any website discrepancies.

## Hash-to-accession mapping

An existing hash-only IPG index permits a digest-set comparison but contains no
protein accessions. When IPG use is explicitly authorized, see the separate
[internal IPG hash-table reference](../../../deepclust-nr/references/ipg-hash-lookup.md)
for representative-accession lookup, sequence verification and coverage
limits. Report matches, no-row responses and errors separately; an IPG miss is
not automatically an NR or GenBank absence. Source-specific nucleotide
retrieval is a separate step and requires the appropriate provider procedure.

In the November 2026 comparison of **modeled sequences** against the historical
IPG20 index, 3,195,676 of 3,577,986 distinct hashes were present and 382,310
were absent. Counting BFVD accessions, 5,380,628 had a present hash and 395,789
had an absent hash. Because modeled sequences can omit source `X` residues, these
numbers are not a valid missing-source-protein count. The historical IPG export
also has undocumented upstream normalization and coverage. Do not label these
as counts of proteins absent from current IPG, NR or GenBank. The stopped status
run based on that selection must not be resumed as a source-sequence comparison.

## UniProt-to-INSDC protein mapping

For the same 395,789-accession selection, current UniProt 2026_04 identified
361,076 deleted entries and two demerged entries; these were not compared with
current sequences. Among 34,711 active entries, 31,336 were mapped to at least
one INSDC protein by an A20 hash of the full current UniProt sequence, with the
IPG table's stored sequence and length verified. A further 3,356 had an EMBL /
GenBank / DDBJ protein accession in the UniProt entry; 19 remained unresolved.
Their explicit mapping methods appear in
`bfvd_missing_source_mapping_with_methods.tsv.gz`. `ALT_SEQ`, `ALT_TERM`, and
`ALT_INIT` cross-reference flags are retained: a UniProt cross-reference is an
identifier relationship, not proof of identical protein sequences.

For example, UniProt `N0BHC5` cross-references GenBank `AGK62418.1`; their
857-residue sequences differ at four positions encoded with `B` or `J` in the
GenBank record. Their exact A20 hashes differ, although the GenBank sequence's
hash is present in the live IPG table. An exact-hash miss therefore cannot be
reported as absence of a GenBank accession.

UniProt's ID-mapping service returned no results for four deleted test entries
whose historical INSDC accessions are available from their UniSave archives.
For inactive entries, UniSave returns archived versions, with the newest first;
its text entry provides `DR   EMBL` protein accessions. Record the historical
entry version, source accession and cross-reference status. An inactive UniProt
entry and an unavailable INSDC protein record are distinct statuses; check the
latter separately. Do not infer sequence identity from the archived link.

To obtain nucleotide accessions for linked INSDC proteins, query public NCBI
IPG, preserving the IPG group and every reported nucleotide accession. Reuse a
verified identical-sequence IPG group once and retain all BFVD-to-protein
relationships. A nucleotide accession identifies a complete source record; an
IPG position is a coding interval, not the whole record. An IPG miss or request
failure must be recorded separately. If only accessions are requested, do not
download nucleotide sequences.

The internal ID2 service can also retrieve protein records in GenPept format
and expose their `coded_by` nucleotide accessions. For example, internal ID2
returned `AGK62418.1` with `coded_by="KC248011.1:1..2574"`. Batch protein
accessions through `idfetch -idfile /dev/stdin -bulk-retrieval -t 4 -c 1`
using an explicit ID2 configuration; parse the exact protein version and all
accessions in each `coded_by` expression. Preserve the complete expression,
including joins, strand and partial coordinates. Report missing records,
missing qualifiers and unparseable expressions separately. The protein record
is held in memory for parsing; no nucleotide sequences need to be retrieved.
This obtains the nucleotide source referenced by each protein record and does
not establish the complete set of identical-protein occurrences in IPG.

For BFVD accession-to-nucleotide mapping, use
`scripts/deepclust/providers/ncbi/bfvd_glink_accessions.py`. Resolve exact
protein accession versions to GIs through ID, request `protein_nuccore` links
from GLink in batches of at most 3,000 GIs, and resolve nucleotide GIs to
accession versions in ID. The endpoint is
`https://pubmed.ncbi.nlm.nih.gov/api/links`, passed explicitly as `--glink-url`.
GLink can return multiple links and their coordinates; retain all links and
the coordinates as returned, without assuming their coordinate convention.
Report missing ID mappings and missing GLink links separately. A successful
GLink response can omit GIs with no links. The accession export retains its
existing three columns and does not download nucleotide sequences. An earlier
IQ run database cannot be reused for a GLink run: provide a separate explicit
database path and preserve the old data unless deletion is requested.
