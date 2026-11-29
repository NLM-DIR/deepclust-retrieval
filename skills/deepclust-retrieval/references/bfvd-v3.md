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

## Protein sequences and A20 hashes

The published Foldseek database contains the protein sequence and header
databases. Extract the required database components and export FASTA with a
compatible `mmseqs convert2fasta`; do not assume the metadata itself contains
protein sequences. Preserve each original BFVD accession and validate the
exported sequence count and lengths against the metadata.

Use the existing DeepClust A20 implementation: uppercase amino acids, remove
one terminal `*`, preserve internal stops and other ASCII symbols, and hash the
normalized sequence bytes with SHA-256. Record invalid sequences separately.
Do not infer accession identity from a hash alone without checking source and
coverage. In the November 2026 BFVD dataset all 5,776,417 FASTA records matched
the metadata accession and length, none had a terminal `*`, and there were
3,577,986 distinct A20 hashes.

The explicitly configured example project directory is
`/netmnt/vast01/cbb01/tolstoy/BFVD_v3`; its compressed FASTA and accession/hash
table are `bfvd_v3_proteins.faa.gz` and `bfvd_v3_protein_sha256.tsv.gz`.
Do not assume this machine-specific path is writable by other users.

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
[internal IPG hash-table reference](../../deepclust-nr/references/ipg-hash-lookup.md)
for representative-accession lookup, sequence verification and coverage
limits. Report matches, no-row responses and errors separately; an IPG miss is
not automatically an NR or GenBank absence. Source-specific nucleotide
retrieval is a separate step and requires the appropriate provider procedure.

In the November 2026 comparison against the historical IPG20 index, 3,195,676
of the 3,577,986 **distinct** BFVD A20 hashes were present and 382,310 were
absent. Counting BFVD accessions rather than distinct hashes, 5,380,628 had a
present hash and 395,789 had an absent hash. This is a digest-set comparison
against an October 2026 export with
undocumented upstream normalization and coverage; it is not a count of proteins
absent from current NR or GenBank. The result is recorded as
`bfvd_v3_ipg_hash_counts.json` in the example project.
