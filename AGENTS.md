# Project contract

- Git identity email: `tolstoy@nih.gov`.
- Pass inputs, accessions/run IDs, cache/output paths, executables and credentials
  explicitly. Store configurable runtime defaults and source releases outside code.
- Retrieve full original nucleotide contigs, not only CDS regions. Preserve every
  original BLAST field, protein sequence, duplicate and one-to-many relationship.
- Do not translate nucleotide sequences or validate translations unless the user
  explicitly requests it. Do not assume a genetic code for identifier-based retrieval.
- Use official mappings. Do not silently substitute a newer assembly or infer a
  parent from a homologous sequence. SRC/MERC LOGAN trials are documented candidates.
- Reuse the persistent IMG full-project cache and completed source indexes. Full
  IMG bundles/annotation-and-assembly pairs are authorized for selected projects;
  retain verified originals and indexes for future searches. Do not prune them
  automatically. Respect each explicitly requested ranked batch/range.
- Reuse LOGAN BLAST databases. Stream construction and remove owned temporary
  compressed/decompressed full FASTA only after successful DB validation. Extract
  full matching contigs with `blastdbcmd`.
- Read the relevant source memo before changes; document verified findings and
  source-specific limitations. Historical notes do not override this contract.
- Keep secrets, cookies, token responses, database credentials, live caches and
  large data out of Git. Use the sample configs as templates, not job defaults.
- Run the relevant fixture tests. Do not execute a production download/search as
  a routine test. Check worker identity before signaling a live job.
