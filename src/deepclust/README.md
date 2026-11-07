# DeepClust stream inspection

[fasta_stream_audit.cpp](fasta_stream_audit.cpp) reads a decompressed FASTA stream, checksums its exact original bytes with MD5, counts records and sequence symbols, and retains the first ten records for validation. It publishes progress without writing the complete uncompressed FASTA. Build with C++17 and OpenSSL libcrypto; the Python verification driver builds it automatically on VAST.

[fasta_sha256.cpp](fasta_sha256.cpp) reads multiline FASTA from standard input, uppercases sequences, removes one terminal stop, applies a supplied 256-byte alphabet table, and emits one lowercase SHA-256 per protein. Rejects empty sequences, sequence whitespace, and data before the first header. `LOGAN.hash_centroids.py` supplies the existing NR tables, compiles the helper on VAST, and handles split zstd decompression, sorting, compression, and publication.
