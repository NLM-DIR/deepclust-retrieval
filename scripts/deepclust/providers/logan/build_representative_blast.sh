#!/usr/bin/env bash
# Stream a complete LOGAN representative archive into an NCBI protein database.
set -euo pipefail

if [[ $# != 4 ]]; then
    echo "Usage: bash $0 INPUT.fa.zst OUTPUT_DIRECTORY EXPECTED_COMPRESSED_BYTES MAX_VOLUME_SIZE" >&2
    exit 2
fi
input=$1
output=$2
expected=$3
volume_size=$4
if [[ ! -f "$input" || "$input" != *.fa.zst || ! "$expected" =~ ^[1-9][0-9]*$ ]]; then
    echo "Supply a finished representative .fa.zst and its published byte count." >&2
    exit 1
fi
if [[ $(stat -c %s -- "$input") != "$expected" ]]; then
    echo "Compressed file size differs from the source object." >&2
    exit 1
fi
for tool in zstd makeblastdb blastdbcmd; do command -v "$tool" >/dev/null; done
stage="${output}.building"
if [[ -e "$output" || -L "$output" ]]; then
    echo "Output already exists: $output" >&2
    exit 1
fi
# mkdir also prevents concurrent writers from sharing an incomplete build.
mkdir -- "$stage"
name=$(basename "$input" .fa.zst)
prefix="$stage/$name"
zstd -dc -- "$input" | makeblastdb -in - -dbtype prot -blastdb_version 4 \
    -parse_seqids -max_file_sz "$volume_size" -title "$name" -out "$prefix" \
    > "$stage/makeblastdb.log" 2>&1
blastdbcmd -db "$prefix" -dbtype prot -info > "$stage/database-info.txt"
shopt -s nullglob
volumes=("$prefix".*.psq)
if (( ${#volumes[@]} == 0 )); then volumes=("$prefix.psq"); fi
for volume in "${volumes[@]}"; do
    [[ -s "$volume" ]]
    blastdbcmd -db "${volume%.psq}" -dbtype prot -info >/dev/null
    basename "${volume%.psq}"
done > "$stage/volumes.txt"
mv -T -- "$stage" "$output"
