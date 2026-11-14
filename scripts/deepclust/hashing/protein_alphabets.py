"""BLAST-compatible protein hash alphabets, shared with the original NR workflow."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
from scripts.deepclust.common.script_config import source_setting
ALPHABET_SOURCE = source_setting(__file__, "source")
BLAST_GROUPS = {int(k): v for k, v in source_setting(__file__, "groups").items()}

def alphabet_spec(alphabet):
    """Record the exact bytes hashed, not just the number of residue groups."""
    if alphabet == 20:
        return {"alphabet": 20, "encoding": "uppercase-original-v1",
                "normalization": "uppercase; remove one terminal *"}
    return {"alphabet": alphabet, "encoding": "blast-group-first-letter-v1",
            "groups": BLAST_GROUPS[alphabet], "unknown": "X",
            "normalization": "uppercase; remove one terminal *; translate",
            "source": ALPHABET_SOURCE}

def translation_table(alphabet):
    if alphabet == 20:
        return None
    # BLAST maps residues outside these groups to one extra sentinel. Use X
    # for that sentinel and the first ASCII letter of each group as its label.
    table = bytearray(b"X" * 256)
    for group in BLAST_GROUPS[alphabet].split():
        for residue in group.encode("ascii"):
            table[residue] = ord(group[0])
    return bytes(table)
