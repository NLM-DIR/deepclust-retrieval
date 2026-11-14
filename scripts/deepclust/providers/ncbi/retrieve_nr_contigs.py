#!/usr/bin/env python3
"""Public-only NR retrieval for environments without the internal ID interface."""
if __package__ in (None, ""):
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[4]))
from scripts.deepclust.common.nucleotide_common import main

if __name__ == '__main__':
    main('nr')
