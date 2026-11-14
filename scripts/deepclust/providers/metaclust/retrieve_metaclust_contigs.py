#!/usr/bin/env python3
"""Retrieve full metaclust nucleotide records for the source-specific hit list."""

# Support direct CLI execution as well as package imports.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[4]))
from scripts.deepclust.common.nucleotide_common import main

if __name__ == '__main__':
    main('metaclust')
