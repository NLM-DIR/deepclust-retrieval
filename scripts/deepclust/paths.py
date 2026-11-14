"""Resolve maintained helper paths without depending on their directory theme."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LOCATIONS = json.loads((ROOT / 'layout.json').read_text())


def script_path(name):
    """Return the canonical path for a registered helper basename; reject unknown names."""
    try:
        return ROOT / LOCATIONS[name]
    except KeyError:
        raise ValueError('Unknown or retired DeepClust helper: ' + name) from None
