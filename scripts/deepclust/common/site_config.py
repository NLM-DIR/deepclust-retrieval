#!/usr/bin/env python3
"""Render site placeholders in a JSON configuration using explicit files."""
import argparse
import json
import re
from pathlib import Path

PLACEHOLDER = re.compile(r"\{\{site\.([A-Za-z0-9_.]+)\}\}")


def resolve(value, site):
    if isinstance(value, dict):
        result = {}
        for key, item in value.items():
            rendered_key = resolve(key, site)
            if rendered_key in result:
                raise ValueError("Site placeholders produce duplicate JSON keys")
            result[rendered_key] = resolve(item, site)
        return result
    if isinstance(value, list):
        return [resolve(item, site) for item in value]
    if not isinstance(value, str):
        return value

    def replace(match):
        result = site
        for key in match.group(1).split('.'):
            if not isinstance(result, dict) or key not in result:
                raise ValueError('Missing site setting: ' + match.group(1))
            result = result[key]
        if not isinstance(result, str) or not result or result.startswith('YOUR_') or result.startswith('/absolute/path/to/'):
            raise ValueError('Site setting is empty or still a placeholder: ' + match.group(1))
        return result

    return PLACEHOLDER.sub(replace, value)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--site-config', type=Path, required=True)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    site = json.loads(args.site_config.read_text())
    source = json.loads(args.input.read_text())
    result = resolve(source, site)
    with args.output.open('x') as out:
        json.dump(result, out, indent=2, ensure_ascii=False)
        out.write('\n')


if __name__ == '__main__':
    main()
