#!/usr/bin/env python3
"""Replay a real run offline and verify model identity, paths and island output."""
import argparse
import ast
import csv
import hashlib
import json
from pathlib import Path
import sys
import zipfile

import islands as tool


def check_program():
    tree = ast.parse(Path(tool.__file__).read_text())
    functions = {n.name for n in tree.body if isinstance(n, ast.FunctionDef)}
    names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
    if functions - names:
        raise ValueError(f"Unused functions: {functions - names}")
    modules = {n.module for n in ast.walk(tree) if isinstance(n, ast.ImportFrom)}
    modules.update(a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names)
    unexpected = {m.split(".")[0] for m in modules} - sys.stdlib_module_names - {"Bio", "pyrodigal"}
    if unexpected:
        raise ValueError(f"Unexpected dependencies: {unexpected}")


def verified_paths(c, checkpoint, families):
    rows = {}
    with checkpoint.open() as f, zipfile.ZipFile(c["alignment_zip"]) as z:
        meta = json.loads(next(f))
        source = meta.get("source", "search")
        if source not in ("paths", "search"):
            raise ValueError(f"Unknown checkpoint source {source}")
        print("Checking", "imported paths" if source == "paths" else "fresh search hits")
        for key in ("dbsize", "evalue", "maxb", "composition", "threshold", "seg", "prun",
                    "q300", "othr", "cthr", "mind", "lgap", "mode", "mcod", "pthr"):
            if c[key] != meta["settings"][key]:
                raise ValueError(f"Changed search setting {key}")
        if tool.sha256(Path(c["list"]).read_bytes()) != meta["list_sha256"]:
            raise ValueError("Changed arCOG list")
        if tool.sha256(Path(c["fasta"]).read_bytes()) != meta["fasta_sha256"]:
            raise ValueError("Changed protein FASTA")
        for line in f:
            if source == "paths":
                name, original, digest, hits = json.loads(line)
                if len(bytes.fromhex(original)) != 32 or tool.sha256(hits.encode()) != digest:
                    raise ValueError(f"Invalid imported path digest for {name}")
                if any(row.split("\t")[9] != name for row in hits.splitlines()):
                    raise ValueError(f"Wrong path family for {name}")
            else:
                name, digest, hits = json.loads(line)
                if tool.sha256(z.read(name + ".FASTA")) != digest:
                    raise ValueError(f"Changed profile {name}")
            if name in rows:
                raise ValueError(f"Duplicate profile {name}")
            rows[name] = hits
    if set(families) != set(rows) or len(families) != len(rows):
        raise ValueError("Incomplete or unexpected profiles")
    text = "".join(rows[x] for x in families)
    if source == "paths":
        return text, tool.resolve_paths(c, text)
    return tool.parse_hits(c, text)


def verify_table(table):
    lines = table.splitlines()
    if not lines or lines[0].split("\t") != list(tool.HEADER):
        raise ValueError("Invalid header")
    count = total = 0
    lowest, current = None, []
    for n, line in enumerate(lines[1:], 2):
        r = line.split("\t")
        if len(r) != 8:
            raise ValueError(f"Expected eight columns on line {n}")
        if r[0] == "===":
            if (not lowest or r[1] != lowest[1] or int(r[2]) != count
                    or r[5:] != ["", "", ""] or r[3:5] != current):
                raise ValueError(f"Invalid closing row on line {n}")
            count, lowest, current = 0, None, []
            total += 1
        else:
            if r[-1] not in ("", "+") or (current and current != r[3:5]):
                raise ValueError(f"Invalid seed or mixed contigs on line {n}")
            current = r[3:5]
            count += 1
            if r[-1] and (not lowest or int(r[5]) < lowest[0]):
                lowest = int(r[5]), r[0]
    if count:
        raise ValueError("Unclosed island")
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("config", "gene-table", "protein-fasta", "finder-genes", "checkpoint",
                 "paths", "domains", "islands"):
        parser.add_argument("--" + flag, type=Path, required=True)
    parser.add_argument("--circular", action="store_true")
    args = parser.parse_args()
    check_program()
    c = tool.configuration(args.config.resolve(), args.checkpoint.resolve().parent)
    c["fasta"] = str(args.protein_fasta)
    data = tool.saved_genes(args.gene_table, args.protein_fasta)
    loci = {f"{ct}_{i}": (ct, len(data.peptides[g.protein].rstrip("*")))
            for ct, genes in data.contigs.items() for i, g in enumerate(genes, 1)}
    finder = tool.finder_ids(args.finder_genes, loci)
    families = Path(c["list"]).read_text().split()
    paths, domains = verified_paths(c, args.checkpoint, families)
    if paths.encode() != args.paths.read_bytes():
        raise ValueError("Path table differs")
    calls = domains.splitlines()
    with args.domains.open(newline="") as f:
        saved = list(csv.reader(f))
    if len(calls) != len(saved):
        raise ValueError("Domain count differs")
    for n, (line, row) in enumerate(zip(calls, saved), 1):
        fields = line.split("\t")
        e = float(fields[10])
        if e >= 0.001:
            e = float(f"{e:.3f}")
        if ([row[k] for k in (9, 8, 4, 12, 5, 3, 11, 2, 6)]
                != [fields[k] for k in (0, 1, 2, 3, 4, 6, 7, 8, 9)] or float(row[10]) != e):
            raise ValueError(f"Domain {n} differs")
    first = tool.first_domains(args.domains, data.peptides)
    _, table = tool.classify(data, first, finder, tool.read_families(c["defense_list"]),
                             tool.read_families(c["housekeeping_list"]), args.circular)
    count = verify_table(table)
    if table.encode() != args.islands.read_bytes():
        raise ValueError("Island table differs")
    print(f"Verified {len(families)} profiles, {len(loci)} loci, {len(calls)} domains, {count} islands")
    print("Island SHA-256", hashlib.sha256(table.encode()).hexdigest())


if __name__ == "__main__":
    main()
