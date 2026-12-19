#!/usr/bin/env python3
"""Render a single chromosome comparison from its saved, checksummed tables."""
import argparse
import csv
import hashlib
import io
import json
import re
from collections import Counter, defaultdict
from html import escape
from pathlib import Path
from urllib.parse import quote, urlsplit

FILES = {
    "reference.islands.tsv": "Reference islands",
    "islands.tsv": "Fresh islands",
    "annotations.tsv": "Gene annotations",
    "ArchProt.csv": "arCOG domains",
    "defense_finder_genes.tsv": "DefenseFinder genes",
    "comparison.islands.tsv": "Compare islands",
    "comparison.loci.tsv": "Compare loci",
    "summary.json": "Summary statistics",
}
OPTIONAL = {"normalized_comparison.tsv": "Normalized verification"}
ACCESSION = re.compile(r"\b(?:[A-Z]{2}_\d+|[A-Z]{3}\d{5,})\.\d+\b")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read_bundle(root):
    """Only read known data files, even if a manifest lists other paths."""
    files = {}
    for line in (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split(maxsplit=1)
        check(name in FILES or name in OPTIONAL, f"Unexpected file {name}")
        check(name not in files, f"Duplicate file {name}")
        data = (root / name).read_bytes()
        check(hashlib.sha256(data).hexdigest() == digest, f"Checksum mismatch for {name}")
        files[name] = data
    missing = FILES.keys() - files.keys()
    check(not missing, f"Missing from SHA256SUMS: {sorted(missing)}")
    return files


def table(data):
    return csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t")


def parse_islands(data, genes):
    """Index complete blocks by their ordered loci, including the terminal === row."""
    rows = data.decode("utf-8").splitlines()
    check(rows and len(rows[0].split("\t")) == 8, "Invalid island header")
    blocks, members, seeds, pending = {}, set(), set(), {}
    for line in rows[1:]:
        r = line.split("\t")
        check(len(r) == 8, "Expected eight island fields")
        if r[0] == "===":
            key = tuple(pending)
            check(key and len(key) == int(r[2]), "Wrong closing count")
            check(any(n in seeds for n in key), "Island has no seed")
            check(r[1] in {pending[n][0] for n in key if n in seeds}, "Invalid closing seed")
            blocks[key] = [*pending.values(), r]
            pending = {}
            continue
        n = int(r[5])
        check(n in genes and n not in members, f"Bad or duplicate gene order {n}")
        g = genes[n]
        check((r[4], r[6]) == (g["contig_id"], g["protein_id"]),
              f"Contig or protein mismatch at {n}")
        check(r[7] in ("", "+"), f"Invalid seed mark at {n}")
        members.add(n)
        if r[7]:
            seeds.add(n)
        pending[n] = r
    check(not pending, "Unclosed island")
    return blocks, members, seeds


def compare(old, new):
    """Match by actual shared gene positions, preserving splits and merges."""
    index = {n: key for key in new for n in key}
    previous = {n: key for key in old for n in key}
    for key, block in old.items():
        hits = list(dict.fromkeys(index[n] for n in key if n in index))
        if key in new:
            other = new[key]
            if block == other:
                kind = "Exact"
            elif [r[:7] for r in block[:-1]] == [r[:7] for r in other[:-1]] and (
                    [r[7] for r in block[:-1]] != [r[7] for r in other[:-1]]):
                kind = "Seed change"
            else:
                kind = "Row change"
        elif not hits:
            kind = "Lost"
        elif len(hits) > 1:
            kind = "Split"
        elif len({previous[n] for n in hits[0] if n in previous}) > 1:
            kind = "Merged"
        elif set(hits[0]) < set(key):
            kind = "Shorter"
        elif set(hits[0]) > set(key):
            kind = "Longer"
        else:
            kind = "Shifted"
        yield key, hits, kind
    for key in new:
        if previous.keys().isdisjoint(key):
            yield (), [key], "New"


def linked(text):
    """Escape supplied text and link versioned protein accessions."""
    def link(match):
        pid = match[0]
        return f'<a href="https://www.ncbi.nlm.nih.gov/protein/{pid}"><code>{pid}</code></a>'
    return ACCESSION.sub(link, escape(text))


def grid(headers, rows):
    head = "".join(f"<th>{label}</th>" for label in headers)
    body = "".join("<tr>" + "".join(f"<td>{item}</td>" for item in row) + "</tr>"
                   for row in rows)
    if not body:
        return "<p>None.</p>"
    return (f'<div class="scroll"><table><thead><tr>{head}</tr></thead>'
            f'<tbody>{body}</tbody></table></div>')


def span(key):
    return f"{key[0]}–{key[-1]}" if key else "—"


def downloads(files, base):
    url = urlsplit(base)
    check(base.strip() == base and base and not url.query and not url.fragment
          and "\\" not in base and not any(ord(c) < 32 for c in base)
          and ((url.scheme == "https" and url.netloc) or
               (not url.scheme and not url.netloc and not base.startswith("/"))),
          "Data links require an HTTPS URL or relative directory")
    labels = {**FILES, **OPTIONAL, "SHA256SUMS": "Checksums"}
    links = []
    for name, title in labels.items():
        if name in files or name == "SHA256SUMS":
            href = escape(base.rstrip("/") + "/" + name)
            links.append(f'<a href="{href}">{title}<small>{name}</small></a>')
    return '<div class="files">' + "".join(links) + "</div>"


def render(files, base, notes=None):
    notes = {} if notes is None else notes
    check(isinstance(notes, dict) and notes.keys() <= {"organism", "verification"}
          and all(isinstance(t, str) for t in notes.values()), "Invalid notes JSON")
    s = json.loads(files["summary.json"])
    annotations = list(table(files["annotations.tsv"]))
    genes = {int(g["gene_order"]): g for g in annotations}
    check(genes and len(genes) == len(annotations), "Empty or repeated gene order")
    first = annotations[0]
    ct = first["contig_id"]
    check(all(g["contig_id"] == ct for g in annotations), "Expected one chromosome")
    old, before, old_seeds = parse_islands(files["reference.islands.tsv"], genes)
    new, after, new_seeds = parse_islands(files["islands.tsv"], genes)
    changes = list(compare(old, new))
    counts = Counter(kind for key, _, kind in changes if key)
    audit = list(table(files["comparison.loci.tsv"]))
    loci = {int(r["order"]): r for r in audit}
    check(genes.keys() == loci.keys() and len(audit) == len(genes), "Different locus lists")
    for n, g in genes.items():
        row = loci[n]
        check(row["protein_id"] == g["protein_id"] and
              row["old_in_island"] == str(n in before) and row["new_in_island"] == str(n in after)
              and row["old_seed"] == ("+" if n in old_seeds else "")
              and row["new_seed"] == g["seed"] == ("+" if n in new_seeds else "")
              and bool(g["island"]) == (n in after)
              and row["new_families"].split(",")[0] == g["first_arCOG"],
              f"Inconsistent locus {n}")
    domains = defaultdict(list)
    for row in csv.reader(io.StringIO(files["ArchProt.csv"].decode("utf-8"))):
        domains[row[2], row[6]].append(row[10])
    calls = defaultdict(list)
    for row in table(files["defense_finder_genes.tsv"]):
        calls[row["hit_id"]].append(row["gene_name"])
    proteins = len({g["protein_id"] for g in annotations})
    identifiers = {r["protein_id"]: r for r in audit}
    metrics = {
        "reference_finder_loci": sum(r["old_finder"] == "True" for r in audit),
        "identical_family_lists": sum(r["old_families"] == r["new_families"]
                                      for r in identifiers.values()),
        "identical_first_family": sum(r["old_families"].split(",")[0] == r["new_families"].split(",")[0]
                                      for r in identifiers.values()),
        "reference_islands": len(old), "fresh_islands": len(new),
        "reference_genes": len(before), "fresh_genes": len(after),
        "reference_seed_count": len(old_seeds), "fresh_seed_count": len(new_seeds),
        "identical_blocks": counts["Exact"], "identical_memberships": len(old.keys() & new.keys()),
        "distinct_proteins": proteins, "fresh_finder_loci": len(calls),
        "fresh_domains": sum(map(len, domains.values())),
        "reference_sha256": hashlib.sha256(files["reference.islands.tsv"]).hexdigest(),
        "fresh_sha256": hashlib.sha256(files["islands.tsv"]).hexdigest(),
    }
    check(isinstance(s["reference_domains"], int) and s["reference_domains"] >= 0,
          "Invalid archived domain count")
    for name, value in metrics.items():
        check(s[name] == value, f"Inconsistent summary field {name}")

    def protein(n):
        return linked(genes[n]["protein_id"])

    def seeds(block, selected):
        return ", ".join(f"{n} {protein(n)}" for n in block if n in selected) or "—"

    bounds = {n for n, g in genes.items() if g["excluded_negative"] == "+"}
    cuts = before & bounds
    check(not after & bounds, "A fresh boundary is inside a fresh island")
    evidence = []
    for n in sorted(cuts, reverse=True):
        g = genes[n]
        family = g["first_arCOG"]
        values = domains.get((g["protein_id"], family))
        check(values, f"No domain for boundary {n}")
        evidence.append([n, protein(n), escape(loci[n]["old_families"]) or "—",
                         escape(family), escape(", ".join(values))])

    changed_seeds = []
    for n in sorted(old_seeds ^ new_seeds, reverse=True):
        sources = calls.get(f"{ct}_{n}", [])
        changed_seeds.append([n, protein(n), "Added" if n in new_seeds else "Removed",
                              escape(genes[n]["first_arCOG"]) or "—",
                              escape(", ".join(sources)) or "—"])

    def diagram(key):
        cells = []
        for n in key:
            style = "cut" if n in cuts else "retained" if n in after else "lost"
            cells.append(f'<i class="{style}" title="Gene {n}"></i>')
        return '<div class="strip" aria-hidden="true">' + "".join(cells) + "</div>"

    diffs = []
    for key, hits, kind in changes:
        if kind == "Exact":
            continue
        ranges = "<br>".join(f"{span(k)} ({len(k)})" for k in hits)
        diffs.append([kind, f"{span(key)} ({len(key)})" if key else "—", ranges or "—",
                      diagram(key) if key else "—", ", ".join(str(n) for n in key if n in cuts) or "—"])
    totals = [
        ["Islands", len(old), len(new)], ["Genes inside islands", len(before), len(after)],
        ["Seed loci", len(old_seeds), len(new_seeds)],
        ["DefenseFinder loci", s["reference_finder_loci"], len(calls)],
        ["arCOG domains", s["reference_domains"], s["fresh_domains"]],
    ]
    tiles = "".join(f'<div><b>{v}</b>{label}</div>' for label, v in [
        ("Exact matches", counts["Exact"]), ("Shorter", counts["Shorter"]),
        ("Split", counts["Split"]), ("Seed changes only", counts["Seed change"])])
    index = []
    for k in sorted(old.keys() | new.keys(), reverse=True):
        index.append([span(k), len(k), seeds(k, old_seeds) if k in old else "—",
                      seeds(k, new_seeds) if k in new else "—"])
    organism = f'<i>{linked(notes["organism"])}</i> · ' if notes.get("organism") else ""
    verification = notes.get("verification", "")
    extra = f'<h3>Additional verification</h3><p>{linked(verification)}</p>' if verification else ""
    accession = escape(ct)
    record = f'<a href="https://www.ncbi.nlm.nih.gov/nuccore/{quote(ct, safe="")}">{accession}</a>'
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{accession} · Defense island comparison</title>
<style>{STYLE}</style>
</head>
<body>
<header><div class="wrap">
<nav><a href="#changes">Island changes</a> <a href="#evidence">Evidence</a>
<a href="#all">All islands</a> <a href="#files">Data files</a></nav>
<p class="label">{record} · {escape(first['assembly'])} · {escape(first['topology_used'])} grouping</p>
<h1>Defense island comparison</h1>
<p>{organism}{len(genes):,} coding loci · {proteins:,} distinct protein IDs</p>
<p class="lead"><strong>{counts['Exact']} of {len(old)}</strong> reference islands matched exactly.
The fresh analysis retained <strong>{len(old_seeds & new_seeds)} of {len(old_seeds)}</strong>
reference seeds and added <strong>{len(new_seeds - old_seeds)}</strong>.</p>
</div></header>
<main class="wrap">
<section><h2>Reference and fresh results</h2>
<div class="tiles">{tiles}</div>
{grid(["Measure", "Reference", "Fresh"], totals)}
<p>Exact matches include all eight columns and the closing row.
{len(old.keys() & new.keys())} islands had identical membership.
{len(before - after)} genes left islands and {len(after - before)} joined.</p>
</section>
<section id="changes"><h2>Island changes</h2>
<p>Ranges follow gene order. Counts in parentheses include both ends.
Each strip follows one reference island, one cell per gene. New islands have no reference strip.</p>
<p class="key"><i class="retained"></i> Retained <i class="cut"></i> Fresh boundary
<i class="lost"></i> Other excluded gene</p>
{grid(["Change", "Reference", "Fresh", "Reference genes", "Boundary positions"], diffs)}
<h3>Changed seed marks</h3>
{grid(["Gene", "Protein", "Seed", "Fresh first arCOG", "Fresh DefenseFinder call"], changed_seeds)}
</section>
<section id="evidence"><h2>Housekeeping boundaries inside reference islands</h2>
<p>{len(cuts)} reference island genes were classified as boundaries in the fresh run.
The E-values below come from the fresh domain table. A dash means no listed assignment.</p>
{grid(["Gene", "Protein", "Reference families", "Fresh first arCOG", "E-value"], evidence)}
<p>Of {proteins:,} proteins, {s['identical_family_lists']:,} had identical ordered family lists
and {s['identical_first_family']:,} had the same first family, including proteins unassigned in both runs.
The tables alone cannot establish why a family assignment changed.</p>
{extra}</section>
<section id="all"><h2>All island ranges</h2>
<details><summary>Show gene orders and seed proteins</summary>
<p>Each range appears once. When a range changes, its original and fresh versions occupy separate rows.</p>
{grid(["Range", "Genes", "Reference seeds", "Fresh seeds"], index)}</details>
</section>
<section id="files"><h2>Data files</h2>
<p>The generator checked each input file against SHA256SUMS. In comparison tables,
<code>old</code> refers to the reference and <code>new</code> to the fresh run.</p>
{downloads(files, base)}</section>
</main>
</body>
</html>
"""


STYLE = """
*{box-sizing:border-box}
body{margin:0;color:#132e3c;background:#fafbf8;font:16px/1.55 system-ui,sans-serif}
.wrap{width:min(1060px,92%);margin:auto}
header{background:#102e3d;color:white;padding:24px 0}
header a,.label{color:#a8ede3}
nav{display:flex;flex-wrap:wrap;gap:1.5rem;border-bottom:1px solid #45616a;padding-bottom:16px}
h1,h2{letter-spacing:-.035em;line-height:1.15;margin:.4em 0}
h1{font-size:clamp(2rem,5vw,4rem)}
h2{font-size:clamp(1.6rem,4vw,2rem)}
p{max-width:82ch}
.lead{font-size:1.23rem}.lead strong{color:#ffcd70}
a{color:#00665e;text-underline-offset:.2em}
a:focus-visible,summary:focus-visible{outline:3px solid #da8720;outline-offset:2px}
section{padding:24px 0;border-bottom:1px solid #d1dedc}
.tiles,.files{display:grid;grid-template-columns:repeat(4,1fr);gap:14px;margin:24px 0}
.tiles div,.files a{border-top:3px solid #00665e;padding:.6rem 0}
.tiles b{display:block;font-size:2rem}
.scroll{overflow:auto;margin:18px 0}
table{width:100%;text-align:left;font-size:.94rem;border-collapse:collapse;font-variant-numeric:tabular-nums}
th,td{padding:10px 12px;border-bottom:1px solid #d1dedc}
thead{background:#e2ece9}tbody tr:nth-child(even){background:#eff5f2}
tbody tr:hover{background:#dfeee9}
code{white-space:nowrap}
.strip{display:flex;gap:2px;min-width:145px;max-width:320px}
.strip i{flex:1;height:18px;border-radius:2px}
.key i{display:inline-block;width:.85rem;height:.85rem;margin:0 .2rem 0 .8rem}
.retained{background:#177b70}.cut{background:#ab4127}
.lost{background:repeating-linear-gradient(135deg,#e6e7e0 0 3px,#b9bfb6 3px 5px)}
.files{grid-template-columns:1fr 1fr}
.files a{font-weight:650;overflow-wrap:anywhere;border-top-width:1px}
small{display:block;font-weight:400;color:#435e68}
summary{cursor:pointer;color:#00665e;font-weight:650}
@media(max-width:680px){.tiles{grid-template-columns:1fr 1fr}.files{grid-template-columns:1fr}}
@media print{header,header a,.label,.lead strong{background:white;color:#132e3c}nav{display:none}
.scroll{overflow:visible}body,table{font-size:9pt}.strip,.key{print-color-adjust:exact}tr{break-inside:avoid}}
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", required=True, type=Path, help="Comparison directory with SHA256SUMS")
    parser.add_argument("--data-base", required=True, help="HTTPS or report-relative link directory")
    parser.add_argument("--output", required=True, type=Path, help="New HTML file")
    parser.add_argument("--notes", type=Path, help="Optional JSON with organism and verification strings")
    args = parser.parse_args()
    try:
        notes = json.loads(args.notes.read_text(encoding="utf-8")) if args.notes else {}
        html = render(read_bundle(args.results), args.data_base, notes)
        with args.output.open("x", encoding="utf-8") as out:
            out.write(html)
    except (ValueError, KeyError, IndexError, TypeError, OSError, csv.Error) as error:
        parser.error(str(error))
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
