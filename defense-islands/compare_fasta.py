#!/usr/bin/env python3
"""Compare two linear annotations of the same chromosome using genomic coordinates."""
import argparse
import csv
import hashlib
import io
import json
from collections import Counter, defaultdict
from html import escape
from pathlib import Path
from urllib.parse import quote

from generate_report import STYLE, check, linked, grid, table, parse_islands, downloads

PREDICTION = ("annotations.tsv", "islands.tsv", "ArchProt.csv", "defense_finder_genes.tsv")
COLUMNS = ("gene_order", "protein_id", "start", "end", "strand", "first_arCOG",
           "defensefinder", "seed", "excluded_negative", "island")


def load_run(folder):
    genes = {}
    for r in table((folder / "annotations.tsv").read_bytes()):
        n = int(r["gene_order"])
        check(n == len(genes) + 1 and int(r["end"]) >= int(r["start"]) > 0
              and r["strand"] in ("+", "-") and r["topology_used"] == "linear",
              f"Expected ordered linear annotations at gene {n}")
        genes[n] = r
    check(len({g["contig_id"] for g in genes.values()}) == 1, "Expected one chromosome")
    blocks, members, seeds = parse_islands((folder / "islands.tsv").read_bytes(), genes)
    check(members == {n for n, g in genes.items() if g["island"]} and
          seeds == {n for n, g in genes.items() if g["seed"] == "+"}, "Inconsistent island calls")
    for block in blocks.values():
        for r in block[:-1]:
            g = genes[int(r[5])]
            check(r[1] == g["start"] + ".." + g["end"] and r[2] == g["strand"],
                  f"Island coordinate mismatch at {r[0]}")
    return genes, list(blocks), seeds


def location(g):
    return int(g["start"]), int(g["end"]), g["strand"]


def stop(g):
    lo, hi, strand = location(g)
    return (hi if strand == "+" else lo), strand


def match_genes(a, b):
    """Accept only unambiguous matches. Never pair by order or protein label."""
    pairs, status = {}, {}
    for key, label in ((location, "exact"), (stop, "changed_start")):
        left, right = defaultdict(list), defaultdict(list)
        for n, g in a.items():
            left[key(g)].append(n)
        for n, g in b.items():
            right[key(g)].append(n)
        for k in left.keys() & right.keys():
            if len(left[k]) == len(right[k]) == 1:
                i, j = left[k][0], right[k][0]
                if i not in pairs:
                    pairs[i], status[i] = j, label
    return pairs, status


def bounds(genes, block):
    return min(int(genes[n]["start"]) for n in block), max(int(genes[n]["end"]) for n in block)


def describe(genes, key):
    if not key:
        return [""] * 5
    lo, hi = bounds(genes, key)
    return [f"{key[0]}–{key[-1]}", lo, hi, len(key),
            ",".join(genes[n]["protein_id"] for n in key if genes[n]["seed"])]


def compare(native, predicted):
    a, original, seeds_a = native
    b, called, seeds_b = predicted
    ct = a[1]["contig_id"]
    check(ct == b[1]["contig_id"], "Chromosome IDs differ")
    pairs, status = match_genes(a, b)
    mapped = set(pairs.values())
    gene_rows = []
    changes = []
    stable = Counter()
    for i, j in [(i, pairs.get(i)) for i in a] + [(None, j) for j in b if j not in mapped]:
        label = status.get(i, "native_only" if i else "predicted_only")
        row = [label] + [genes.get(n, {}).get(c, "") for genes, n in [(a, i), (b, j)] for c in COLUMNS]
        gene_rows.append(row)
        if i in seeds_a and j in seeds_b:
            stable[label] += 1
        if (i in seeds_a) != (j in seeds_b) or (i in seeds_a and label != "exact"):
            changes.append(["Both" if i in seeds_a and j in seeds_b else
                            ("Native only" if i in seeds_a else "FASTA only"),
                            label.replace("_", " "), linked(a[i]["protein_id"]) if i else "—",
                            escape(b[j]["protein_id"]) if j else "—"])

    counts = Counter(status.values())
    totals = dict(chromosome=ct, native_genes=len(a), predicted_genes=len(b),
                  exact_genes=counts["exact"], changed_start_genes=counts["changed_start"],
                  native_unpaired=len(a)-len(pairs), predicted_unpaired=len(b)-len(pairs),
                  native_seeds=len(seeds_a), predicted_seeds=len(seeds_b),
                  exact_seeds=stable["exact"], changed_start_seeds=stable["changed_start"],
                  native_only_seeds=len(seeds_a)-sum(stable.values()),
                  predicted_only_seeds=len(seeds_b)-sum(stable.values()),
                  native_islands=len(original), predicted_islands=len(called),
                  native_island_genes=sum(map(len, original)), predicted_island_genes=sum(map(len, called)))
    for name in ("first_arCOG", "defensefinder", "excluded_negative"):
        totals[f"exact_genes_changed_{name}"] = sum(
            a[i][name] != b[j][name] for i, j in pairs.items() if status[i] == "exact")

    # A span counts once even if it overlaps multiple shorter intervals.
    rows, seen, summary = [], set(), Counter()
    spans = {y: bounds(b, y) for y in called}
    for x in original:
        lo, hi = bounds(a, x)
        linked_rows = []
        for y, (start, end) in spans.items():
            overlap = min(hi, end) - max(lo, start) + 1
            if overlap < 1:
                continue
            seen.add(y)
            same_span = (lo, hi) == (start, end)
            same_members = Counter(location(a[i]) for i in x) == Counter(location(b[j]) for j in y)
            same_pairs = {pairs.get(i) for i in x} == set(y)
            same_seeds = same_members and Counter(location(a[i]) for i in x if i in seeds_a) == Counter(
                location(b[j]) for j in y if j in seeds_b)
            linked_rows.append(describe(a, x) + describe(b, y) +
                               [overlap, same_span, same_members, same_pairs, same_seeds])
        if linked_rows:
            for name, k in [("identical_spans", -4), ("exact_member_sets", -3),
                            ("paired_member_sets", -2), ("exact_members_and_seeds", -1)]:
                summary[name] += any(row[k] for row in linked_rows)
            rows.extend(linked_rows)
            summary["native_with_overlap"] += 1
        else:
            rows.append(describe(a, x) + describe(b, ()) + [0] + [False] * 4)
    for y in called:
        if y not in seen:
            rows.append(describe(a, ()) + describe(b, y) + [0] + [False] * 4)
    totals.update({k: summary[k] for k in ("identical_spans", "exact_member_sets",
                   "paired_member_sets", "exact_members_and_seeds", "native_with_overlap")})
    totals["predicted_with_overlap"] = len(seen)
    return totals, gene_rows, rows, changes


def tsv(columns, rows):
    f = io.StringIO()
    writer = csv.writer(f, delimiter="\t", lineterminator="\n")
    writer.writerow(columns)
    writer.writerows(rows)
    return f.getvalue().encode("utf-8")

def report(s, rows, changes, files, base, native_base, note):
    ct = escape(s["chromosome"])
    stats = [
        ["Coding loci", s["native_genes"], s["predicted_genes"]],
        ["Seeds", s["native_seeds"], s["predicted_seeds"]],
        ["Islands", s["native_islands"], s["predicted_islands"]],
        ["Genes inside islands", s["native_island_genes"], s["predicted_island_genes"]],
        ["Loci without a unique counterpart", s["native_unpaired"], s["predicted_unpaired"]],
        ["Seed marks without a paired seed", s["native_only_seeds"], s["predicted_only_seeds"]],
    ]
    metrics = [("Exact spans", "identical_spans"), ("Exact gene sets", "exact_member_sets"),
               ("Exact gene sets and seeds", "exact_members_and_seeds"),
               ("Same genes allowing changed starts", "paired_member_sets")]
    cards = "".join(f'<div><b>{s[k]} / {s["native_islands"]}</b>{title}</div>' for title, k in metrics)
    def render_row(r):
        def label(i):
            return f"{r[i]} · {r[i+3]} genes<br><small>{r[i+1]:,}..{r[i+2]:,}</small>" if r[i] else "—"
        if r[-1]:
            result = "Same genes and seeds"
        elif r[-3]:
            result = "Seed marks differ"
        elif r[-2]:
            result = "Same gene pairs, starts differ"
        elif r[-5]:
            result = "Different members"
        else:
            result = "No overlap"
        return [label(0), label(5), f"{r[-5]:,}", "Yes" if r[-4] else "No", result]
    headers = ["Native range · bp", "FASTA range · bp", "Overlap (bp)", "Same span", "Membership"]
    different = grid(headers, (render_row(r) for r in rows if not r[-1]))
    same = grid(headers, (render_row(r) for r in rows if r[-1]))
    download_links = downloads(files, base)
    native_links = downloads({"annotations.tsv", "islands.tsv"}, native_base).replace("Fresh islands", "Native islands")
    return f"""<!doctype html>
<html lang="en"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{ct} · Nucleotide FASTA comparison</title>
<style>{STYLE}</style></head>
<body>
<header><div class="wrap">
<nav><a href="#seeds">Seeds</a><a href="#ranges">Island ranges</a><a href="#files">Files</a></nav>
<p class="label"><a href="https://www.ncbi.nlm.nih.gov/nuccore/{quote(s['chromosome'], safe='')}">{ct}</a> · Linear grouping</p>
<h1>Native CDSs and FASTA predictions</h1>
<p class="lead">Of {s['native_seeds']} native seeds, <strong>{s['exact_seeds']}</strong> matched exactly
and <strong>{s['changed_start_seeds']}</strong> matched at the same stop with a different start.
The FASTA run produced <strong>{s['predicted_islands']}</strong> islands.</p>
</div></header><main class="wrap">
<section><h2>One chromosome, two annotations</h2>
<p>{linked(note)}</p>
{grid(["Measure", "Native CDSs", "FASTA only"], stats)}
<p>Matching used both nucleotide endpoints and strand. Among the {s['native_genes']:,} native genes,
{s['exact_genes']:,} matched exactly and {s['changed_start_genes']:,} more had a unique match with the
same strand and stop coordinate but a different start. For a reverse-strand gene the stop is the lower coordinate.
Generated IDs and gene order were never used to pair genes.</p>
<p>Among exact coordinate matches, {s['exact_genes_changed_first_arCOG']} changed first arCOG,
{s['exact_genes_changed_defensefinder']} changed DefenseFinder status and
{s['exact_genes_changed_excluded_negative']} changed housekeeping boundary status.</p></section>
<section id="seeds"><h2>Seeds without an exact seed match</h2>
<p>“Both” marks a seed pair with a changed start. Native protein accessions link to NCBI.
FASTA identifiers are local to the prediction run.</p>
{grid(["Seed in", "Gene match", "Native protein", "FASTA protein"], changes)}
</section>
<section id="ranges"><h2>Island agreement</h2>
<div class="tiles">{cards}</div>
<p>{s['native_with_overlap']} native islands and {s['predicted_with_overlap']} FASTA islands overlap
at least one island in the other run. A span runs from the lowest start to the highest end, inclusive.
Exact gene sets require identical coordinates and strands for all members. The last measure
also accepts the unique changed-start pairs.</p>
<h3>Changed or unmatched islands</h3>
<p>Each row represents one overlapping pair or an island with no overlap. A split or merge can
produce multiple rows. Each range uses its own gene order with nucleotide coordinates beneath it.</p>
{different}
<details><summary>Islands with identical members and seed marks</summary>{same}</details>
</section>
<section id="files"><h2>FASTA predictions and comparisons</h2>
<p>These comparison tables use genomic coordinates. The native and predicted orders can differ.</p>
{download_links}
<h3>Native CDS run</h3>{native_links}
</section></main></body></html>
"""


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for option in ("native", "predicted", "output", "html", "finder-genes"):
        p.add_argument("--" + option, required=True, type=Path)
    for option in ("data-base", "native-base", "note"):
        p.add_argument("--" + option, required=True)
    args = p.parse_args()
    if args.output.exists() or args.html.exists():
        p.error("Choose a new results directory and HTML path")
    totals, genes, rows, changes = compare(load_run(args.native), load_run(args.predicted))
    fields = ["range", "bp_start", "bp_end", "count", "seeds"]
    labels = ["overlap_bp", "same_span", "exact_members", "paired_members", "exact_members_and_seeds"]
    files = {}
    for name in PREDICTION:
        path = args.finder_genes if name == "defense_finder_genes.tsv" else args.predicted / name
        files[name] = path.read_bytes()
    files["comparison.islands.tsv"] = tsv(
        [f"{side}_{k}" for side in ("native", "predicted") for k in fields] + labels, rows)
    files["comparison.loci.tsv"] = tsv(
        ["match"] + [f"{side}_{k}" for side in ("native", "predicted") for k in COLUMNS], genes)
    files["summary.json"] = (json.dumps(totals, indent=2) + "\n").encode()
    html = report(totals, rows, changes, files, args.data_base, args.native_base, args.note)
    args.output.mkdir()
    with (args.output / "SHA256SUMS").open("x", encoding="utf-8") as manifest:
        for name, data in files.items():
            with (args.output / name).open("xb") as f:
                f.write(data)
            print(hashlib.sha256(data).hexdigest(), name, sep="  ", file=manifest)
    with args.html.open("x", encoding="utf-8") as f:
        f.write(html)
    print(json.dumps(totals, indent=2))


if __name__ == "__main__":
    main()
