#!/usr/bin/env python3
"""Search one LOGAN run and validate Illumina assemblies or Nanopore predictions."""
import argparse
from collections import Counter
import csv
import gzip
import json
import math
import os
from pathlib import Path
import resource
import shlex
import subprocess
import sys

from Bio import SeqIO

import reassemble_profile as core
from reassemble_profile import dump, log, require

FIELDS = (
    "qseqid sseqid qlen slen qstart qend sstart send pident nident length "
    "mismatch gapopen gaps evalue bitscore score qseq sseq"
).split()
LOCATION = "contig start end strand partial".split()


def load(path):
    return json.loads(path.read_text())


def rows(path):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def validate(cfg):
    pair = (cfg["platform"], cfg["layout"])
    require(
        pair in (("ILLUMINA", "PAIRED"), ("OXFORD_NANOPORE", "SINGLE")),
        "Unsupported platform/layout",
    )
    paired = pair[0] == "ILLUMINA"
    require(cfg["run"] in cfg["source_url"] and cfg["etag"], "Check run URL and ETag")
    require(
        cfg["release"] and cfg["source_url"].startswith("https://"),
        "Missing release or HTTPS source",
    )
    require(
        0 < cfg["prediction_workers"] <= cfg["workers"] - 4
        and (not paired or 0 < cfg["mapping_workers"] <= cfg["workers"] - 4),
        "Check worker budget",
    )
    require(cfg["discovery_evalue"] > 0 and cfg["profile_columns"] > 0, "Invalid thresholds")
    require(
        0 < cfg["final_min_coverage"] <= 100 and cfg["final_length_gt"] >= 0,
        "Invalid final filters",
    )
    require(
        cfg["diamond_sensitivity"]
        in ("sensitive", "more-sensitive", "very-sensitive", "ultra-sensitive"),
        "Specify DIAMOND sensitivity",
    )
    require(Path(cfg["output"]).is_absolute(), "Output must be absolute")
    tools = ["diamond", "prodigal", "hhsearch", "curl", "zstd"]
    if paired:
        tools.extend(["fastq", "minimap", "saute"])
    for key in tools:
        tool = Path(cfg[key])
        require(
            tool.is_absolute() and tool.is_file() and os.access(tool, os.X_OK),
            f"Missing executable {tool}",
        )
    for key in ("bait_fasta", "hhlib", "database"):
        require(Path(cfg[key]).is_absolute(), f"Use an absolute path for {key}")
    if paired:
        sra = Path(cfg["sra_path"])
        require(
            sra.is_absolute() and sra.stat().st_size == cfg["sra_bytes"],
            "SRA path or size mismatch",
        )
        require(cfg["expected_spots"] > 0 and cfg["expected_bases"] > 0, "Missing input counts")
        require("saute_min_hit_len" in cfg, "Specify the SAUTE minimum hit length")
        core.saute_length_args(cfg)
    else:
        require("comparison" not in cfg, "Paired assembly comparison requires Illumina input")
    require(Path(cfg["hhlib"]).is_dir(), "Missing HHLIB")
    for suffix in ("_hhm.ffdata", "_hhm.ffindex"):
        require(Path(cfg["database"] + suffix).is_file(), f"Missing profile {suffix}")
    names = list(core.read_fasta(Path(cfg["bait_fasta"])))
    require(names and names == cfg["queries"], "Expected the configured query accessions in order")
    require("contigs" in cfg["expected_predictions"], "Provide the source contig count")


def diamond_commands(cfg, out):
    db = str(out / "predictions.dmnd")
    threads = str(cfg["workers"])
    make = [
        cfg["diamond"],
        "makedb",
        "--in",
        str(out / "predictions.faa.gz"),
        "--db",
        db,
        "--threads",
        threads,
    ]
    search = [
        cfg["diamond"],
        "blastp",
        "--query",
        cfg["bait_fasta"],
        "--db",
        db,
        "--threads",
        threads,
        "--tmpdir",
        str(out),
        "--" + cfg["diamond_sensitivity"],
        "--no-ranking",
        "--max-target-seqs",
        "0",
        "--max-hsps",
        "0",
        "--evalue",
        str(cfg["discovery_evalue"]),
        "--outfmt",
        "6",
        *FIELDS,
        "--out",
        str(out / "reported.tsv"),
    ]
    return make, search


def selected_hits(out, cutoff):
    """Apply strict inequality to reported E-values. Keep all HSPs and exact copies."""
    with (out / "reported.tsv").open() as f:
        for hit in csv.DictReader(f, fieldnames=FIELDS, delimiter="\t"):
            require(None not in hit and None not in hit.values(), "Invalid DIAMOND record")
            value = float(hit["evalue"])
            require(math.isfinite(value) and value >= 0, "Invalid E-value")
            if value < cutoff:
                yield hit


def located_hits(cfg, out):
    ids = {h["sseqid"] for h in selected_hits(out, cfg["discovery_evalue"])}
    loc = {r["protein"]: r for r in rows(out / "predictions.tsv.gz") if r["protein"] in ids}
    require(loc.keys() == ids, "Missing prediction coordinates")
    for h in selected_hits(out, cfg["discovery_evalue"]):
        feature = loc[h["sseqid"]]
        require(h["qseqid"] in cfg["queries"] and h["slen"] == feature["aa"], "Mismatched hit")
        yield {**h, **{key: feature[key] for key in LOCATION}}


def collect(cfg, out):
    contigs, proteins, counts = set(), set(), Counter()
    with (out / "hits.tsv").open("x") as f:
        writer = csv.DictWriter(
            f, fieldnames=FIELDS + LOCATION, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for h in located_hits(cfg, out):
            writer.writerow(h)
            counts[h["qseqid"]] += 1
            contigs.add(h["contig"])
            proteins.add(h["sseqid"])
    stats = dict(
        alignments=sum(counts.values()),
        predictions=len(proteins),
        contigs=len(contigs),
        alignments_per_query=dict(counts),
    )
    dump(out / "discovery.json", stats)
    log("DIAMOND", stats)
    return contigs


def check_pairs(out, expected):
    mates = [SeqIO.parse(out / f"mates_{i}.fastq", "fastq") for i in (1, 2)]
    count = 0
    for x, y in zip(*mates, strict=True):
        require(
            x.id.endswith("/1") and y.id.endswith("/2") and x.id[:-2] == y.id[:-2],
            f"Unpaired reads at record {count + 1}",
        )
        count += 1
    require(count == expected, "Retained FASTQ count mismatch")


def hit_predictions(out):
    """Keep each hit prediction once, with the original protein ID."""
    pending = {h["sseqid"] for h in rows(out / "hits.tsv")}
    with gzip.open(out / "predictions.faa.gz", "rt") as f:
        for name, seq in core.fasta(f):
            if name in pending:
                pending.remove(name)
                yield name, name, seq
    require(not pending, "Missing predicted protein")


def run(cfg):
    out = Path(cfg["output"])
    if out.exists():
        # A launcher may already have opened its log and staged the run inputs.
        allowed = {out / name for name in ("run.pid", "run.log", "reassemble.json")}
        if cfg["platform"] == "ILLUMINA":
            allowed.add(Path(cfg["sra_path"]))
        require(
            all(
                item in allowed and item.is_file() and not item.is_symlink()
                for item in out.iterdir()
            ),
            "Output directory contains prior results",
        )
    resource.setrlimit(resource.RLIMIT_AS, (cfg["memory_bytes"],) * 2)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    make, search = diamond_commands(cfg, out)
    out.mkdir(exist_ok=True)
    dump(out / "settings.json", dict(cfg, make_database=make, diamond_command=search))

    # Record the executable arguments, including each Prodigal batch and HHsearch segment.
    def record(event, args):
        if event == "subprocess.Popen":
            log("exec", shlex.join(args[1]))

    sys.addaudithook(record)
    head = subprocess.run(
        [
            cfg["curl"],
            "--silent",
            "--show-error",
            "--fail",
            "--location",
            "--head",
            cfg["source_url"],
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    headers = {
        k.lower(): v.strip()
        for k, v in (s.split(":", 1) for s in head.stdout.splitlines() if ":" in s)
    }
    require(
        headers.get("etag") == cfg["etag"]
        and headers.get("content-length") == str(cfg["source_bytes"]),
        "LOGAN object changed",
    )
    stats = core.predict(cfg, out)
    require(
        all(stats.get(k) == v for k, v in cfg["expected_predictions"].items()),
        f"Unexpected input or predictions: {stats}",
    )
    for cmd in (make, search):
        subprocess.run(cmd, cwd=out, check=True)
    selected = collect(cfg, out)
    if selected:
        core.recover(cfg, out, stats, selected)
    if cfg["platform"] == "OXFORD_NANOPORE":
        summary = dict(
            run=cfg["run"],
            hit_contigs=len(selected),
            status="classified predictions" if selected else "no hits",
        )
        summary.update(
            core.classify_proteins(cfg, out, hit_predictions(out), "hit_predictions.faa")
        )
        dump(out / "summary.json", summary)
        log("Complete", summary)
        return
    summary = dict(
        run=cfg["run"],
        hit_contigs=len(selected),
        recruited_pairs=0,
        saute_min_hit_len=cfg["saute_min_hit_len"],
        status="no hits",
    )
    if selected:
        summary["recruited_pairs"] = core.recruit(cfg, out)
        check_pairs(out, summary["recruited_pairs"])
        summary["status"] = "no pairs"
    if summary["recruited_pairs"]:
        core.assemble(cfg, out)
        summary.update(core.classify(cfg, out))
        summary["status"] = (
            "classified" if summary["accepted"] + summary["rejected"] else "no paths"
        )
    dump(out / "summary.json", summary)
    log("Complete", summary)


def distribution(hits, score_field):
    return {
        "count": len(hits),
        "sorted_bits": sorted(float(h[score_field]) for h in hits),
        "sorted_evalues": sorted(float(h["evalue"]) for h in hits),
    }


def coverage(hsps, ids, low, high):
    """Union on the fixed control contig, with 1-based inclusive CDS coordinates."""
    covered, identical, subjects = set(), set(), set()
    for h in hsps:
        if h["sseqid"] not in ids:
            continue
        pos = int(h["qstart"]) - 1
        for q, s in zip(h["qseq"], h["sseq"], strict=True):
            if q == "-":
                continue
            pos += 1
            if s != "-" and low <= pos <= high:
                covered.add(pos)
                subjects.add(h["sseqid"])
                if q == s:
                    identical.add(pos)
        require(pos == int(h["qend"]), "Bad query span in BLASTN input")
    return dict(
        contigs=sorted(ids),
        selected=len(ids),
        overlapping_cds=len(subjects),
        covered_bp=len(covered),
        identical_bp=len(identical),
        coverage_pct=round(100 * len(covered) / (high - low + 1), 4),
    )


def reference_check(out, spec, code, query):
    """Compare one path at a time. Never concatenate fragments or infer missing bases."""
    cds = SeqIO.read(spec["genbank_region"], "fasta").seq
    a, b = spec["region_cds"]
    require(1 <= a <= b <= len(cds) and spec["strand"] in ("+", "-"), "Check reference coordinates")
    cds = cds[a - 1 : b]
    if spec["strand"] == "-":
        cds = cds.reverse_complement()
    protein = cds.translate(table=code, cds=True)
    require(str(protein) == query, "GenBank translation differs from the supplied query")
    coding = cds[:-3]
    if "blast_query" in spec:
        control = SeqIO.read(spec["blast_query"], "fasta")
        lo, hi = spec["query_cds"]
        region = control.seq[lo - 1 : hi]
        if spec["query_strand"] == "-":
            region = region.reverse_complement()
        require(spec["query_strand"] in ("+", "-") and region == cds, "Control CDS mismatch")
    details = []
    for record in SeqIO.parse(out / "assembly.fna", "fasta"):
        dna = record.seq
        aa = dna.translate(table=code)
        if aa.endswith("*"):
            aa = aa[:-1]
        offset = protein.find(aa)
        detail = dict(
            path=record.id,
            length_nt=len(dna),
            exact_protein=aa == protein,
            exact_coding_bases=dna == coding or dna == cds,
            exact_cds_including_stop=dna == cds,
        )
        if aa and offset >= 0:
            detail["exact_residues"] = [offset + 1, offset + len(aa)]
            detail["missing_residue_intervals"] = [
                [i, j] for i, j in [(1, offset), (offset + len(aa) + 1, len(protein))] if i <= j
            ]
        if len(aa) == len(protein):
            detail["aa_differences_1based"] = [
                i for i, (x, y) in enumerate(zip(aa, protein), 1) if x != y
            ]
            detail["coding_base_differences_1based"] = [
                i for i, (x, y) in enumerate(zip(dna, coding), 1) if x != y
            ]
            detail["stop_present"] = dna[len(coding) :] == cds[-3:]
        details.append(detail)
    return dict(
        reference=spec["protein"],
        protein_length=len(protein),
        cds_nt=len(cds),
        stop=str(cds[-3:]),
        exact_paths=sum(d["exact_protein"] for d in details),
        paths=details,
    )


def compare(cfg):
    """Read saved outputs only. No control sequence participates in discovery or mapping."""
    out = Path(cfg["output"])
    spec = cfg["comparison"]
    summary = load(out / "summary.json")
    require(summary["run"] == cfg["run"], "Run mismatch")
    hits = list(rows(out / "hits.tsv"))
    require(hits == list(located_hits(cfg, out)), "Hit or feature table mismatch")
    d = {r["contig"] for r in hits}
    if d:
        require(
            d == {r.id for r in SeqIO.parse(out / "hit_contigs.fna", "fasta")},
            "Contig set mismatch",
        )
        check_pairs(out, summary["recruited_pairs"])
    report = dict(diamond_assembly=summary, diamond_hsps=distribution(hits, "bitscore"))
    if (out / "assembly.fna").exists():
        require(spec["protein"] in cfg["queries"], "Unknown comparison target")
        query = core.read_fasta(Path(cfg["bait_fasta"]))[spec["protein"]].removesuffix("*")
        report["genbank"] = reference_check(out, spec, cfg["genetic_code"], query)
    if "profile_control" not in spec:
        return report
    old = Path(spec["profile_control"])
    previous = load(Path(spec["profile_assembly"]) / "summary.json")
    require(previous["run"] == cfg["run"], "Comparison run mismatch")
    require(previous["saute_min_hit_len"] == cfg["saute_min_hit_len"], "Different SAUTE thresholds")
    require(
        load(old / "prediction.json") == load(out / "prediction.json"),
        "Different prediction counts",
    )
    prior = [r for r in rows(old / "profile_hits.tsv.gz") if r["retained"] == "1"]
    p = {r["contig"] for r in prior}
    query_id = SeqIO.read(spec["blast_query"], "fasta").id
    hsps = [r for r in rows(spec["alignments"]) if float(r["evalue"]) <= spec["blastn_evalue"]]
    require(
        hsps
        and all(h["qseqid"] == query_id and h["sseqid"].startswith(cfg["run"] + "_") for h in hsps),
        "Mismatched BLASTN control",
    )
    groups = {
        "profile": p,
        "diamond": d,
        "shared": p & d,
        "diamond_only": d - p,
        "profile_only": p - d,
    }
    totals = {key: coverage(hsps, ids, *spec["query_cds"]) for key, ids in groups.items()}
    report.update(
        profile_assembly=previous,
        coverage=totals,
        additional_cds_bp=totals["diamond"]["covered_bp"] - totals["profile"]["covered_bp"],
        diagnostic_contig_selected=spec["diagnostic_contig"] in d,
        profile_predictions=distribution(prior, "score"),
    )
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--check", action="store_true", help="Check local inputs and print DIAMOND commands"
    )
    mode.add_argument(
        "--compare-only", action="store_true", help="Compare a completed run and print JSON"
    )
    args = parser.parse_args()
    cfg = load(args.config)
    if args.compare_only:
        print(json.dumps(compare(cfg), indent=2))
        return
    validate(cfg)
    out = Path(cfg["output"])
    if args.check:
        for cmd in diamond_commands(cfg, out):
            print(shlex.join(cmd))
        return
    run(cfg)
    if "comparison" in cfg:
        dump(out / "comparison.json", compare(cfg))


if __name__ == "__main__":
    main()
