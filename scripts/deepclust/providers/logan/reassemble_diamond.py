#!/usr/bin/env python3
"""Search one LOGAN run and validate Illumina assemblies or Nanopore predictions."""
import argparse
from collections import Counter, deque
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import io
import json
import math
import os
from pathlib import Path
import resource
import shlex
import subprocess
import sys
import time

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


def validate(cfg, *, tblastn_first=False):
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
    if tblastn_first:
        require(paired, "Direct TBLASTN recruitment requires paired Illumina reads")
        validate_screen(cfg)
    if paired:
        require(0 < cfg["mapping_workers"] <= cfg["workers"] - 4, "Check mapping worker budget")
    require(
        cfg["profile_columns"] > 0 and 0 < cfg["final_min_coverage"] <= 100
        and cfg["final_length_gt"] >= 0, "Invalid final filters",
    )
    require(Path(cfg["output"]).is_absolute(), "Output must be absolute")
    tools = ["prodigal", "hhsearch", "curl", "zstd"]
    if tblastn_first:
        tools.append("tblastn")
    else:
        require(0 < cfg["prediction_workers"] <= cfg["workers"] - 4, "Check prediction workers")
        require(cfg["discovery_evalue"] > 0, "Invalid DIAMOND threshold")
        require(
            cfg["diamond_sensitivity"]
            in ("sensitive", "more-sensitive", "very-sensitive", "ultra-sensitive"),
            "Specify DIAMOND sensitivity",
        )
        require("contigs" in cfg["expected_predictions"], "Provide the source contig count")
        tools.append("diamond")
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
    if type(cfg.get("diamond_dbsize")) is int:
        search.extend(["--dbsize", str(cfg["diamond_dbsize"])])
    return make, search


TBLAST_FIELDS = (
    "qseqid sseqid pident length mismatch gapopen qstart qend sstart send "
    "evalue bitscore qlen slen sframe qcovhsp qseq sseq"
).split()


def tblastn_batches(cfg):
    """Stream the same remote object again and keep individual contigs intact."""
    batch, bases = [], 0
    for header, seq in core.logan(cfg):
        require(header.startswith(cfg["run"] + "_") and seq, "Invalid LOGAN record")
        if batch and (len(batch) >= cfg["tblastn_batch_contigs"]
                      or bases + len(seq) > cfg["tblastn_batch_nt"]):
            yield batch, bases
            batch, bases = [], 0
        batch.append((header, seq))
        bases += len(seq)
    if batch:
        yield batch, bases


def tblastn_screen(cfg, out):
    """Use the full nucleotide count for every batch, irrespective of hit count."""
    started = time.monotonic()
    count = total = 0
    log("Counting full LOGAN source", cfg["source_url"])
    for header, seq in core.logan(cfg):
        require(header.startswith(cfg["run"] + "_") and seq, "Invalid LOGAN record")
        count += 1
        total += len(seq)
    require(count and total, "Empty LOGAN source")
    log("LOGAN contigs", count, "nucleotides", total)
    command = [
        cfg["tblastn"], "-query", cfg["bait_fasta"], "-subject", "-",
        "-dbsize", str(total), "-seg", cfg["tblastn_seg"], "-num_threads", "1",
        "-evalue", str(cfg["tblastn_evalue"]), "-max_target_seqs",
        str(cfg["tblastn_batch_contigs"]), "-outfmt", "6 " + " ".join(TBLAST_FIELDS),
    ]
    log("TBLASTN", shlex.join(command))
    counts = Counter()
    subjects = set()
    seen = scanned = batches = 0

    def search(batch):
        data = "".join(f">{h}\n{s}\n" for h, s in batch)
        return core.checked_tool(command, data)

    def consume(item):
        nonlocal seen, scanned, batches
        batch, nt, future = item
        result = future.result()  # checked_tool rejects nonzero exit codes
        raw.write(result)
        wanted = {}
        for row in csv.DictReader(io.StringIO(result), fieldnames=TBLAST_FIELDS, delimiter="\t"):
            require(None not in row and None not in row.values(), "Malformed TBLASTN row")
            require(row["qseqid"] in cfg["queries"], "Unknown TBLASTN query")
            evalue = float(row["evalue"])
            require(math.isfinite(evalue) and evalue >= 0, "Invalid TBLASTN E-value")
            if evalue < cfg["tblastn_evalue"]:
                table.writerow(row)
                counts[row["qseqid"]] += 1
                key = row["sseqid"].removeprefix("lcl|")
                wanted[key] = int(row["slen"])
        for header, seq in batch:
            key = header.split()[0]
            if key in wanted:
                require(key not in subjects and wanted.pop(key) == len(seq),
                        "Duplicate or truncated TBLASTN subject: " + key)
                dna.write(f">{header}\n{seq}\n")
                subjects.add(key)
        require(not wanted, "Missing TBLASTN subjects")
        seen += len(batch)
        scanned += nt
        batches += 1
        if batches == 1 or batches % 50 == 0 or seen == count:
            log("TBLASTN batches", batches, "contigs", seen, "/", count,
                "bases", scanned, "/", total, "matched", len(subjects))

    workers = cfg["tblastn_workers"]
    pending = deque()
    with (out / "tblastn_reported.tsv").open("x") as raw, (
        out / "tblastn_hits.tsv"
    ).open("x") as hits, (out / "tblastn_contigs.fna").open("x") as dna, (
        ThreadPoolExecutor(max_workers=workers)
    ) as pool:
        table = csv.DictWriter(hits, fieldnames=TBLAST_FIELDS, delimiter="\t", lineterminator="\n")
        table.writeheader()
        for batch, nt in tblastn_batches(cfg):
            pending.append((batch, nt, pool.submit(search, batch)))
            if len(pending) >= workers * 2:
                consume(pending.popleft())
        while pending:
            consume(pending.popleft())
    require((seen, scanned) == (count, total), "TBLASTN stream count mismatch")
    result = dict(
        command=command, batches=batches, source_contigs=count, source_bases=total,
        alignments=sum(counts.values()), alignments_per_query=dict(counts),
        contigs=len(subjects), seconds=round(time.monotonic() - started, 2),
        exit_codes=dict(count_curl=0, count_zstd=0, search_curl=0, search_zstd=0, all_tblastn=0),
    )
    dump(out / "tblastn.json", result)
    return result


def validate_screen(cfg):
    require(0 < cfg["tblastn_workers"] <= cfg["workers"], "Invalid worker count")
    require(cfg["tblastn_batch_contigs"] > 0 and cfg["tblastn_batch_nt"] > 0,
            "Invalid TBLASTN batch size")
    require(math.isfinite(cfg["tblastn_evalue"]) and cfg["tblastn_evalue"] > 0,
            "Invalid TBLASTN threshold")
    require(cfg["tblastn_seg"] in ("yes", "no"), "Specify TBLASTN SEG setting")
    require(cfg.get("recruitment_reference", "tblastn_contigs.fna") == "tblastn_contigs.fna",
            "Direct mapping requires tblastn_contigs.fna")
    fields = ("sra_path", "sra_bytes", "expected_spots", "expected_bases", "fastq",
              "minimap", "mapper_preset", "saute", "saute_min_hit_len", "saute_extend_ends",
              "genetic_code", "prodigal_mode", "mapping_workers")
    missing = [key for key in fields if key not in cfg]
    require(not missing, "Missing paired-read settings: " + ", ".join(missing))
    require(type(cfg["saute_extend_ends"]) is bool, "Specify a boolean saute_extend_ends")


def extended_predictions(cfg, out):
    """Call proteins only after assembly. Extended sequences can include noncoding flanks."""
    cmd = [cfg["prodigal"], "-i", str(out / "assembly.fna"), "-a", "/dev/stdout",
           "-o", "/dev/null", "-p", cfg["prodigal_mode"], "-q"]
    result = subprocess.run(cmd, cwd=out, capture_output=True, text=True, check=True)
    for rec in SeqIO.parse(io.StringIO(result.stdout), "fasta"):
        yield rec.id, rec.description, str(rec.seq).removesuffix("*")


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


def run(cfg, *, tblastn_first=False):
    out = Path(cfg["output"])
    if out.exists():
        # A launcher may already have opened its log and staged the run inputs.
        allowed = {out / name for name in ("run.pid", "run.log", "reassemble.json", "read_settings.json")}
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
    out.mkdir(exist_ok=True)
    if tblastn_first:
        cfg = dict(cfg, recruitment_reference="tblastn_contigs.fna",
                   stage="TBLASTN to minimap2, paired assembly and profile validation")
        dump(out / "settings.json", cfg)
    else:
        make, search = diamond_commands(cfg, out)
        dump(out / "settings.json", dict(cfg, make_database=make, diamond_command=search))

    # Record the executable arguments, including each Prodigal batch and HHsearch segment.
    def record(event, args):
        if event == "subprocess.Popen":
            log("exec", shlex.join(args[1]))

    sys.addaudithook(record)
    if tblastn_first:
        screen = tblastn_screen(cfg, out)
        log("TBLASTN complete, selected contigs", screen["contigs"])
        run_paired(cfg, out, screen["contigs"], screen=screen)
        return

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
    run_paired(cfg, out, len(selected))


def run_paired(cfg, out, count, *, screen=None):
    summary = dict(
        run=cfg["run"],
        hit_contigs=count,
        recruited_pairs=0,
        saute_min_hit_len=cfg["saute_min_hit_len"],
        status="no hits",
    )
    if screen is not None:
        summary.update(tblastn=screen, diamond_ran=False, reference=cfg["recruitment_reference"],
                       saute_extend_ends=cfg["saute_extend_ends"])
    if count:
        summary["recruited_pairs"] = core.recruit(cfg, out)
        check_pairs(out, summary["recruited_pairs"])
        summary["status"] = "no pairs"
    if summary["recruited_pairs"]:
        extend = screen is not None and cfg["saute_extend_ends"]
        core.assemble(cfg, out, extend_ends=extend)
        with (out / "assembly.fna").open() as dna:
            paths = sum(1 for _ in core.fasta(dna))
        summary["paths"] = paths
        if extend:
            proteins = extended_predictions(cfg, out) if paths else ()
            summary.update(core.classify_proteins(cfg, out, proteins, "assembly.faa"))
        else:
            summary.update(core.classify(cfg, out))
        if not paths:
            summary["status"] = "no paths"
        elif summary["accepted"] + summary["rejected"] == 0:
            summary["status"] = "no predicted proteins"
        else:
            summary["status"] = "classified"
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



def resolve_accession(shared, accession):
    """Pin the live LOGAN object and resolve one paired DNA run. Do not transfer reads here."""
    import re
    import urllib.parse as url
    import urllib.request as http
    require(re.fullmatch(r"[SED]RR[0-9]+", accession), "Invalid SRA run accession")
    cfg = dict(shared, run=accession)
    for legacy in ("sra_path", "sra_bytes", "sra_md5", "locator"):
        cfg.pop(legacy, None)
    out = Path(cfg["output_root"]) / accession / "tblastn_spades"
    require(out.is_absolute(), "Set the absolute output root")
    cfg.update(output=str(out), recruitment_reference="tblastn_contigs.fna",
               read_source="accession", sra_disk_cache=False,
               source_url=cfg["logan_url"].format(run=accession))
    def api(method, **params):
        endpoint = cfg["eutils"] + "/" + method + ".fcgi?"
        with http.urlopen(endpoint + url.urlencode(dict(db="sra", **params)),
                          timeout=cfg["metadata_timeout"]) as response:
            return response.read().decode()
    ids = json.loads(api("esearch", term=accession+"[accn]", retmode="json"))["esearchresult"]["idlist"]
    require(ids, "SRA accession not found")
    time.sleep(cfg["ncbi_interval"])
    result = api("efetch", id=",".join(ids), rettype="runinfo", retmode="text")
    matches = [r for r in csv.DictReader(io.StringIO(result)) if r["Run"] == accession]
    require(len(matches) == 1, "Expected one matching NCBI run")
    row = matches[0]
    cfg.update(platform=row["Platform"], layout=row["LibraryLayout"],
               strategy=row["LibraryStrategy"], source=row["LibrarySource"],
               sample=row["BioSample"], project=row["BioProject"], experiment=row["Experiment"],
               expected_spots=int(row["spots"]), expected_bases=int(row["bases"]))
    require((cfg["platform"], cfg["layout"]) == ("ILLUMINA", "PAIRED")
            and cfg["strategy"] in cfg["dna_strategies"] and cfg["source"] in cfg["dna_sources"]
            and int(row["spots_with_mates"]) == cfg["expected_spots"] > 0,
            "Expected paired Illumina DNA with mates for every spot")
    request = http.Request(cfg["source_url"], method="HEAD")
    with http.urlopen(request, timeout=cfg["metadata_timeout"]) as response:
        cfg.update(etag=response.headers["ETag"], source_bytes=int(response.headers["Content-Length"]))
    require(cfg["etag"] and cfg["source_bytes"] > 0, "Missing LOGAN object metadata")
    return cfg


def run_accession(shared, accession, *, resume_screen=False):
    """End-to-end paired short-read workflow with no DIAMOND or SAUTE stage."""
    cfg = resolve_accession(shared, accession)
    out = Path(cfg["output"])
    out.mkdir(parents=True, exist_ok=True)
    allowed = {"run.log", "run.pid", "reassemble.json"}
    if resume_screen:
        # A legacy download receipt is historical metadata, never an input.
        allowed.update({"settings.json", "sra.json", "tblastn.json", "tblastn_contigs.fna",
                        "tblastn_reported.tsv", "tblastn_hits.tsv"})
    require(all(p.name in allowed and p.is_file() and not p.is_symlink() for p in out.iterdir()),
            "Use a new result directory")
    for k in ("curl", "zstd", "tblastn", "fastq", "minimap", "spades", "prodigal", "hhsearch"):
        require(Path(cfg[k]).is_absolute() and os.access(cfg[k], os.X_OK), "Missing tool " + k)
    require(list(core.read_fasta(Path(cfg["bait_fasta"]))) == cfg["queries"], "Check query FASTA")
    require(0 < cfg["tblastn_workers"] <= cfg["workers"] and
            0 < cfg["mapping_workers"] <= cfg["workers"] - 4, "Invalid worker settings")
    require(cfg["tblastn_evalue"] > 0 and cfg["tblastn_seg"] in ("yes", "no")
            and cfg["tblastn_batch_contigs"] > 0 and cfg["tblastn_batch_nt"] > 0,
            "Invalid TBLASTN configuration")
    require(0 < cfg["final_min_coverage"] <= 100 and cfg["final_length_gt"] >= 0,
            "Invalid final filters")
    for suffix in ("_hhm.ffdata", "_hhm.ffindex"):
        require(Path(cfg["database"] + suffix).is_file(), "Missing profile " + suffix)
    resource.setrlimit(resource.RLIMIT_AS, (cfg["memory_bytes"],) * 2)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    log("Starting", accession, cfg["experiment"], cfg["strategy"], cfg["expected_spots"])
    start = time.monotonic()
    if resume_screen:
        previous = load(out / "settings.json")
        for key in ("run", "release", "source_url", "source_bytes", "etag", "queries",
                    "bait_fasta", "tblastn_evalue", "tblastn_seg"):
            require(previous[key] == cfg[key], "Screen mismatch: " + key)
        screen = load(out / "tblastn.json")
        require(screen["exit_codes"] == dict(count_curl=0, count_zstd=0, search_curl=0,
                                              search_zstd=0, all_tblastn=0),
                "Incomplete TBLASTN screen")
        hits = list(rows(out / "tblastn_hits.tsv"))
        lengths = {h["sseqid"].removeprefix("lcl|"): int(h["slen"]) for h in hits}
        require(len(hits) == screen["alignments"] and len(lengths) == screen["contigs"]
                and all(h["qseqid"] in cfg["queries"] and float(h["evalue"]) < cfg["tblastn_evalue"]
                        for h in hits), "Saved hit counts or thresholds do not match")
        for record in SeqIO.parse(out / "tblastn_contigs.fna", "fasta"):
            require(record.id.startswith(accession + "_") and
                    lengths.pop(record.id, None) == len(record), "Incorrect saved contig")
        require(not lengths, "Missing saved contigs")
        log("Resuming completed screen", accession, screen["contigs"])
    else:
        dump(out / "settings.json", cfg)
        screen = tblastn_screen(cfg, out)
    count = screen["contigs"]
    summary = dict(run=accession, tblastn=screen, hit_contigs=count, recruited_pairs=0,
                   spades_contigs=0, proteins=0, accepted=0, rejected=0, status="no hits")
    log("Complete TBLASTN screen", screen)
    if count:
        log("Streaming SRA accession into minimap2 without disk cache", accession)
        summary["recruited_pairs"] = core.recruit(cfg, out, stream_accession=True)
        check_pairs(out, summary["recruited_pairs"])
        summary["status"] = "no pairs"
    if summary["recruited_pairs"]:
        d = out / "spades"
        cmd = [cfg["spades"], "--only-assembler", "-1", str(out / "mates_1.fastq"),
               "-2", str(out / "mates_2.fastq"), "-t", str(cfg["workers"]),
               "-m", str(cfg["memory_bytes"] // (1 << 30)), "--tmp-dir", str(d / "tmp"),
               "-o", str(d)]
        log("SPAdes", shlex.join(cmd))
        with (out / "assembly.log").open("x") as f:
            subprocess.run(cmd, cwd=out, stdout=f, stderr=subprocess.STDOUT, check=True)
        contigs = d / "contigs.fasta"
        lengths = sorted((len(r) for r in SeqIO.parse(contigs, "fasta")), reverse=True)
        summary.update(spades_contigs=len(lengths), total_bp=sum(lengths),
                       longest_bp=max(lengths, default=0), status="no assembled contigs")
        log("SPAdes contigs", len(lengths), "bp", sum(lengths))
        if lengths:
            cmd = [cfg["prodigal"], "-p", cfg["prodigal_mode"], "-i", str(contigs),
                   "-a", "/dev/stdout", "-f", "gff", "-o", str(d / "genes.gff"), "-q"]
            log("Prodigal", shlex.join(cmd))
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)
            proteins = [(r.id, r.description, str(r.seq).removesuffix("*"))
                        for r in SeqIO.parse(io.StringIO(result.stdout), "fasta")]
            require(len(set(p[0] for p in proteins)) == len(proteins), "Duplicate protein ID")
            summary.update(proteins=len(proteins), longest_aa=max((len(p[2]) for p in proteins),default=0))
            log("HHsearch proteins", len(proteins))
            alignments = []
            summary.update(core.classify_proteins(cfg, d, proteins, "assembly.faa", alignments=alignments))
            require(summary["accepted"] + summary["rejected"] == len(proteins), "Unscored proteins")
            summary.update(profile_matches=len(alignments), coverage_pass=sum(
                100*h["aligned_columns"] >= cfg["profile_columns"]*cfg["final_min_coverage"]
                for h in alignments), status="classified" if proteins else "no predicted proteins")
            core.profile_reports(cfg, d, alignments, summary)
    summary["elapsed_seconds"] = round(time.monotonic()-start, 2)
    dump(out / "summary.json", summary)
    log("Finished", summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--resume-screen", action="store_true",
                        help="Continue --run from its completed TBLASTN screen before read download")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--run", help="Paired DNA accession for TBLASTN, minimap2, SPAdes, Prodigal and HHsearch")
    parser.add_argument(
        "--check", action="store_true", help="Validate local inputs without starting a search"
    )
    mode.add_argument(
        "--compare-only", action="store_true", help="Compare a completed run and print JSON"
    )
    mode.add_argument(
        "--tblastn-first", action="store_true",
        help="Stream LOGAN through TBLASTN, map the local paired SRA with minimap2, "
             "assemble recruited pairs and check the protein profile. No DIAMOND required.",
    )
    args = parser.parse_args()
    if args.resume_screen and not args.run:
        parser.error("--resume-screen requires --run")
    cfg = load(args.config)
    if args.run:
        if args.check:
            parser.error("--check is for workflows with staged inputs")
        run_accession(cfg, args.run, resume_screen=args.resume_screen)
        return
    if args.compare_only:
        if args.check:
            parser.error("--check and --compare-only are mutually exclusive")
        print(json.dumps(compare(cfg), indent=2))
        return
    validate(cfg, tblastn_first=args.tblastn_first)
    out = Path(cfg["output"])
    if args.check:
        if args.tblastn_first:
            print("Validated TBLASTN -> minimap2 -> SAUTE -> profile check for", cfg["run"])
            return
        for cmd in diamond_commands(cfg, out):
            print(shlex.join(cmd))
        return
    run(cfg, tblastn_first=args.tblastn_first)
    if not args.tblastn_first and "comparison" in cfg:
        dump(out / "comparison.json", compare(cfg))


if __name__ == "__main__":
    main()
