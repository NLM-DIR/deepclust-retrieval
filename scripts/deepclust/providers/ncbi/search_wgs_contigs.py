#!/usr/bin/env python3
"""Fetch versioned GenBank assemblies and screen its complete FASTA on Grid Engine.

Use prepare and submit for one assembly, or batch for a farm array, with --config FILE. Use a separate output
directory for each assembly. The screen does not access the network. For a batch, merge preserves all coverage passes in interesting.faa, verifies results and removes assembly.fna, assembly.faa and rejected.faa per assembly.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import redirect_stdout, redirect_stderr
import os
import threading
import time
import traceback
import csv
import gzip
import io
import json
import math
from pathlib import Path
import shlex
import subprocess
import sys
from urllib.request import urlopen

from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "logan"))
import reassemble_profile as core

FIELDS = ("qseqid sseqid pident length mismatch gapopen qstart qend sstart send "
          "evalue bitscore qlen slen sframe qcovhsp qseq sseq").split()


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def metadata(cfg):
    with open(cfg["assemblies"], encoding="utf-8") as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t")
                if r["assembly_accession"] == cfg["assembly"]]
    check(len(rows) == 1, "Expected exactly one assembly in input table")
    row = rows[0]
    check(row["ftp_path"].startswith("https://ftp.ncbi.nlm.nih.gov/genomes/all/")
          and row["ftp_path"].rstrip("/").split("/")[-1].startswith(cfg["assembly"] + "_"),
          "Assembly and NCBI path differ")
    return row


def prepare(cfg, out, *, session=None, timeout=None):
    row = metadata(cfg)
    root = row["ftp_path"].rstrip("/") + "/"
    name = root.split("/")[-2] + "_genomic.fna.gz"
    if session is None:
        with urlopen(root + name) as f:
            packed = f.read()
    else:
        with session.get(root + name, timeout=timeout) as r:
            r.raise_for_status()
            packed = r.content
    data = gzip.decompress(packed)
    records = list(core.fasta(io.StringIO(data.decode("ascii"))))
    keys = {h.split()[0] for h, s in records if s}
    check(len(keys) == len(records) > 0, "Empty or duplicate contig")
    size = sum(len(s) for h, s in records)
    check(size == int(row["genome_size"]), "GenBank assembly length mismatch")
    if row["assembly_level"] == "Contig":
        check(len(records) == int(row["contig_count"]), "Contig count mismatch")
    with (out / "assembly.fna").open("xb") as f:
        f.write(data)
    source = dict(metadata=row, url=root + name, records=len(records), bases=size)
    core.dump(out / "source.json", source)
    print(json.dumps(source))


def submit(cfg, out, config):
    jobfile = out / "job_id.txt"
    check(not jobfile.exists() and not (out / "worker.log").exists(), "Already submitted")
    check((out / "source.json").is_file(), "Prepare the assembly before submission")
    farm = cfg["farm"]
    cmd = [farm["qsub"], "-clear", "-terse", "-P", farm["project"], "-q", farm["queue"],
           "-pe", farm["pe"], str(farm["cpus"]), "-l", farm["resources"],
           "-wd", str(out), "-S", "/bin/bash", "-N", farm["name"], "-j", "y",
           "-o", str(out / "worker.log")]
    args = [farm["python"], "-Bu", str(Path(__file__).resolve()), "screen", "--config", str(config)]
    script = "#!/bin/bash\nset -eu\nhostname\ndate -u\nexport OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1\nexec " + shlex.join(args) + "\n"
    subprocess.run(cmd + ["-w", "p"], input=script, text=True, check=True)
    with jobfile.open("x") as f:
        subprocess.run(cmd, input=script, text=True, stdout=f, check=True)
    print(jobfile.read_text().strip())


def screen(cfg, out):
    source = json.loads((out / "source.json").read_text())
    check(source["metadata"] == metadata(cfg), "Assembly metadata changed")
    data = (out / "assembly.fna").read_bytes()
    qpath = Path(cfg["bait_fasta"])
    queries = core.read_fasta(qpath)
    check(list(queries) == cfg["queries"], "Query IDs differ")
    records = list(core.fasta(io.StringIO(data.decode("ascii"))))
    lengths = {h.split()[0]: len(s) for h, s in records}
    check(len(lengths) == source["records"] and sum(lengths.values()) == source["bases"],
          "Incorrect sequence count or length")
    cutoff = cfg["tblastn_evalue"]
    cmd = [cfg["tblastn"], "-query", str(qpath), "-subject", "-",
           "-seg", cfg["tblastn_seg"], "-dbsize", str(source["bases"]),
           "-evalue", str(cutoff), "-max_target_seqs", str(len(records)),
           "-outfmt", "6 " + " ".join(FIELDS)]
    subprocess.run([cfg["tblastn"], "-version"], check=True)
    print(shlex.join(cmd))
    raw = subprocess.run(cmd, input=data, stdout=subprocess.PIPE, check=True).stdout
    with (out / "reported.tsv").open("xb") as f:
        f.write(raw)
    selected = set()
    counts = dict.fromkeys(queries, 0)
    with (out / "hits.tsv").open("x") as table:
        w = csv.DictWriter(table, fieldnames=["assembly", *FIELDS], delimiter="\t", lineterminator="\n")
        w.writeheader()
        for hit in csv.DictReader(io.StringIO(raw.decode()), fieldnames=FIELDS, delimiter="\t"):
            check(None not in hit and None not in hit.values(), "Malformed HSP")
            e = float(hit["evalue"])
            check(math.isfinite(e) and e >= 0, "Malformed E-value")
            key = hit["sseqid"].removeprefix("lcl|")
            q = hit["qseqid"]
            check(lengths[key] == int(hit["slen"]) and len(queries[q]) == int(hit["qlen"]),
                  "HSP sequence length mismatch")
            if e < cutoff:
                w.writerow(dict(hit, assembly=cfg["assembly"]))
                counts[q] += 1
                selected.add(key)
    hitfile = out / "hit_contigs.fna"
    with hitfile.open("x") as f:
        for h, seq in records:
            if h.split()[0] in selected:
                f.write(f">{h}\n{seq}\n")
    check(set(core.read_fasta(hitfile)) == selected, "Missing hit contig")
    print("HSPs", counts, "hit records", len(selected))
    classify(cfg, out, source, counts, selected)


def classify(cfg, out, source, counts, selected):
    hitfile = out / "hit_contigs.fna"
    proteins = []
    if selected:
        cmd = [cfg["prodigal"], "-p", cfg["prodigal_mode"], "-i", str(hitfile),
               "-a", "/dev/stdout", "-f", "gff", "-o", str(out / "genes.gff"), "-q"]
        print(shlex.join(cmd))
        result = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, check=True)
        proteins = [(r.id, r.description, str(r.seq).removesuffix("*"))
                    for r in SeqIO.parse(io.StringIO(result.stdout), "fasta")]
        check(len(set(p[0] for p in proteins)) == len(proteins), "Duplicate prediction")
    # The alignment display parser expects SPAdes NODE_ IDs. Score native IDs directly.
    summary = core.classify_proteins(cfg, out, proteins, "assembly.faa")
    with (out / "classification.tsv").open() as f:
        aligned = [int(r["aligned_columns"]) for r in csv.DictReader(f, delimiter="\t")
                   if int(r["aligned_columns"])]
    check(summary["accepted"] + summary["rejected"] == len(proteins), "Missing prediction")
    summary.update(assembly=cfg["assembly"], records=source["records"], bases=source["bases"],
                   hsps=counts, hit_contigs=len(selected), proteins=len(proteins),
                   longest_aa=max((len(p[2]) for p in proteins), default=0),
                   profile_hits=len(aligned), coverage_pass=sum(
                       n >= core.minimum_aligned_residues(cfg) for n in aligned))
    core.dump(out / "summary.json", summary)
    print("SUCCESS", json.dumps(summary))



def conf_for(cfg, acc):
    settings = cfg["pilot_settings"].copy()
    settings.update(assembly=acc, output=str(Path(cfg["output"]) / acc), farm=cfg["farm"])
    return settings


def start_workers(cfg, config):
    root = Path(cfg["output"])
    farm = cfg["farm"]
    workers = str(cfg["workers"])
    cmd = [farm["qsub"], "-clear", "-terse", "-P", farm["project"], "-q", farm["queue"],
           "-pe", farm["pe"], str(farm["cpus"]), "-l", farm["resources"],
           "-t", "1-" + workers, "-tc", workers, "-wd", str(root), "-S", "/bin/bash",
           "-N", farm["name"], "-j", "y", "-o", str(root / "task.$TASK_ID.log")]
    args = [farm["python"], "-Bu", str(Path(__file__).resolve()), "worker", "--config", str(config)]
    script = ("#!/bin/bash\nset -eu\numask 077\nhostname\ndate -u\n"
              "export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1\nexec " + shlex.join(args) + "\n")
    subprocess.run(cmd + ["-w", "p"], input=script, text=True, check=True)
    with (root / "job_id.txt").open("x") as receipt:
        subprocess.run(cmd, input=script, text=True, stdout=receipt, check=True)
    print("Grid Engine array", (root / "job_id.txt").read_text().strip(), flush=True)


def batch(cfg, config):
    import requests
    from requests.adapters import HTTPAdapter
    from urllib3.util.retry import Retry

    root = Path(cfg["output"])
    todo = cfg["pending"]
    check(len(set(todo)) == len(todo) and cfg["pilot"] not in todo, "Duplicate assembly")
    check(all(not (root / a).exists() for a in todo), "Existing assembly directory")
    check((root / cfg["pilot"] / "summary.json").is_file(), "Pilot missing")
    check(not (root / "job_id.txt").exists(), "Already submitted")
    local = threading.local()

    def fetch(acc):
        settings = conf_for(cfg, acc)
        out = Path(settings["output"])
        out.mkdir(mode=0o700)
        core.dump(out / "settings.json", settings)
        if not hasattr(local, "session"):
            local.session = requests.Session()
            retry = Retry(total=cfg["retries"], backoff_factor=cfg["backoff"],
                          status_forcelist=[429, 500, 502, 503, 504])
            local.session.mount("https://", HTTPAdapter(max_retries=retry))
        prepare(settings, out, session=local.session, timeout=cfg["timeout"])

    errors = {}
    with (root / "ready.tsv").open("a", buffering=1) as ready:
        check(ready.tell() == 0, "Queue already populated")
        start_workers(cfg, config)
        with ThreadPoolExecutor(max_workers=cfg["workers"]) as pool:
            jobs = {pool.submit(fetch, acc): acc for acc in todo}
            for i, job in enumerate(as_completed(jobs), 1):
                acc = jobs[job]
                try:
                    job.result()
                except Exception as error:
                    errors[acc] = str(error)
                    print("ERROR", acc, repr(error), flush=True)
                else:
                    ready.write(acc + "\n")
                print("Retrieved", i - len(errors), "of", len(todo), "failed", len(errors), flush=True)
        ready.write("END\n")
    core.dump(root / "retrieval.json", {"requested": len(todo), "failed": errors})
    check(not errors, "Some downloads failed, see retrieval.json")


def worker(cfg):
    root = Path(cfg["output"])
    task = os.environ["SGE_TASK_ID"]
    permitted = set(cfg["pending"])
    check(int(os.environ["NSLOTS"]) == cfg["farm"]["cpus"], "Grid Engine CPU allocation")
    progress = root / ("progress." + task + ".tsv")
    subprocess.run([cfg["pilot_settings"]["tblastn"], "-version"], check=True)
    failed = []
    with progress.open("x", buffering=1) as report, (root / "ready.tsv").open() as ready:
        while True:
            pos = ready.tell()
            row = ready.readline()
            if not row.endswith("\n"):
                ready.seek(pos)
                time.sleep(cfg["poll_seconds"])
                continue
            acc = row.strip()
            if acc == "END":
                break
            check(acc in permitted, "Unexpected accession in queue")
            out = root / acc
            # Exclusive file creation claims each accession once across the array.
            try:
                log = (out / "worker.log").open("x", buffering=1)
            except FileExistsError:
                continue
            print("START", acc, flush=True)
            report.write(acc + "\tSTART\n")
            with log, redirect_stdout(log), redirect_stderr(log):
                try:
                    settings = json.loads((out / "settings.json").read_text())
                    check(settings == conf_for(cfg, acc), "Settings mismatch")
                    screen(settings, out)
                except Exception:
                    traceback.print_exc()
                    failed.append(acc)
            state = "ERROR" if acc in failed else "DONE"
            report.write(acc + "\t" + state + "\n")
            print(state, acc, flush=True)
    print("ARRAY_TASK_FINISHED", task, "errors", failed)
    check(not failed, "Assembly failures recorded in worker logs")



def merge(cfg):
    """Verify completed farm work and combine the original pilot with this array."""
    from collections import Counter
    root = Path(cfg["output"])
    pilot = cfg["pilot"]
    ids = [pilot] + cfg["pending"]
    check(len(ids) == len(set(ids)), "Duplicate input assembly")
    retrieval = json.loads((root / "retrieval.json").read_text())
    check(not retrieval["failed"] and retrieval["requested"] == len(ids)-1, "Fetch incomplete")
    done = Counter()
    for task in range(1, cfg["workers"] + 1):
        log = (root / f"task.{task}.log").read_text()
        check(f"ARRAY_TASK_FINISHED {task} errors []" in log, f"Incomplete worker {task}")
        for line in (root / f"progress.{task}.tsv").read_text().splitlines():
            acc, state = line.split("\t")
            if state == "DONE":
                done[acc] += 1
    check(done == Counter(cfg["pending"]), "Missing or duplicate farm results")
    summary_rows = []
    query_totals = Counter()
    totals = Counter()
    fields = ("records bases hit_contigs proteins accepted rejected hhsearch_skipped_short "
              "profile_hits coverage_pass").split()
    source_fields = ["assembly", "taxid", "bioproject", "organism_name"]
    output_fields = source_fields + fields + ["longest_aa", "hsp_count", "best_evalue"]
    pred_fields = None
    for acc in ids:
        d = root / acc
        results = json.loads((d / "summary.json").read_text())
        src = json.loads((d / "source.json").read_text())
        record = src["metadata"]
        check(results["assembly"] == acc == record["assembly_accession"], acc)
        check(results["bases"] == src["bases"] == int(record["genome_size"])
              and results["records"] == src["records"], acc + " input totals")
        check("SUCCESS " in (d / "worker.log").read_text(), acc + " missing completion")
        with (d / "hits.tsv").open() as fh:
            hits = list(csv.DictReader(fh, delimiter="\t"))
        check(all(h["assembly"] == acc and float(h["evalue"]) < cfg["pilot_settings"]["tblastn_evalue"]
                  for h in hits), acc + " invalid hit")
        hc = Counter(h["qseqid"] for h in hits)
        check(all(hc[k] == n for k, n in results["hsps"].items()) and
              sum(results["hsps"].values()) == len(hits), acc + " HSP totals")
        check(len({h["sseqid"] for h in hits}) == results["hit_contigs"], acc + " hit totals")
        with (d / "classification.tsv").open() as fh:
            table = csv.DictReader(fh, delimiter="\t")
            if pred_fields is None:
                pred_fields = table.fieldnames
            check(pred_fields == table.fieldnames, acc + " protein columns")
            preds = list(table)
        ok = {x["variant"] for x in preds if x["set"] == "accepted"}
        check(len(preds) == results["proteins"] == results["accepted"] + results["rejected"]
              and len(ok) == results["accepted"] and ok == set(core.read_fasta(d / "accepted.faa")),
              acc + " protein totals")
        query_totals.update(hc)
        totals.update({k: results[k] for k in fields})
        totals["assemblies_with_hits"] += bool(hits)
        totals["assemblies_with_accepted"] += bool(ok)
        totals["proteins_over_length_threshold"] += sum(
            int(x["length_aa"]) > cfg["pilot_settings"]["final_length_gt"] for x in preds)
        totals["hsp_count"] += len(hits)
        row = dict(assembly=acc, taxid=record["taxid"], bioproject=record["bioproject"],
                   organism_name=record["organism_name"], hsp_count=len(hits),
                   best_evalue=min((float(h["evalue"]) for h in hits), default=""))
        row.update({k: results[k] for k in fields + ["longest_aa"]})
        summary_rows.append(row)
    with (root / "merged_summary.tsv").open("x") as fh:
        writer = csv.DictWriter(fh, fieldnames=output_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary_rows)
    with (root / "merged_hits.tsv").open("x") as th, (root / "merged_classification.tsv").open("x") as tp, \
            (root / "merged_accepted.faa").open("x") as aa:
        th.write("\t".join(["assembly", *FIELDS]) + "\n")
        tp.write("\t".join(["assembly", *pred_fields]) + "\n")
        for acc in ids:
            with (root / acc / "hits.tsv").open() as f:
                next(f)
                th.writelines(f)
            with (root / acc / "classification.tsv").open() as f:
                next(f)
                for line in f:
                    tp.write(acc + "\t" + line)
            with (root / acc / "accepted.faa").open() as f:
                for header, seq in core.fasta(f):
                    aa.write(f">{header} assembly={acc}\n{seq}\n")
    output = dict(assemblies=len(ids), totals=dict(totals),
                  hsps={q: query_totals[q] for q in cfg["pilot_settings"]["queries"]})
    core.dump(root / "batch_summary.json", output)
    print(json.dumps(output))




def save_interesting(cfg):
    """Keep every profile-coverage pass, including partial or short proteins."""
    root = Path(cfg["output"])
    expected = json.loads((root / "batch_summary.json").read_text())["totals"]["coverage_pass"]
    mincols = core.minimum_aligned_residues(cfg["pilot_settings"])
    selected = {}
    with (root / "merged_classification.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if int(r["aligned_columns"]) >= mincols:
                key = (r["assembly"], r["variant"])
                check(key not in selected, "Duplicate classification")
                selected[key] = r
    check(len(selected) == expected, "Profile coverage count mismatch")
    records = []
    for acc in dict.fromkeys(a for a, _ in selected):
        with (root / acc / "assembly.faa").open() as f:
            for h, seq in core.fasta(f):
                name = h.split()[0]
                r = selected.pop((acc, name), None)
                if r is None:
                    continue
                check(max(map(len, seq.split("*"))) == int(r["length_aa"]), "Protein length mismatch")
                fields = ("assembly", "length_aa", "aligned_columns", "profile_length",
                          "coverage_pct", "hh_probability", "hh_evalue", "set")
                records.append((h + " " + " ".join(k + "=" + r[k] for k in fields), seq))
    check(not selected and len(records) == expected, "Missing coverage-positive proteins")
    target = root / "interesting.faa"
    if not target.exists():
        with target.open("x") as f:
            for h, seq in records:
                f.write(f">{h}\n{seq}\n")
    with target.open() as f:
        check(list(core.fasta(f)) == records, "Coverage FASTA verification failed")
    print("Verified", len(records), "proteins with at least", mincols, "aligned positions")


def cleanup(cfg):
    """Remove only verified per-assembly input and intermediate FASTAs."""
    root = Path(cfg["output"])
    ids = [cfg["pilot"], *cfg["pending"]]
    summary = json.loads((root / "batch_summary.json").read_text())
    totals = summary["totals"]
    check(summary["assemblies"] == len(ids) == len(set(ids)), "Incomplete merge")
    with (root / "merged_summary.tsv").open() as f:
        merged = list(csv.DictReader(f, delimiter="\t"))
    check([x["assembly"] for x in merged] == ids, "Wrong assembly list")
    for filename, expected in [("merged_hits.tsv", totals["hsp_count"]),
                               ("merged_classification.tsv", totals["proteins"])]:
        with (root / filename).open() as f:
            check(sum(1 for _ in csv.DictReader(f, delimiter="\t")) == expected, filename)
    save_interesting(cfg)
    keep = []
    targets = []
    for acc in ids:
        d = root / acc
        check(d.resolve().parent == root.resolve() and not d.is_symlink(), "Invalid directory")
        with (d / "hits.tsv").open() as f:
            hits = {h["sseqid"].removeprefix("lcl|")
                    for h in csv.DictReader(f, delimiter="\t")}
        seqs = core.read_fasta(d / "assembly.fna")
        check(core.read_fasta(d / "hit_contigs.fna") == {k: seqs[k] for k in hits},
              acc + " hit sequence mismatch")
        with (d / "classification.tsv").open() as f:
            calls = {r["variant"]: r["set"] for r in csv.DictReader(f, delimiter="\t")}
        proteins = core.read_fasta(d / "assembly.faa")
        check(set(proteins) == set(calls), acc + " prediction mismatch")
        with (d / "accepted.faa").open() as f:
            accepted = list(core.fasta(f))
        check({h.split()[0]: seq for h, seq in accepted} ==
              {k: proteins[k] for k in calls if calls[k] == "accepted"}, acc + " accepted mismatch")
        keep.extend((f"{h} assembly={acc}", seq) for h, seq in accepted)
        for name in ("assembly.fna", "assembly.faa", "rejected.faa"):
            path = d / name
            if path.is_file():
                check(not path.is_symlink() and path.stat().st_nlink == 1, str(path))
                targets.append(path)
    with (root / "merged_accepted.faa").open() as f:
        check(list(core.fasta(f)) == keep and len(keep) == totals["accepted"], "Merged FASTA mismatch")
    size = sum(p.stat().st_size for p in targets)
    for path in targets:
        path.unlink()
    check(all(not p.exists() for p in targets), "Incomplete FASTA cleanup")
    print("Removed", len(targets), "input and intermediate FASTAs,", size, "bytes")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["prepare", "submit", "screen", "batch", "worker", "merge", "cleanup"])
    p.add_argument("--config", required=True, type=Path)
    args = p.parse_args()
    config = args.config.resolve()
    cfg = json.loads(config.read_text())
    out = Path(cfg["output"])
    check(out.is_absolute() and out.is_dir(), "Specify an existing absolute output directory")
    if args.stage == "cleanup":
        cleanup(cfg)
    elif args.stage == "merge":
        merge(cfg)
        cleanup(cfg)
    elif args.stage == "batch":
        batch(cfg, config)
    elif args.stage == "worker":
        worker(cfg)
    elif args.stage == "submit":
        submit(cfg, out, config)
    elif args.stage == "prepare":
        prepare(cfg, out)
    else:
        screen(cfg, out)


if __name__ == "__main__":
    main()
