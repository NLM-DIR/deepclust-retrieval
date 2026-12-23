"""Paired Illumina workflow. Read every input and resource limit from the run JSON.

Run via search_prodigal_profile.py reassemble --config PATH. A new output
directory is required so stopped runs cannot contribute partial FASTQs.
"""
from collections import deque
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import io
from itertools import groupby
import json
from operator import itemgetter
import os
from pathlib import Path
import re
import resource
import subprocess as sp
import time

from Bio.Seq import Seq
import pyhmmer
from pyhmmer import easel, plan7

from revalidate_current_contigs import fasta, read_fasta
from search_prodigal_profile import CONSENSUS, STAT_LINE, checked_tool


def log(*args):
    print(time.strftime("%Y-%m-%d %H:%M:%S"), *args, flush=True)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def dump(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2)
        f.write("\n")


def digest(path, algorithm="sha256"):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, algorithm).hexdigest()


def logan(cfg):
    """Pin both live streams to the identical object version."""
    req = [
        cfg["curl"],
        "--fail",
        "--location",
        "--silent",
        "--show-error",
        "--retry",
        str(cfg["retries"]),
        "--max-time",
        str(cfg["download_timeout"]),
        "--header",
        "If-Match: " + cfg["etag"],
        cfg["source_url"],
    ]
    with sp.Popen(req, stdout=sp.PIPE) as get, sp.Popen(
        [cfg["zstd"], "-dc"], stdin=get.stdout, stdout=sp.PIPE
    ) as dec:
        get.stdout.close()
        with io.TextIOWrapper(dec.stdout, encoding="ascii") as text:
            yield from fasta(text)
        dec.wait()
        get.wait()
        log("LOGAN curl and zstd exit codes", get.returncode, dec.returncode)
        require(not get.returncode and not dec.returncode, "Incomplete LOGAN stream")


def predict(cfg, out):
    def batches():
        buf = io.StringIO()
        count = 0
        for name, seq in logan(cfg):
            require(name.startswith(cfg["run"] + "_") and seq, "Unexpected LOGAN record")
            if count and count + len(seq) > cfg["batch_nt"]:
                yield buf.getvalue()
                buf = io.StringIO()
                count = 0
            buf.write(f">{name}\n{seq}\n")
            count += len(seq)
            stats["contigs"] += 1
            stats["bases"] += len(seq)
        if count:
            yield buf.getvalue()

    def worker(chunk):
        return checked_tool(
            [
                cfg["prodigal"],
                "-i",
                "/dev/stdin",
                "-a",
                "/dev/stdout",
                "-o",
                "/dev/null",
                "-p",
                cfg["prodigal_mode"],
                "-q",
            ],
            chunk,
        )

    def consume(job):
        for header, seq in fasta(io.StringIO(job.result())):
            name, start, end, strand, attrs = header.split(" # ", 4)
            partial = dict(pair.split("=", 1) for pair in attrs.split(";") if "=" in pair)["partial"]
            seq = seq.removesuffix("*")
            require(seq and "*" not in seq, "Invalid prediction " + name)
            writer.writerow([name, name.rsplit("_", 1)[0], start, end, strand, partial, len(seq)])
            proteins.write(f">{name}\n{seq}\n")
            stats["proteins"] += 1
            stats["partial"] += int(partial != "00")
        log("Predictions written", stats["proteins"])

    stats = dict(contigs=0, bases=0, proteins=0, partial=0)
    queue = deque()
    with gzip.open(out / "predictions.faa.gz", "xt", compresslevel=1) as proteins, gzip.open(
        out / "predictions.tsv.gz", "xt", compresslevel=1
    ) as table, ThreadPoolExecutor(cfg["prediction_workers"]) as pool:
        writer = csv.writer(table, delimiter="\t", lineterminator="\n")
        writer.writerow("protein contig start end strand partial aa".split())
        for chunk in batches():
            queue.append(pool.submit(worker, chunk))
            if len(queue) > cfg["prediction_workers"]:
                consume(queue.popleft())
        for job in queue:
            consume(job)
    require(stats["contigs"] and stats["proteins"], "No contigs or predictions")
    dump(out / "prediction.json", stats)
    return stats


def build_model(cfg, abc, background):
    """Preserve A3M case and match columns. Pad inserts only within their own gap."""
    alignment = {}
    with open(cfg["domain_a3m"]) as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                require(name not in alignment, "Duplicate domain ID")
                alignment[name] = []
            else:
                alignment[name].append(line.strip())
    n = cfg["profile_columns"]
    parts = {}
    for name, lines in alignment.items():
        inserts = [""]
        matches = []
        for letter in "".join(lines):
            if letter.islower():
                inserts[-1] += letter.upper()
            elif letter != ".":
                matches.append(letter)
                inserts.append("")
        require(len(matches) == n, "Wrong match-state count for " + name)
        parts[name] = inserts, matches + [""]
    widths = [max(len(ins[i]) for ins, _ in parts.values()) for i in range(n + 1)]
    lines = ["# STOCKHOLM 1.0", "#=GF ID " + cfg["profile_name"]]
    for name, (ins, ma) in parts.items():
        lines.append(name + " " + "".join(s.ljust(w, "-") + c for s, w, c in zip(ins, widths, ma)))
    lines += ["#=GC RF " + "".join("." * w + "x" for w in widths)[:-1], "//", ""]
    with easel.MSAFile(
        io.BytesIO("\n".join(lines).encode()), format="stockholm", alphabet=abc, digital=True
    ) as reader:
        msa = reader.read()
    model, _, _ = plan7.Builder(abc, architecture="hand").build_msa(msa, background)
    require(model.M == n, "PyHMMER model lost match states")
    return model


def discovery(cfg, out, stats):
    start = time.monotonic()
    abc = easel.Alphabet.amino()
    bg = plan7.Background(abc)
    hmm = build_model(cfg, abc, bg)
    with gzip.open(out / "predictions.faa.gz", "rb") as f, easel.SequenceFile(
        f, format="fasta", digital=True, alphabet=abc
    ) as seqs:
        block = seqs.read_block()
    require(len(block) == stats["proteins"], "Prediction count mismatch")
    begin = time.monotonic()
    hits = plan7.Pipeline(abc, background=bg, E=cfg["report_evalue"]).search_hmm(hmm, block)
    elapsed = time.monotonic() - begin
    require(hits.Z == len(block), "Incomplete protein database")
    reports = {h.name.decode(): h for h in hits if h.reported}
    retained = {}
    selected = set()
    with gzip.open(out / "predictions.tsv.gz", "rt") as f, gzip.open(
        out / "profile_hits.tsv.gz", "xt"
    ) as scores:
        reader = csv.DictReader(f, delimiter="\t")
        fields = (
            reader.fieldnames
            + "evalue score aligned_columns profile_coverage_pct protein_from protein_to profile_from profile_to domain_i_evalue domain_score retained".split()
        )
        writer = csv.DictWriter(scores, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in reader:
            name = row["protein"]
            if name not in reports:
                continue
            h = reports.pop(name)
            dom = h.best_domain
            al = dom.alignment
            cols = sum(a != "." and b != "-" for a, b in zip(al.hmm_sequence, al.target_sequence))
            passed = h.evalue <= cfg["discovery_evalue"]
            if passed:
                selected.add(row["contig"])
                retained[name] = h.evalue
            writer.writerow(
                dict(
                    row,
                    evalue=h.evalue,
                    score=h.score,
                    aligned_columns=cols,
                    profile_coverage_pct=round(100 * cols / hmm.M, 4),
                    protein_from=al.target_from,
                    protein_to=al.target_to,
                    profile_from=al.hmm_from,
                    profile_to=al.hmm_to,
                    domain_i_evalue=dom.i_evalue,
                    domain_score=dom.score,
                    retained=int(passed),
                )
            )
    require(not reports, "Unmapped PyHMMER results")
    summary = dict(
        engine="PyHMMER",
        version=pyhmmer.__version__,
        profile_columns=hmm.M,
        protein_predictions=len(block),
        Z=hits.Z,
        reported_predictions=sum(h.reported for h in hits),
        passing_predictions=len(retained),
        hit_contigs=len(selected),
        search_seconds=elapsed,
        total_seconds=time.monotonic() - start,
        maximum_evalue=cfg["discovery_evalue"],
    )
    log("Discovery", summary)
    dump(out / "discovery.json", summary)
    return selected, retained


def recover(cfg, out, stats, selected):
    pending = selected.copy()
    count = bases = kept = 0
    with (out / "hit_contigs.fna").open("x") as f:
        for header, seq in logan(cfg):
            count += 1
            bases += len(seq)
            cid = header.split()[0]
            if cid in selected:
                pending.remove(cid)
                f.write(f">{header}\n{seq}\n")
                kept += len(seq)
    require(
        not pending and (count, bases) == (stats["contigs"], stats["bases"]),
        "Contig recovery incomplete",
    )
    log("Recovered", len(selected), "full contigs", kept, "nt")


def recruit(cfg, p):
    run = cfg["run"]
    reference = "hit_contigs.fna"
    reads = [
        cfg["fastq"],
        "--split-spot",
        "--skip-technical",
        "--defline-seq",
        "@$ac.$si/$ri",
        "--defline-qual",
        "+",
        "-Z",
        cfg["sra_path"],
    ]
    mapper = [
        cfg["minimap"],
        "-ax",
        cfg["mapper_preset"],
        "--frag=yes",
        "--secondary=yes",
        "-t",
        str(cfg["mapping_workers"]),
        str(p / reference),
        "-",
    ]
    log(reads, mapper)
    dump(
        p / "mapping_settings.json",
        dict(
            reads=reads,
            minimap2=mapper,
            reference=reference,
            reference_sha256=digest(p / reference),
            rule="Either mate aligned, including secondary and supplementary alignments. Retain both mates once per spot.",
        ),
    )
    complement = bytes.maketrans(b"ACGTRYKMSWBDHVNacgtrykmswbdhvn", b"TGCAYRMKSWVHDBNtgcayrmkswvhdbn")

    def fastq(name, read, idx):
        flag, seq, quality = read
        if flag & 16:
            seq = seq.translate(complement)[::-1]
            quality = quality[::-1]
        return b"@" + name + idx + seq + b"\n+\n" + quality + b"\n"

    def lines(pipe):
        for line in pipe:
            if not line.startswith(b"@"):
                yield line.rstrip(b"\n").split(b"\t", 11)

    prefix = (run + ".").encode()
    spots = kept = primary = bases = kept_bases = both = mapped = alt = additional = 0
    start = time.monotonic()
    with open(p / "mates_1.fastq", "xb", buffering=1048576) as m1, open(
        p / "mates_2.fastq", "xb", buffering=1048576
    ) as m2:
        with sp.Popen(reads, stdout=sp.PIPE) as src, sp.Popen(
            mapper, stdin=src.stdout, stdout=sp.PIPE, bufsize=1048576
        ) as align:
            src.stdout.close()
            try:
                for name, block in groupby(lines(align.stdout), key=itemgetter(0)):
                    spots += 1
                    require(
                        name == prefix + str(spots).encode(),
                        f"Unexpected read ID at spot {spots}: {name}",
                    )
                    records = {}
                    aligned = 0
                    fetch = False
                    for fields in block:
                        flag = int(fields[1])
                        if not flag & 4:
                            require(any(op in fields[5] for op in (b"M", b"=", b"X")), "Invalid CIGAR")
                            fetch = True
                        if flag & 2304:
                            alt += 1
                            continue
                        idx = flag & 192
                        require(idx in (64, 128) and idx not in records, "Invalid mate flag")
                        seq, qual = fields[9:11]
                        require(
                            len(seq) == len(qual) and seq != b"*" and qual != b"*",
                            "Missing primary read or quality",
                        )
                        records[idx] = (flag, seq, qual)
                        primary += 1
                        bases += len(seq)
                        if not flag & 4:
                            aligned += 1
                    require(len(records) == 2, "Missing primary mate")
                    if fetch:
                        m1.write(fastq(name, records[64], b"/1\n"))
                        m2.write(fastq(name, records[128], b"/2\n"))
                        kept += 1
                        kept_bases += len(records[64][1]) + len(records[128][1])
                        both += int(aligned == 2)
                        mapped += aligned
                        additional += int(aligned == 0)
                    if spots % 1000000 == 0:
                        log(
                            "processed",
                            spots,
                            "of",
                            cfg["expected_spots"],
                            "kept",
                            kept,
                            "seconds",
                            round(time.monotonic() - start),
                        )
            finally:
                align.stdout.close()
                ar = align.wait()
                sr = src.wait()
                log("minimap2", ar, "fastq-dump", sr, "spots", spots, "kept", kept, "bases", bases)
    require(
        ar == sr == 0
        and spots == cfg["expected_spots"]
        and primary == 2 * spots
        and bases == cfg["expected_bases"],
        "Incomplete mapping, refusing to assemble",
    )
    dump(
        p / "mapping.json",
        dict(
            spots=spots,
            primary=primary,
            bases=bases,
            pairs_recruited=kept,
            recruited_bases=kept_bases,
            both_mapped_primary=both,
            one_mapped_primary=kept - both - additional,
            other_alignment_only=additional,
            mapped_primary=mapped,
            additional_alignments=alt,
            map_exit=ar,
            read_exit=sr,
            elapsed_seconds=round(time.monotonic() - start, 2),
        ),
    )

    return kept


def hhsearch(cfg, name, seq):
    cmd = [
        cfg["hhsearch"],
        "-i",
        "stdin",
        "-d",
        cfg["database"],
        "-o",
        "stdout",
        *cfg["hhsearch_options"],
        "-cpu",
        "1",
        "-maxres",
        str(max(cfg["profile_columns"], len(seq)) + cfg["hh_padding"]),
    ]
    report = checked_tool(cmd, ">" + name + "\n" + seq + "\n", env=dict(os.environ, HHLIB=cfg["hhlib"]))
    for key, expected in [("Query", name), ("Match_columns", str(len(seq))), ("Searched_HMMs", "1")]:
        value = re.search("^" + key + r"\s+(\S+)", report, re.M)
        require(value and value[1] == expected, "Invalid HHsearch " + key + " for " + name)
    sections = re.split(r"^No \d+\s*\n", report, flags=re.M)
    if len(sections) == 1:
        require(
            not re.search(r"^\s*\d+\s+\S+\s+[\d.]+\s+", sections[0], re.M), "Missing HHsearch alignment"
        )
    for section in sections[1:]:
        require(section.startswith(">" + cfg["profile_name"] + "\n"), "Wrong HHsearch profile")
        probability, evalue, score, cols = STAT_LINE.search(section).groups()
        coords = {"Q": [], "T": []}
        for side, start, end, length in CONSENSUS.findall(section):
            require(
                int(length) == (len(seq) if side == "Q" else cfg["profile_columns"]),
                "Truncated alignment",
            )
            coords[side].append((int(start), int(end)))
        q, t = coords["Q"], coords["T"]
        require(
            q and t and int(cols) <= min(t[-1][1] - t[0][0] + 1, q[-1][1] - q[0][0] + 1),
            "Invalid coordinates",
        )
        yield dict(
            hh_probability=probability,
            hh_evalue=evalue,
            hh_score=score,
            aligned_columns=int(cols),
            protein_from=q[0][0],
            protein_to=q[-1][1],
            profile_from=t[0][0],
            profile_to=t[-1][1],
        )


def crosscheck(cfg, out, selected):
    """Diagnostic comparison only. Do not change the contigs selected by PyHMMER."""
    checked = set()
    with gzip.open(out / "predictions.faa.gz", "rt") as f, (out / "hhsearch_check.tsv").open(
        "x"
    ) as table:
        w = csv.DictWriter(
            table,
            fieldnames="protein pyhmmer_evalue hh_probability hh_evalue hh_score aligned_columns protein_from protein_to profile_from profile_to".split(),
            delimiter="\t",
            lineterminator="\n",
        )
        w.writeheader()
        for header, seq in fasta(f):
            if header in selected:
                checked.add(header)
                for hit in list(hhsearch(cfg, header, seq)) or [{}]:
                    w.writerow(dict(protein=header, pyhmmer_evalue=selected[header], **hit))
    require(checked == selected.keys(), "Missing cross-check predictions")


def saute_length_args(cfg):
    """Only override SAUTE's length floor when the run explicitly requests it."""
    if "saute_min_hit_len" not in cfg:
        return []
    length = cfg["saute_min_hit_len"]
    require(
        type(length) is int and 0 < length <= 2147483647,
        "saute_min_hit_len must be a positive 32-bit integer in nt",
    )
    return ["--min_hit_len", str(length)]


def assemble(cfg, out, *, reads_dir=None):
    if reads_dir is None:
        reads_dir = out
    cmd = [
        cfg["saute"],
        "--reads",
        str(reads_dir / "mates_1.fastq") + "," + str(reads_dir / "mates_2.fastq"),
        "--targets",
        cfg["bait_fasta"],
        "--genetic_code",
        str(cfg["genetic_code"]),
        "--cores",
        str(cfg["workers"]),
        *saute_length_args(cfg),
        "--gfa",
        str(out / "assembly.gfa"),
        "--all_variants",
        str(out / "assembly.fna"),
    ]
    log("SAUTE", cmd)
    with (out / "saute.log").open("x") as logf:
        sp.run(cmd, stdout=logf, stderr=sp.STDOUT, check=True, cwd=out)
    require(
        (out / "assembly.gfa").is_file() and (out / "assembly.fna").is_file(), "SAUTE output missing"
    )


def path_hits(cfg, name, sequence):
    """Score each stop-free stretch and retain one-based coordinates on the original path."""
    for part in re.finditer(r"[^*]+", sequence):
        identifier = name if "*" not in sequence else f"{name}_from_{part.start() + 1}"
        for hit in hhsearch(cfg, identifier, part.group()):
            hit["protein_from"] += part.start()
            hit["protein_to"] += part.start()
            yield hit


def classify(cfg, out):
    def translations():
        with (out / "assembly.fna").open() as dna:
            for i, (header, bases) in enumerate(fasta(dna), 1):
                name = cfg["run"] + "_variant_" + str(i)
                require(bases and len(bases) % 3 == 0, "SAUTE path not in frame: " + header)
                seq = str(Seq(bases).translate(table=cfg["genetic_code"])).removesuffix("*")
                yield name, header, seq

    return classify_proteins(cfg, out, translations(), "assembly.faa")


def classify_proteins(cfg, out, proteins, fasta_name):
    """Score translated paths or original predicted proteins with the same profile rules."""
    baits = read_fasta(Path(cfg["bait_fasta"]))
    n = cfg["profile_columns"]
    counts = {"accepted": 0, "rejected": 0}
    with (out / fasta_name).open("x") as aa, (
        out / "accepted.faa"
    ).open("x") as ok, (out / "rejected.faa").open("x") as reject, (out / "classification.tsv").open(
        "x"
    ) as table:
        fields = "variant source_header length_aa aligned_columns profile_length coverage_pct hh_probability hh_evalue hh_score protein_from protein_to profile_from profile_to exact_bait set reasons".split()
        w = csv.DictWriter(table, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for name, header, seq in proteins:
            require(seq, "Empty translation: " + header)
            stops = [str(i + 1) for i, aa_code in enumerate(seq) if aa_code == "*"]
            longest = max(map(len, seq.split("*")))
            hit = max(path_hits(cfg, name, seq), key=itemgetter("aligned_columns"), default={})
            cols = hit.get("aligned_columns", 0)
            reasons = []
            if stops:
                reasons.append("internal stops at codons " + ", ".join(stops))
            if longest <= cfg["final_length_gt"]:
                reasons.append(f"length <= {cfg['final_length_gt']} aa")
            if not hit:
                reasons.append("no profile hit")
            elif 100 * cols < cfg["final_min_coverage"] * n:
                reasons.append(f"coverage < {cfg['final_min_coverage']}%")
            group = "rejected" if reasons else "accepted"
            counts[group] += 1
            rec = f">{name} {header}\n{seq}\n"
            aa.write(rec)
            (reject if reasons else ok).write(rec)
            exact = ",".join(k for k, v in baits.items() if v.removesuffix("*") == seq)
            w.writerow(
                dict(
                    hit,
                    variant=name,
                    source_header=header,
                    length_aa=longest,
                    aligned_columns=cols,
                    profile_length=n,
                    coverage_pct=round(100 * cols / n, 4),
                    exact_bait=exact,
                    set=group,
                    reasons="; ".join(reasons),
                )
            )
    return counts


def run_reassembly(config):
    cfg = json.loads(config.read_text())
    saute_length_args(cfg)  # Fail before downloading contigs or mapping reads.
    out = Path(cfg["output"])
    require(out.is_absolute() and not out.exists(), "Supply a fresh absolute output directory")
    require(
        re.fullmatch(r"[SED]RR\d+", cfg["run"]) and cfg["run"] in cfg["source_url"], "Invalid run or URL"
    )
    require((cfg["platform"], cfg["layout"]) == ("ILLUMINA", "PAIRED"), "Paired Illumina input required")
    require(0 < cfg["discovery_evalue"] <= cfg["report_evalue"], "Invalid discovery/reporting limits")
    require(
        0 < cfg["prediction_workers"] <= cfg["workers"] - 4
        and 0 < cfg["mapping_workers"] <= cfg["workers"] - 4,
        "Worker budget exceeded",
    )
    resource.setrlimit(resource.RLIMIT_AS, (cfg["memory_bytes"],) * 2)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    for role in ("domain_a3m", "bait_fasta"):
        require(digest(cfg[role]) == cfg[role + "_sha256"], "Unexpected " + role)
    require(
        digest(cfg["database"] + "_hhm.ffdata") == cfg["database_sha256"], "Unexpected HHsearch profile"
    )
    require(len(read_fasta(Path(cfg["bait_fasta"]))) == cfg["bait_count"], "Wrong number of baits")
    out.mkdir()
    dump(out / "settings.json", cfg)
    log("Checking SRA", cfg["sra_path"])
    require(
        Path(cfg["sra_path"]).stat().st_size == cfg["sra_bytes"]
        and digest(cfg["sra_path"], "md5") == cfg["sra_md5"],
        "SRA verification failed",
    )
    log("Predicting from live LOGAN", cfg["source_url"])
    stats = predict(cfg, out)
    selected, retained = discovery(cfg, out, stats)
    crosscheck(cfg, out, retained)
    recover(cfg, out, stats, selected)
    result = dict(run=cfg["run"], hit_contigs=len(selected), recruited_pairs=0)
    if selected:
        result["recruited_pairs"] = recruit(cfg, out)
    if result["recruited_pairs"]:
        assemble(cfg, out)
        result.update(classify(cfg, out))
        result["status"] = (
            "classified" if result["accepted"] + result["rejected"] else "no SAUTE variants"
        )
    else:
        result["status"] = "no recruited pairs" if selected else "no qualifying contigs"
    log("Complete", result)
    dump(out / "summary.json", result)
