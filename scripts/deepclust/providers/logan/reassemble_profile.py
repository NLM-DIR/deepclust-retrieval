"""Paired Illumina workflow. Read every input and resource limit from the run JSON.

Run via search_prodigal_profile.py reassemble --config PATH. A new output
directory is required so stopped runs cannot contribute partial FASTQs.
"""
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import csv
import gzip
import hashlib
import io
from itertools import groupby
import json
from math import ceil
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


@contextmanager
def read_stream(command, *, stream_accession, directory, quality=None):
    """Keep VDB settings private to this reader, including the temporary cache switch."""
    if not stream_accession:
        with sp.Popen(command, stdout=sp.PIPE) as proc:
            yield proc
        return
    require(re.fullmatch(r"[SED]RR[0-9]+", command[-1]), "Expected an SRA accession")
    require(hasattr(os, "memfd_create") and Path("/proc/self/fd").is_dir(),
            "Accession streaming needs Linux in-memory VDB settings")
    settings = (
        '/repository/user/cache-disabled = "true"\n'
        '/repository/user/main/public/cache-disabled = "true"\n'
        '/repository/user/main/public/cache-enabled = "false"\n'
        '/repository/user/main/public/disabled = "true"\n'
    )
    if quality is not None:
        require(quality in ("ZR", "RZ"), "Use the VDB quality preference ZR or RZ")
        settings += f'/libs/vdb/quality = "{quality}"\n'
    with os.fdopen(os.memfd_create("sra-no-cache"), "w+") as config:
        config.write(settings)
        config.seek(0)
        fd = config.fileno()
        env = dict(os.environ, NCBI_SETTINGS=f"/proc/self/fd/{fd}")
        # A nonempty or even empty NCBI_TMP_CACHE forces VDB to use disk.
        env.pop("NCBI_TMP_CACHE", None)
        with sp.Popen(command, cwd=directory, stdout=sp.PIPE, env=env, pass_fds=(fd,)) as proc:
            yield proc
        require(proc.returncode == 0,
                f"SRA stream for {command[-1]} failed with exit {proc.returncode}")


def read_command(cfg, *, stream_accession):
    return [
        cfg["fastq"],
        "--split-spot",
        "--skip-technical",
        "--defline-seq",
        "@$ac.$si/$ri",
        "--defline-qual",
        "+",
        "-Z",
        cfg["run"] if stream_accession else cfg["sra_path"],
    ]


def recruit(cfg, p, *, stream_accession=False):
    run = cfg["run"]
    reference = cfg.get("recruitment_reference", "hit_contigs.fna")
    require(reference in ("hit_contigs.fna", "tblastn_contigs.fna"),
            "Use a hit-contig FASTA from this run")
    reads = read_command(cfg, stream_accession=stream_accession)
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
            read_source="accession" if stream_accession else "existing_file",
            sra_disk_cache=False if stream_accession else None,
            sra_quality=cfg.get("sra_quality") if stream_accession else None,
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
        with read_stream(reads, stream_accession=stream_accession, directory=p,
                         quality=cfg.get("sra_quality")) as src, sp.Popen(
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


def hhsearch(cfg, name, seq, *, capture=False):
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
        hit = dict(
            hh_probability=probability,
            hh_evalue=evalue,
            hh_score=score,
            aligned_columns=int(cols),
            protein_from=q[0][0],
            protein_to=q[-1][1],
            profile_from=t[0][0],
            profile_to=t[-1][1],
        )
        if capture:
            hit["q"], hit["t"], hit["marks"] = aligned_sequences(section)
            require(hit["q"].replace("-", "") == seq[hit["protein_from"]-1:hit["protein_to"]],
                    "Query alignment differs from protein FASTA")
        yield hit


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


def assemble(cfg, out, *, reads_dir=None, extend_ends=False):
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
        *(["--extend_ends"] if extend_ends else []),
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


def minimum_aligned_residues(cfg):
    """A single alignment cannot cover more profile positions than query residues."""
    return ceil(cfg["profile_columns"] * cfg["final_min_coverage"] / 100)


def path_hits(cfg, name, sequence):
    """Score each stop-free stretch and retain one-based coordinates on the original path."""
    minimum = minimum_aligned_residues(cfg)
    for part in re.finditer(r"[^*]+", sequence):
        if part.end() - part.start() < minimum:
            continue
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


def classify_proteins(cfg, out, proteins, fasta_name, *, alignments=None):
    """Score translated paths or original predicted proteins with the same profile rules."""
    baits = read_fasta(Path(cfg["bait_fasta"]))
    n = cfg["profile_columns"]
    minimum = minimum_aligned_residues(cfg)
    counts = {"accepted": 0, "rejected": 0, "hhsearch_skipped_short": 0}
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
            if alignments is not None:
                require(not stops, "Unexpected internal stop in a Prodigal prediction")
            if longest < minimum:
                counts["hhsearch_skipped_short"] += 1
                candidates = ()
            elif alignments is not None:
                candidates = hhsearch(cfg, name, seq, capture=True)
            else:
                candidates = path_hits(cfg, name, seq)
            hit = max(candidates, key=itemgetter("aligned_columns"), default={})
            cols = hit.get("aligned_columns", 0)
            reasons = []
            if stops:
                reasons.append("internal stops at codons " + ", ".join(stops))
            if longest <= cfg["final_length_gt"]:
                reasons.append(f"length <= {cfg['final_length_gt']} aa")
            if longest < minimum:
                reasons.append(f"HHsearch skipped (<{minimum} aa)")
            elif not hit:
                reasons.append("no profile hit")
            elif 100 * cols < cfg["final_min_coverage"] * n:
                reasons.append(f"coverage < {cfg['final_min_coverage']}%")
            group = "rejected" if reasons else "accepted"
            counts[group] += 1
            if alignments is not None and hit:
                alignments.append(dict(hit, id=name, aa=len(seq), result=" / ".join(reasons) or group))
                for field in ("q", "t", "marks"):
                    del hit[field]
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

def aligned_sequences(section):
    """Remove double gaps used for template insertions and preserve actual query residues."""
    lines = section.splitlines()
    query, target, symbols = [], [], []
    for i, line in enumerate(lines):
        if not line.startswith("Q NODE_"):
            continue
        q = line.split()[3]
        t = lines[i+3].split()[3]
        require(lines[i+3].startswith("T Consensus") and len(q) == len(t), "Bad HHR block")
        offset = line.index(q)
        marks = lines[i+2][offset:offset+len(q)].ljust(len(q))
        for a,b,m in zip(q,t,marks,strict=True):
            if a in ".-" and b in ".-":
                continue
            query.append(a.replace(".","-"))
            target.append(b.replace(".","-"))
            symbols.append(m)
    return "".join(query), "".join(target), "".join(symbols)


def profile_reports(cfg, out, alignments, summary):
    import html
    from PIL import Image, ImageDraw, ImageFont
    model = Path(cfg["database"]+"_hhm.ffdata").read_bytes().decode("ascii")
    consensus = "".join(model.split(">Consensus\n",1)[1].split(">",1)[0].split()).replace("x","~")
    n = cfg["profile_columns"]
    require(len(consensus)==n, "Unexpected profile consensus")
    hits = sorted(alignments, key=lambda h:(-h["aligned_columns"], float(h["hh_evalue"])))
    depth = [0]*n
    for h in hits:
        start = h["profile_from"]-1
        require(h["t"].replace("-","")==consensus[start:h["profile_to"]],"Profile mismatch")
        h["positions"] = []
        for a,b in zip(h["q"], h["t"], strict=True):
            if b == "-":
                continue
            if a != "-":
                depth[start]+=1
                h["positions"].append(start)
            start+=1
        require(len(h["positions"])==h["aligned_columns"],"Miscounted aligned columns")
    run = cfg["run"]
    width=1600
    height=365+max(1,len(hits))*27
    image=Image.new("RGB",(width,height),"white")
    draw=ImageDraw.Draw(image)
    def label(x,y,text,size=16):
        draw.text((x,y),str(text),font=fonts[size],fill="#15324a")
    fonts={s:ImageFont.truetype(cfg["report_font"],s) for s in (16,20,28)}
    label(38,20,run+"    /    HHsearch profile alignments",28)
    skipped = summary.get("hhsearch_skipped_short", 0)
    searched = summary["proteins"] - skipped
    label(38,70,f"{len(hits)} of {searched} searched proteins with a reported hit. {skipped} too short to search. Peak depth {max(depth)}.",20)
    left=245
    scale=1002/n
    for j,v in enumerate(depth):
        if v:
            draw.rectangle([left+j*scale,225-103*v/max(depth),left+(j+1)*scale-1,225],fill="#00756f")
    for pos in [1,*range(50,n,50),n]:
        x=left+(pos-1)*scale
        label(x-6,233,pos)
        draw.line((x,265,x,height-60),fill="#dae5ee")
    label(38,268,"Contig / ORF");label(1260,268,"Coverage   Probability    E-value")
    body=['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">',
          '<title>'+run+' protein alignments</title><style>body{font:16px/1.5 system-ui;color:#15324a;max-width:1150px;margin:auto;padding:18px}pre{overflow:auto;font:15px/1.4 monospace;background:#eef5f7;padding:15px}img{width:100%}b{color:#056862}article{border-top:1px solid #c5d9de}h3{overflow-wrap:anywhere}</style>',
          f'<h1>{run} · HHsearch profile alignments</h1>',
          f'<p>{summary["recruited_pairs"]:,} read pairs · {summary["spades_contigs"]:,} contigs · {summary["proteins"]:,} proteins · {len(hits):,} with alignments · {summary["accepted"]:,} accepted.</p>',
          f'<p>HHsearch examined {searched:,} proteins and skipped {skipped:,} shorter than {minimum_aligned_residues(cfg)} aa.</p>',
          '<p>Each protein is shown with its longest single alignment by residue pairs. Dashes are gaps. The profile uses ~ for weakly conserved positions. All reported probabilities are included.</p>',
          '<img src="profile_hits.png" alt="Protein matches by profile position">']
    for i,h in enumerate(hits):
        y=300+i*27
        name=h["id"].split("_")
        label(38,y,"NODE_"+name[1]+" / "+name[-1])
        cov=h["aligned_columns"]/n
        label(1260,y,f"{cov:.1%}");label(1360,y,h["hh_probability"]+"%");label(1480,y,h["hh_evalue"])
        for j in h["positions"]:
            draw.rectangle([left+j*scale,y+2,left+(j+1)*scale-1,y+17],fill="#00756f")
        body.append(f'<article><h3>{html.escape(h["id"])}</h3><p>{h["aa"]} aa · {h["aligned_columns"]}/{n} ({cov:.1%}) · probability {h["hh_probability"]}% · E-value {h["hh_evalue"]} · score {h["hh_score"]} · {html.escape(h["result"])}</p><pre>')
        a,b=h["protein_from"],h["profile_from"]
        for k in range(0,len(h["q"]),80):
            q,t,m=(h[key][k:k+80] for key in ("q","t","marks"))
            qa,tb=len(q)-q.count("-"),len(t)-t.count("-")
            body.append(f'Protein   {str(a) if qa else "":>4} {q} {a+qa-1 if qa else ""}\n               {html.escape(m)}\n<b>Consensus {str(b) if tb else "":>4} {t} {b+tb-1 if tb else ""}</b>\n\n')
            a+=qa
            b+=tb
        body.append("</pre></article>")
    label(38,height-40,"Horizontal axis = profile position. Gaps do not contribute to depth. Sorted by aligned columns.")
    with (out/"profile_hits.png").open("xb") as dest:
        image.save(dest,format="PNG")
    with (out/"profile_hits.html").open("x") as dest:
        dest.write("".join(body)+"</html>")
