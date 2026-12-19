#!/usr/bin/env python3
"""Automatic defense islands from DNA or saved CDSs.

Use --config with local settings, --database FULL_PREFIX and a new --out-dir.
The config resolves model_config relative to its own directory. Python 3.11,
Biopython, BLAST+, HMMER and DefenseFinder are required. Pyrodigal is
needed for DNA without annotated CDSs. Only --nucleotide uses the network.

Every run writes proteins.faa, ordered.faa, a checkpoint, ArchProt.csv,
annotations.tsv and islands.tsv. Saved paths and system calls are optional.
DefenseFinder can create thousands of intermediate files under the run folder.
The final TSV contains eight columns. Each === row closes the preceding block.
"""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from dataclasses import dataclass
import hashlib
import io
from itertools import chain
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from urllib.parse import urlencode
from urllib.request import urlopen
import zipfile

from Bio import SeqIO

def dna_records(path):
    seen = set()
    with open(path, encoding="utf-8") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            if not record.id or record.id in seen or not record.seq:
                raise ValueError(f"{path}: empty or duplicate FASTA record {record.id!r}")
            seen.add(record.id)
            yield record
    if not seen:
        raise ValueError(f"{path}: no FASTA records")


def orf_finder():
    import pyrodigal
    bins = pyrodigal.MetagenomicBins(
        model for model in pyrodigal.METAGENOMIC_BINS
        if model.training_info.translation_table == 11
    )
    if not bins:
        raise ValueError("No code-11 Pyrodigal models available")
    print(f"Pyrodigal {pyrodigal.__version__}, meta mode, code 11, {len(bins)} models",
          file=sys.stderr)
    return pyrodigal.GeneFinder(meta=True, metagenomic_bins=bins)


def efetch(db, accession, report):
    params = dict(db=db, id=accession, rettype=report, retmode="text",
                  tool="islands")
    print(f"NCBI EFetch {db} {accession} {report}", file=sys.stderr)
    # Space requests within NCBI's limit of three calls per second without a key.
    time.sleep(1 / 3)
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
    return io.TextIOWrapper(urlopen(url + urlencode(params)), encoding="utf-8")


def genbank_record(contig):
    with efetch("nuccore", contig, "gbwithparts") as handle:
        record = SeqIO.read(handle, "genbank")
    if record.id != contig:
        raise ValueError(f"NCBI returned {record.id} for {contig}")
    return record


def predicted_orfs(record, finder):
    calls = finder.find_genes(bytes(record.seq))
    for order, gene in enumerate(sorted(calls, key=lambda g: (g.begin, g.end)), 1):
        protein_id = f"{record.id}_{order}"
        yield protein_id, gene


@dataclass(frozen=True)
class CDS:
    start: int
    end: int
    strand: str
    protein: str
    tag: str
    product: str = ""


def ordered(features, contig, length):
    genes = sorted(features, key=lambda feature: (feature.start, feature.end))
    for gene in genes:
        if not (1 <= gene.start <= gene.end <= length) or gene.strand not in ("+", "-"):
            raise ValueError(f"{contig}: invalid CDS location or strand {gene}")
        if not gene.protein or any(c in gene.protein + gene.tag + contig for c in "\t\n\r"):
            raise ValueError(f"{contig}: invalid TSV identifier {gene}")
    return genes


def annotated_cds(record):
    for feature in record.features:
        if feature.type != "CDS" or not feature.qualifiers.get("protein_id"):
            continue
        loc = feature.location
        if loc is None or loc.strand not in (1, -1) or any(p.ref for p in loc.parts):
            raise ValueError(f"{record.id}: unsupported CDS location {loc}")
        yield CDS(int(loc.start) + 1, int(loc.end), "+" if loc.strand == 1 else "-",
                  feature.qualifiers["protein_id"][0], feature.qualifiers.get("locus_tag", [""])[0],
                  feature.qualifiers.get("product", [""])[0])


def predict_records(records):
    finder = orf_finder()
    contigs, peptides = {}, {}
    for record in records:
        genes = []
        for pid, g in predicted_orfs(record, finder):
            peptides[pid] = g.translate().rstrip("*")
            genes.append(CDS(g.begin, g.end, "+" if g.strand == 1 else "-", pid, pid))
        contigs[record.id] = ordered(genes, record.id, len(record))
        print(f"{record.id}: {len(genes)} predicted CDSs", file=sys.stderr)
    if not peptides:
        raise ValueError("Pyrodigal predicted no ORFs")
    return contigs, peptides


@dataclass
class GeneSet:
    contigs: dict
    peptides: dict
    origin: str
    assembly: str = ""


def record_genes(record, origin):
    """Keep published CDS translations. Never re-call an annotated gene individually."""
    assemblies = {x.partition(":")[2] for x in record.dbxrefs if x.startswith("Assembly:")}
    if len(assemblies) > 1:
        raise ValueError(f"{record.id}: multiple assembly identifiers {sorted(assemblies)}")
    assembly = next(iter(assemblies), "")
    genes = ordered(annotated_cds(record), record.id, len(record))
    if not genes:
        print(f"{record.id}: no CDSs with protein IDs, running Pyrodigal", file=sys.stderr)
        return GeneSet(*predict_records([record]), origin + " Pyrodigal", assembly)
    peptides = {}
    for feature in record.features:
        q = feature.qualifiers
        if feature.type != "CDS" or not q.get("protein_id"):
            continue
        pid = q["protein_id"][0]
        if not q.get("translation") or not q["translation"][0]:
            raise ValueError(f"{record.id}: missing annotated translation for {pid}")
        seq = q["translation"][0]
        if peptides.setdefault(pid, seq) != seq:
            raise ValueError(f"{record.id}: conflicting translations for {pid}")
    print(f"{record.id}: reusing {len(genes)} annotated CDSs, "
          f"{len(peptides)} distinct native protein IDs", file=sys.stderr)
    return GeneSet({record.id: genes}, peptides, origin + " CDS", assembly)


def saved_genes(table, fasta):
    """Reuse order and native identifiers, ignoring all previous family and island calls."""
    contigs, assemblies, proteins = {}, set(), {}
    with open(table, encoding="utf-8-sig", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        required = {"contig_id", "gene_order", "protein_id", "locus_tag", "assembly",
                    "start", "end", "strand", "product"}
        if not required.issubset(rows.fieldnames or ()):
            raise ValueError(f"{table}: missing columns {sorted(required - set(rows.fieldnames or ()))}")
        for r in rows:
            contig = r["contig_id"]
            if not contig or None in r or None in r.values():
                raise ValueError(f"{table}:{rows.line_num}: malformed gene row")
            genes = contigs.setdefault(contig, [])
            if int(r["gene_order"]) != len(genes) + 1:
                raise ValueError(f"{contig}: expected consecutive gene order from 1")
            assemblies.add(r["assembly"])
            genes.append(CDS(int(r["start"]), int(r["end"]), r["strand"],
                             r["protein_id"], r["locus_tag"], r["product"]))
    if len(assemblies) != 1 or any(c in next(iter(assemblies)) for c in "\t\r\n"):
        raise ValueError(f"{table}: expected genes from a single assembly")
    for contig, genes in contigs.items():
        if genes != ordered(genes, contig, max(g.end for g in genes)):
            raise ValueError(f"{contig}: gene order disagrees with coordinates")
    with open(fasta, encoding="utf-8") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            if not record.seq or record.id in proteins:
                raise ValueError(f"{fasta}: empty or duplicate protein {record.id}")
            proteins[record.id] = str(record.seq)
    expected = {g.protein for genes in contigs.values() for g in genes}
    if expected != proteins.keys():
        raise ValueError(f"{fasta}: protein ID mismatch, missing {len(expected - proteins.keys())}, "
                         f"extra {len(proteins.keys() - expected)}")
    return GeneSet(contigs, proteins, f"saved {table}", assemblies.pop())


def arcog_id(value):
    if not re.fullmatch(r"arCOG[0-9]{5}", value.strip()):
        raise ValueError(f"Expected arCOG followed by five digits, got {value.strip()!r}")
    return value.strip()


def read_families(path):
    values = set()
    with open(path, encoding="utf-8-sig") as f:
        for n, line in enumerate(f, 1):
            if line.strip() and not line.lstrip().startswith("#"):
                try:
                    values.add(arcog_id(line))
                except ValueError as error:
                    raise ValueError(f"{path}:{n}: {error}") from error
    if not values:
        raise ValueError(f"No families listed in {path}")
    return values


def gene_row(assembly, contig, genes, matches, index, offset=0):
    g = genes[index]
    order = str(index + 1 + offset)
    locus = f"{contig}_{order}|{g.tag}"
    return (locus, f"{g.start}..{g.end}", g.strand, assembly, contig,
            order, g.protein, "+" if index in matches else "")


def island_indices(length, low, high):
    """Descending inclusive indices, with high < low for origin-crossing runs."""
    if high < low:
        return chain(range(high, -1, -1), range(length - 1, low - 1, -1))
    return range(high, low - 1, -1)


def write_island(out, assembly, contig, genes, matches, low, high, offset=0):
    """Emit one inclusive interval and a trailer naming its lowest-order seed."""
    closing_locus, lowest, count = None, len(genes), 0
    for index in island_indices(len(genes), low, high):
        row = gene_row(assembly, contig, genes, matches, index, offset)
        out.write("\t".join(row) + "\n")
        count += 1
        if index in matches and index < lowest:
            closing_locus = row[0]
            lowest = index
    if closing_locus is None:
        raise ValueError(f"{contig}: island lacks a seed")
    trailer = ("===", closing_locus, str(count), assembly, contig, "", "", "")
    out.write("\t".join(trailer) + "\n")


def defense_blocks(length, boundaries, seeds, circular=False):
    """For a circle, start after one boundary and traverse exactly one lap."""
    if not length:
        return
    offset = (min(boundaries) + 1) % length if circular and boundaries else 0
    low = 0
    block_seeds = set()
    for step in range(length + 1):
        i = (step + offset) % length
        if step == length or i in boundaries:
            if block_seeds:
                partial = not boundaries if circular else low == 0 or step == length
                yield (low + offset) % length, (i - 1) % length, block_seeds, partial
            low, block_seeds = step + 1, set()
        elif i in seeds:
            block_seeds.add(i)


HEADER = ("Locus ID", "coordinates", "strand", "Genome accession", "Nucleotide accession",
          "gene order on the contig/chromosome", "protein ID/accession",
          '"+" - original input protein (seed gene)')


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def run(command, data):
    result = subprocess.run(command, input=data, capture_output=True)
    warning = result.stderr.decode(errors="replace").strip()
    if result.returncode:
        raise RuntimeError(f"{command[0]} exited {result.returncode}: {warning}")
    return result.stdout.decode("ascii"), warning


def lookup_db(c, database, records):
    """Require indexed identifiers, retaining an explicit list of absent accessions."""
    args = [c["blastdbcmd"], "-db", database, "-dbtype", "prot",
            "-entry_batch", "-", "-outfmt", "%a\t%s"]
    result = subprocess.run(args, input=("\n".join(records) + "\n").encode(), capture_output=True)
    found, missing = set(), set()
    for line in result.stdout.decode("ascii").splitlines():
        pid, seq = line.split("\t")
        if pid not in records or seq != records[pid]:
            raise ValueError(f"Reference sequence or ID mismatch: {pid}")
        found.add(pid)
    for line in result.stderr.decode(errors="replace").splitlines():
        match = re.fullmatch(r"Error: \[blastdbcmd\] Skipped (\S+)", line)
        if not match or match[1] not in records:
            raise ValueError(f"Database query failed: {line}")
        missing.add(match[1])
    if result.returncode != int(bool(missing)) or missing != records.keys() - found:
        raise ValueError("Could not verify all reference accessions")
    return missing


def check_db(c, out):
    records = {r.id: str(r.seq).rstrip("*") for r in SeqIO.parse(c["fasta"], "fasta")}
    if not records:
        raise ValueError("No proteins in the input")
    prefix = c["database"]
    if any(x.isspace() for x in prefix):
        raise ValueError("BLAST database prefixes must not contain whitespace")
    args = [c["blastdbcmd"], "-db", prefix, "-dbtype", "prot", "-info"]
    c["database_info"] = run(args, b"")[0]
    missing = lookup_db(c, prefix, records)
    if missing and not c["add_input_proteins"]:
        raise ValueError(f"{len(missing)} proteins absent from the database including "
                         f"{sorted(missing)[:3]}. For fresh searches use --add-input-proteins.")
    if missing:
        extra = out / "additional"
        if any(x.isspace() for x in str(extra)):
            raise ValueError("Choose an output path without whitespace for the additional index")
        fasta = out / "additional.faa"
        with fasta.open("x") as handle:
            for pid, seq in records.items():
                if pid in missing:
                    handle.write(f">{pid}\n{seq}\n")
        subprocess.run([c["makeblastdb"], "-in", str(fasta), "-dbtype", "prot",
                        "-parse_seqids", "-out", str(extra)], check=True)
        c["database"] = f"{prefix} {extra}"
        if lookup_db(c, c["database"], records):
            raise ValueError("Failed to verify full database plus additional proteins")
    print(f"Verified {len(records)} input proteins, including {len(missing)} added to the search")
    return records


def bare_id(raw):
    fields = raw.strip("|").split("|")
    return fields[-1] if len(fields) > 1 else raw


def saved_paths(c, families, records):
    """Import every profile's candidate paths, keeping raw ID spelling through competition."""
    folder = Path(c["profile_paths"])
    targets = {key.encode("ascii") for key in records}
    rows = io.StringIO()
    signature = {"source": "paths", "settings": c,
                 "fasta_sha256": sha256(Path(c["fasta"]).read_bytes()),
                 "list_sha256": sha256(Path(c["list"]).read_bytes())}
    with open(c["checkpoint"], "x", encoding="utf-8") as log:
        print(json.dumps(signature), file=log)
        for i, family in enumerate(families, 1):
            source = folder / (family + ".p.tab")
            raw = source.read_bytes()
            selected = []
            for line in raw.splitlines():
                fields = line.split(b"\t")
                if len(fields) != 11 or fields[9] != family.encode("ascii"):
                    raise ValueError(f"{source}: malformed path or unexpected family")
                pid = fields[8].strip(b"|").split(b"|")[-1]
                if pid in targets:
                    if int(fields[6]) != len(records[pid.decode("ascii")]):
                        raise ValueError(f"{source}: invalid length for {pid!r}")
                    selected.append(line.decode("ascii") + "\n")
            data = "".join(selected)
            rows.write(data)
            print(json.dumps([family, sha256(raw), sha256(data.encode()), data]), file=log)
            if i % 1000 == 0:
                print(f"Read {i}/{len(families)} profile tables", flush=True)
    return rows.getvalue()


def resolve_paths(c, paths):
    """Resolve competition per original subject key, then normalize output accessions."""
    candidates = defaultdict(list)
    for line in paths.splitlines():
        score, code, p, q, np, nq, sl, ql, pid, family, e = line.split("\t")
        if int(code) > c["mcod"] or float(e) > c["evalue"] * (300 / int(ql))**c["q300"]:
            continue
        pieces = []
        for spans_text, size, aligned in ((q, ql, nq), (p, sl, np)):
            parts = [tuple(map(int, part.split("-"))) for part in spans_text.split("=")]
            if width(parts) != int(aligned) or not all(1 <= a <= b <= int(size) for a, b in parts):
                raise ValueError(f"Invalid path for {pid} and {family}")
            pieces.append(parts)
        if len(pieces[0]) != len(pieces[1]):
            raise ValueError(f"Unpaired path segments for {pid} and {family}")
        candidates[pid].append(Domain(family, pid, int(ql), int(sl), float(score),
                                      float(e), int(code), *pieces))
    result = io.StringIO()
    for pid in sorted(candidates):
        for domain in choose_domains(c, candidates[pid]):
            domain.protein = bare_id(pid)
            result.write(domain.as_line())
    return result.getvalue()


def search(c, family, path, targets):
    start = time.monotonic()
    raw = path.read_bytes()
    if not raw.startswith(b">"):
        raise ValueError("Expected FASTA alignment")
    rows = [b"".join(record.splitlines()[1:]) for record in raw.split(b">")[1:]]
    if len({len(row) for row in rows}) != 1:
        raise ValueError("Ragged alignment")
    consensus = re.sub(rb"[^ARNDCQEGHILKMFPSTWYVBZX]", b"", rows[0], flags=re.I)
    if not consensus:
        raise ValueError("Empty consensus")
    # Merge hits from the ungapped consensus and the profile excluding the master.
    limit = c["evalue"] * 10**c["prun"] * (300 / len(consensus))**c["q300"]
    options = [c["psiblast"], "-db", c["database"], "-dbsize", str(c["dbsize"]),
               "-evalue", str(limit * 10), "-seg", c["seg"], "-comp_based_stats", c["composition"],
               "-max_target_seqs", str(2 * c["maxb"]), "-num_threads", "1",
               "-outfmt", "7 qseqid saccver qlen slen qstart qend sstart send evalue bitscore"]
    searches = [(["-query", "-"], b">query\n" + consensus + b"\n")]
    if len(rows) > 2:
        msa = b"".join(b">seq%d\n%s\n" % (i, row) for i, row in enumerate(rows))
        searches.append((["-in_msa", "-", "-ignore_msa_master", "-threshold", str(c["threshold"])], msa))
    lines, warnings = [], []
    for args, sequence in searches:
        text, warning = run(options + args, sequence)
        if warning:
            warnings.append(warning)
        if "# BLAST processed 1 queries" not in text:
            raise ValueError(f"Missing PSI-BLAST completion marker: {text[-200:]}")
        for line in text.splitlines():
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) != 10 or int(fields[2]) != len(consensus):
                raise ValueError(f"Inconsistent query length or fields: {line}")
            # Limit the report only after BLAST ranked the entire population.
            if fields[1] in targets and float(fields[8]) <= limit:
                lines.append(family + "\t" + "\t".join(fields[1:]) + "\n")
    return sha256(raw), "".join(lines), warnings, time.monotonic() - start


def collect(c, families, directory, targets):
    paths = {f: directory / (f + ".FASTA") for f in families}
    if not all(p.is_file() for p in paths.values()):
        raise ValueError("Missing FASTA profile")
    signature = {"settings": c, "fasta_sha256": sha256(Path(c["fasta"]).read_bytes()),
                 "list_sha256": sha256(Path(c["list"]).read_bytes()),
                 "executable_sha256": sha256(Path(c["psiblast"]).read_bytes())}
    done, failed, messages = {}, [], set()
    with open(c["checkpoint"], "x", encoding="utf-8") as out:
        print(json.dumps(signature), file=out, flush=True)
        with ThreadPoolExecutor(max_workers=c["workers"]) as pool:
            jobs = {pool.submit(search, c, f, paths[f], targets): f for f in families}
            try:
                for future in as_completed(jobs):
                    name = jobs[future]
                    try:
                        digest, data, warnings, seconds = future.result()
                    except (ValueError, RuntimeError, OSError) as exc:
                        print(f"FAILED {name}: {exc}", file=sys.stderr, flush=True)
                        failed.append(name)
                        if len(failed) == c["workers"]:
                            raise RuntimeError("Repeated errors, stopping for diagnosis") from exc
                        continue
                    for message in warnings:
                        if message not in messages:
                            print(name, message, file=sys.stderr)
                            messages.add(message)
                    print(json.dumps([name, digest, data]), file=out, flush=True)
                    done[name] = data
                    print(f"{len(done)}/{len(families)} {name} {data.count(chr(10))} HSPs {seconds:.2f}s",
                          flush=True)
            finally:
                for future in jobs:
                    future.cancel()
    if failed:
        raise RuntimeError(f"Unfinished families: {failed}")
    return "".join(done[name] for name in families)


@dataclass
class Segment:
    """One HSP with inclusive profile and subject coordinates."""
    qb: int
    qe: int
    sb: int
    se: int
    score: float
    e: float

    @property
    def length(self):
        return min(self.qe - self.qb, self.se - self.sb) + 1


@dataclass
class Domain:
    family: str
    protein: str
    qlen: int
    slen: int
    score: float
    e: float
    code: int
    query: list
    subject: list

    def as_line(self):
        return "\t".join((f"{self.score:.1f}", str(self.code), spans(self.subject),
                          spans(self.query), str(width(self.subject)), str(width(self.query)),
                          str(self.slen), str(self.qlen), self.protein, self.family,
                          f"{self.e:.2e}")) + "\n"


def width(path):
    return sum(end - start + 1 for start, end in path)


def spans(path):
    return "=".join(f"{start}-{end}" for start, end in path)


def overlap(a, b, x, y):
    return max(0, min(b, y) - max(a, x) + 1)


def exceeds(a, b, x, y, fraction):
    return overlap(a, b, x, y) / (min(b - a, y - x) + 1) > fraction


def compatible(a, b, cutoff):
    return ((a.qb - b.qb) * (a.sb - b.sb) > 0
            and not exceeds(a.qb, a.qe, b.qb, b.qe, cutoff)
            and not exceeds(a.sb, a.se, b.sb, b.se, cutoff))


def trim_segments(chain, max_gap):
    # Preserve the original score density through successive pairwise trims.
    density = [float(f"{s.score / s.length:.15g}") for s in chain]
    for i, (left, right) in enumerate(zip(chain, chain[1:])):
        n = max(left.qe - right.qb, left.se - right.sb) + 1
        if n <= 0:
            continue
        share = int(n * (density[i] / (density[i] + density[i + 1])) + 0.5)
        before = left.length, right.length
        left.qe -= n - share
        left.se -= n - share
        right.qb += share
        right.sb += share
        for s, length in zip((left, right), before):
            s.score = float(f"{s.score * s.length / length:.1f}")
    if any(max(b.qb - a.qe, b.sb - a.se) > max_gap for a, b in zip(chain, chain[1:])):
        return [max(chain, key=lambda x: x.score)]
    return chain


def incomplete(path, size, window, coverage):
    gaps = [path[0][0] - 1, size - path[-1][1]]
    gaps.extend(y[0] - x[1] - 1 for x, y in zip(path, path[1:]))
    return width(path) / size < coverage or max(gaps) > window


def make_paths(c, key, hsps):
    """Build separate paths for collinear HSPs and for repeats on the same protein."""
    family, pid, qlen, slen = key
    remaining = sorted(hsps, key=lambda x: -x.score)
    window = min(c["mind"], min(qlen, slen) / 2)
    while remaining:
        chosen, other = [], []
        for h in remaining:
            if all(compatible(h, k, c["othr"]) for k in chosen):
                chosen.append(h)
            else:
                other.append(h)
        chain = trim_segments(sorted(chosen, key=lambda x: x.qb), c["lgap"])
        q = [(s.qb, s.qe) for s in chain]
        p = [(s.sb, s.se) for s in chain]
        code = 2 * incomplete(q, qlen, window, c["cthr"]) + incomplete(p, slen, window, c["cthr"])
        if family == pid:
            code = -1
        # Match the precision at the original tabular handoff before ranking.
        score = float(f"{sum(s.score for s in chain):.1f}")
        evalue = float(f"{min(s.e for s in chain):.2e}")
        yield Domain(family, pid, qlen, slen, score, evalue, code, q, p)
        remaining = [s for s in other if not any(exceeds(s.sb, s.se, a, b, c["othr"]) for a, b in p)]


def expanded(d):
    """Project unmatched profile ends and internal gaps onto the protein once."""
    p = [list(span) for span in d.subject]
    q = d.query
    p[0][0] -= min(q[0][0] - 1, p[0][0] - 1)
    p[-1][1] += min(d.qlen - q[-1][1], d.slen - p[-1][1])
    for i in range(1, len(q)):
        gap = min(q[i][0] - q[i-1][1], p[i][0] - p[i-1][1]) - 1
        if gap > 0:
            left = q[i-1][1] - q[i-1][0] + 1
            right = q[i][1] - q[i][0] + 1
            share = int(gap * left / (left + right) + 0.5)
            p[i-1][1] += share
            p[i][0] -= gap - share
    return p


def path_overlap(a, b):
    return sum(overlap(*x, *y) for x in a.subject for y in b.subject)


def reconcile(domains, window, expand):
    """Balance each neighboring pair by bits per aligned residue."""
    length = domains[0].slen
    pieces, density = [], []
    for i, d in enumerate(domains):
        density.append(d.score / min(width(d.subject), width(d.query)))
        proposed = expanded(d) if expand and d.code <= 1 else d.subject
        for (start, _), (a, b) in zip(d.subject, proposed):
            pieces.append([start, i, a, b])
    pieces.sort(key=lambda x: x[0])
    if pieces[0][2] <= window:
        pieces[0][2] = 1
    for left, right in zip(pieces, pieces[1:]):
        gap = right[2] - left[3] - 1
        ld, rd = density[left[1]], density[right[1]]
        if 0 < gap <= window:
            n = int(gap * ld / (ld + rd) + 0.5)
            left[3] += n
            right[2] -= gap - n
        elif gap < 0:
            shared = overlap(*left[2:], *right[2:])
            lhalf = 2 * shared >= left[3] - left[2] + 1
            rhalf = 2 * shared >= right[3] - right[2] + 1
            if lhalf != rhalf:
                if lhalf:
                    ld = 0
                else:
                    rd = 0
            n = int(-gap * rd / (ld + rd) + 0.5)
            left[3] -= n
            right[2] += -gap - n
    if length - pieces[-1][3] <= window:
        pieces[-1][3] = length
    for d in domains:
        d.subject = []
    for _, i, a, b in pieces:
        if b < a:
            continue
        path = domains[i].subject
        if path and a <= path[-1][1] + 1:
            a = path.pop()[0]
        path.append((a, b))
    domains[:] = sorted((d for d in domains if d.subject), key=lambda d: d.subject[0][0])


def choose_domains(c, candidates):
    selected = []
    for d in sorted(candidates, key=lambda x: (-x.score, x.code, -width(x.subject))):
        if all(path_overlap(d, h) / min(width(d.subject), width(h.subject)) <= c["pthr"]
               for h in selected):
            selected.append(d)
    selected.sort(key=lambda x: x.subject[0][0])
    window = min(c["mind"], selected[0].slen / 2)
    seen = set()
    while selected:
        state = tuple((d.family, tuple(d.subject)) for d in selected)
        if state in seen:
            raise ValueError(f"Domain reconciliation failed to converge for {selected[0].protein}")
        reconcile(selected, window, not seen)
        seen.add(state)
        if not any(path_overlap(x, y) for x, y in zip(selected, selected[1:])):
            break
    return selected


def parse_hits(c, hits):
    grouped = defaultdict(list)
    initial = c["evalue"] * 10**c["prun"]
    for line in hits.splitlines():
        family, pid, ql, sl, qb, qe, sb, se, ev, bits = line.split("\t")
        qlen, slen = int(ql), int(sl)
        if float(bits) <= 0 or qlen <= 0 or float(ev) > initial * (300 / qlen)**c["q300"]:
            continue
        h = Segment(int(qb), int(qe), int(sb), int(se), float(bits), max(float(ev), 1e-200))
        if not (1 <= h.qb <= h.qe <= qlen and 1 <= h.sb <= h.se <= slen):
            raise ValueError(f"Invalid alignment for {family} and {pid}")
        grouped[family, pid, qlen, slen].append(h)
    paths = io.StringIO()
    for key in sorted(grouped):
        for d in make_paths(c, key, grouped[key]):
            paths.write(d.as_line())
    return paths.getvalue(), resolve_paths(c, paths.getvalue())


def combine(c, text, resolved, proteins):
    records = []
    for line in resolved.splitlines():
        score, code, pspan, qspan, plen, qlen, length, width, pid, family, evalue = line.split("\t")
        if pid not in proteins or len(proteins[pid]) != int(length):
            raise ValueError(f"Unexpected protein or length {pid}")
        ev = f"{float(evalue):.3f}" if float(evalue) >= 0.001 else re.sub(r"\.([0-9][1-9]*)0+e", r".\1e", evalue)
        records.append(["", "", pid, length, pspan, plen, family, "", code, score, ev, width, qspan, ""])
    with open(c["paths"], "x") as out:
        out.write(text)
    with open(c["csv"], "x", newline="") as out:
        csv.writer(out, lineterminator="\n").writerows(records)
    print(f"Completed {len(records)} assignments for {len({r[2] for r in records})} proteins")


def finder_ids(path, loci):
    """Use distinct gene IDs, even for loci assigned to more than one system."""
    result = set()
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not {"hit_id", "replicon", "hit_seq_len"} <= set(reader.fieldnames or ()):
            raise ValueError(f"{path}: expected DefenseFinder genes TSV")
        for row in reader:
            key = row["hit_id"]
            if key not in loci or loci[key][:2] != (row["replicon"], int(row["hit_seq_len"])):
                raise ValueError(f"{path}:{reader.line_num}: unknown locus, replicon or length: {key}")
            result.add(key)
    return result


def classify(data, first, finder, defense, house, circular):
    """Assign each locus independently, even if a protein accession is repeated."""
    result, calls = io.StringIO(), io.StringIO()
    result.write("\t".join(HEADER) + "\n")
    writer = csv.writer(calls, delimiter="\t", lineterminator="\n")
    writer.writerow(["contig_id", "gene_order", "protein_id", "start", "end", "strand",
                     "assembly", "locus_tag", "product", "first_arCOG", "defensefinder",
                     "seed", "excluded_negative", "island", "partial", "gene_source", "topology_used"])
    for contig, genes in data.contigs.items():
        boundaries, positives, membership = set(), set(), {}
        for i, gene in enumerate(genes):
            family = first.get(gene.protein)
            if f"{contig}_{i+1}" in finder:
                positives.add(i)
            elif family in house:
                boundaries.add(i)
            elif family in defense:
                positives.add(i)
        blocks = list(defense_blocks(len(genes), boundaries, positives, circular))
        for lo, hi, seeds, partial in reversed(blocks):
            write_island(result, data.assembly, contig, genes, seeds, lo, hi)
            anchor = gene_row(data.assembly, contig, genes, seeds, min(seeds))[0]
            for i in island_indices(len(genes), lo, hi):
                membership[i] = (anchor, "+" if partial else "")
        for i, g in enumerate(genes):
            writer.writerow([contig, i+1, g.protein, g.start, g.end, g.strand, data.assembly,
                             g.tag, g.product, first.get(g.protein, ""),
                             "+" if f"{contig}_{i+1}" in finder else "",
                             "+" if i in positives else "", "+" if i in boundaries else "",
                             *membership.get(i, ("", "")), data.origin,
                             "circular" if circular else "linear"])
        print(f"{contig}: {len(blocks)} islands, {len(positives)} seeds, {len(boundaries)} boundaries")
    return calls.getvalue(), result.getvalue()


def first_domains(path, peptides):
    # The domain table is sorted by protein, then position. Retain its first call.
    first = {}
    with open(path, newline="") as f:
        for n, row in enumerate(csv.reader(f), 1):
            if (len(row) != 14 or row[2] not in peptides
                    or int(row[3]) != len(peptides[row[2]].rstrip("*"))):
                raise ValueError(f"{path}:{n}: invalid protein or length")
            first.setdefault(row[2], arcog_id(row[6]))
    return first


def configuration(path, out):
    c = json.loads(path.read_text())
    manifest = (path.parent / c["model_config"]).resolve()
    models = json.loads(manifest.read_text())
    for key in ("alignment_zip", "list", "defense_list", "housekeeping_list", "defensefinder_models"):
        model = (manifest.parent / models[key]).resolve()
        if not model.is_relative_to(manifest.parent) or not model.exists():
            raise ValueError(f"Missing or nonlocal model input: {model}")
        c[key] = str(model)
    for key in ("makeblastdb", "blastdbcmd", "psiblast", "defensefinder"):
        if not Path(c[key]).is_absolute() or not os.access(c[key], os.X_OK):
            raise ValueError(f"Expected an absolute executable for {key}")
    for k in ("workers", "defensefinder_workers", "dbsize", "maxb", "threshold", "mind", "lgap"):
        if not isinstance(c[k], int) or c[k] <= 0:
            raise ValueError(f"Expected positive integer {k}")
    for k in ("othr", "pthr", "cthr", "defensefinder_coverage"):
        if not 0 <= c[k] <= 1:
            raise ValueError(f"Expected fraction {k}")
    if c["mode"] != 0 or c["evalue"] <= 0 or not c["defensefinder_path"]:
        raise ValueError("Expected mode 0, positive evalue and a DefenseFinder PATH")
    for k in ("seg", "composition", "q300", "prun", "mcod"):
        if k not in c:
            raise ValueError(f"Missing setting {k}")
    for k, name in (("fasta", "proteins.faa"), ("csv", "ArchProt.csv"),
                    ("paths", "paths.tsv"), ("checkpoint", "profiles.jsonl")):
        c[k] = str(out / name)
    return c


def input_data(args, out):
    if args.gene_table:
        return saved_genes(args.gene_table, args.protein_fasta)
    if args.nucleotide:
        record = genbank_record(args.nucleotide)
        with (out / "nucleotide.fna").open("x") as handle:
            SeqIO.write(record, handle, "fasta")
        return record_genes(record, record.id)
    return GeneSet(*predict_records(dna_records(args.fasta)), f"Pyrodigal {args.fasta}")


def prepare(c, data, out):
    with Path(c["fasta"]).open("x") as f:
        for pid, seq in data.peptides.items():
            f.write(f">{pid}\n{seq.rstrip('*')}\n")
    loci = {}
    with (out / "ordered.faa").open("x") as f:
        for contig, genes in data.contigs.items():
            for i, g in enumerate(genes, 1):
                name = f"{contig}_{i}"
                seq = data.peptides[g.protein].rstrip("*")
                loci[name] = (contig, len(seq))
                f.write(f">{name}\n{seq}\n")
    return loci


def run_finder(c, out):
    env = dict(os.environ, TMPDIR=str(out), HOME=str(out), PATH=c["defensefinder_path"],
               PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    command = [c["defensefinder"], "run", "--db-type", "gembase",
               "--models-dir", c["defensefinder_models"], "--workers", str(c["defensefinder_workers"]),
               "--coverage", str(c["defensefinder_coverage"]), "--index-dir", str(out),
               "--out-dir", str(out / "results"), "--skip-model-version-check", str(out / "ordered.faa")]
    log = out / "defensefinder.log"
    print(f"DefenseFinder logs: {log}", flush=True)
    with log.open("x") as handle:
        print(json.dumps(command), file=handle, flush=True)
        subprocess.run(command, env=env, cwd=out, stdout=handle, stderr=subprocess.STDOUT, check=True)
    return out / "results/ordered_defense_finder_genes.tsv"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True, help="New directory with existing parent")
    parser.add_argument("--database", type=Path, required=True, help="Full indexed BLAST protein database prefix")
    parser.add_argument("--add-input-proteins", action="store_true",
                        help="Include absent input proteins in a second volume for fresh searches")
    parser.add_argument("--profile-paths", type=Path, help="Existing full-database FAMILY.p.tab directory")
    parser.add_argument("--finder-genes", type=Path, help="Existing DefenseFinder genes TSV for these loci")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--fasta", type=Path, help="Nucleotide FASTA for Pyrodigal meta mode, code 11")
    source.add_argument("--nucleotide", help="Versioned NCBI nucleotide accession")
    source.add_argument("--gene-table", type=Path, help="Saved ordered gene annotation TSV")
    parser.add_argument("--protein-fasta", type=Path, help="Required for the gene table")
    parser.add_argument("--circular", action="store_true", help="Join blocks across coordinate 1, otherwise linear")
    args = parser.parse_args()
    if bool(args.gene_table) != bool(args.protein_fasta):
        parser.error("Use --gene-table and --protein-fasta together")
    out = args.out_dir.resolve()
    c = configuration(args.config.resolve(), out)
    if args.profile_paths and args.add_input_proteins:
        parser.error("--add-input-proteins requires a fresh search")
    c["database"] = str(args.database.resolve())
    c["add_input_proteins"] = args.add_input_proteins
    c["profile_paths"] = str(args.profile_paths.resolve()) if args.profile_paths else None
    families = Path(c["list"]).read_text().split()
    if not families or len(set(families)) != len(families) or any(arcog_id(x) != x for x in families):
        raise ValueError("Expected a nonempty list of unique arCOGs")
    defense = read_families(c["defense_list"])
    house = read_families(c["housekeeping_list"])
    out.mkdir()
    data = input_data(args, out)
    loci = prepare(c, data, out)
    proteins = check_db(c, out)
    with (out / "settings.json").open("x") as f:
        json.dump({"options": vars(args), "settings": c}, f, default=str, indent=2)
    finder = finder_ids(args.finder_genes or run_finder(c, out), loci)
    if c["profile_paths"]:
        paths = saved_paths(c, families, proteins)
        resolved = resolve_paths(c, paths)
    else:
        with zipfile.ZipFile(c["alignment_zip"]) as z:
            if len(z.namelist()) != len(set(z.namelist())):
                raise ValueError("Duplicate alignment names in ZIP")
            hits = collect(c, families, zipfile.Path(z), frozenset(proteins))
        paths, resolved = parse_hits(c, hits)
    combine(c, paths, resolved, proteins)
    first = first_domains(c["csv"], data.peptides)
    annotations, islands = classify(data, first, finder, defense, house, args.circular)
    for name, text in [("annotations.tsv", annotations), ("islands.tsv", islands)]:
        with (out / name).open("x", newline="") as f:
            f.write(text)
        print(out / name)


if __name__ == "__main__":
    main()
