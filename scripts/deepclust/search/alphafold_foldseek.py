#!/usr/bin/env python3
"""Prepare AlphaFold Server batch input or search predicted structures with Foldseek."""

import argparse
import json
import re
import secrets
import shlex
import subprocess
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen


def jobs_from_fasta(text):
    records = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            name = line[1:].split()[0] if line[1:].strip() else ""
            if not name or any(record[0] == name for record in records):
                raise ValueError(f"Empty or duplicate FASTA identifier: {name!r}")
            records.append([name, ""])
        elif not records:
            raise ValueError("Sequence before FASTA header")
        else:
            records[-1][1] += line.upper()
    if not records:
        raise ValueError("No FASTA records")
    if len(records) > 100:
        raise ValueError("AlphaFold Server supports at most 100 jobs per JSON file")
    jobs = []
    for name, seq in records:
        if not seq or not re.fullmatch(r"[A-Z]+", seq):
            raise ValueError(f"Invalid protein sequence for {name}")
        jobs.append({"name": name, "modelSeeds": [], "sequences": [
            {"proteinChain": {"sequence": seq, "count": 1}}],
            "dialect": "alphafoldserver", "version": 1})
    return jobs


def rpc(cookie, name, args):
    headers = {"Cookie": cookie}
    with urlopen(Request("https://alphafoldserver.com/", headers=headers), timeout=30) as r:
        html = r.read().decode()
    def field(key):
        m = re.search(r'"' + key + r'":"([^"]+)"', html)
        if not m:
            raise ValueError(f"Missing AlphaFold session field: {key}")
        return m.group(1)
    query = urlencode({"rpcids": name, "source-path": "/", "bl": field("cfb2h"),
                       "f.sid": field("FdrFJe"), "hl": "en", "_reqid": "10000", "rt": "c"})
    body = urlencode({"f.req": json.dumps([[[name, json.dumps(args, separators=(',', ':')),
                                              None, "generic"]]], separators=(',', ':')),
                      "at": field("SNlM0e")}).encode()
    headers.update({"Content-Type": "application/x-www-form-urlencoded;charset=utf-8",
                    "Origin": "https://alphafoldserver.com", "Referer": "https://alphafoldserver.com/",
                    "X-Same-Domain": "1"})
    request = Request("https://alphafoldserver.com/_/AlphaFoldUi/data/batchexecute?" + query,
                      data=body, headers=headers)
    with urlopen(request, timeout=60) as response:
        text = response.read().decode()
    for line in text.splitlines():
        try:
            rows = json.loads(line)
        except ValueError:
            continue
        for row in rows if isinstance(rows, list) else []:
            if isinstance(row, list) and len(row) > 2 and row[1] == name:
                if row[2] is None:
                    raise ValueError(f"AlphaFold RPC {name} returned error {row[5] if len(row)>5 else '?'}")
                return json.loads(row[2])
    raise ValueError(f"No result for AlphaFold RPC {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="command", required=True)
    prepare = subs.add_parser("prepare", help="create batch JSON for manual upload")
    prepare.add_argument("--fasta", type=Path, required=True)
    prepare.add_argument("--output", type=Path, required=True)
    search = subs.add_parser("foldseek", help="search structures from AlphaFold Server")
    search.add_argument("--structures", type=Path, required=True)
    search.add_argument("--database", type=Path, required=True)
    search.add_argument("--foldseek", type=Path, required=True)
    search.add_argument("--output", type=Path, required=True)
    search.add_argument("--work-dir", type=Path, required=True)
    search.add_argument("--threads", type=int, required=True)
    submit = subs.add_parser("submit", help="validate and submit single-chain jobs; no automatic retries")
    submit.add_argument("--fasta", type=Path, required=True)
    submit.add_argument("--session-curl", type=Path, required=True)
    submit.add_argument("--receipts", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "prepare":
        jobs = jobs_from_fasta(args.fasta.read_text())
        with args.output.open("x") as handle:
            json.dump(jobs, handle, indent=2)
            handle.write("\n")
        print(f"Created {args.output}: {len(jobs)} AlphaFold Server jobs")
    elif args.command == "submit":
        jobs = jobs_from_fasta(args.fasta.read_text())
        parts = shlex.split(args.session_curl.read_text().replace("\\\n", " "))
        cookie = parts[parts.index("-b") + 1]
        # Exclusive creation keeps an audit trail even if the server response is lost.
        with args.receipts.open("x") as out:
            for job in jobs:
                name = job["name"]
                seq = job["sequences"][0]["proteinChain"]["sequence"]
                safe_name = re.sub(r"[^A-Za-z0-9 ]", " ", name)
                payload = [[safe_name, [[[None, seq, None, None, None, None, 1, 1]]]],
                           1, [secrets.randbelow(2**31)]]
                cost = rpc(cookie, "Gbje0", payload)
                if (not isinstance(cost, list) or len(cost) < 3 or cost[1] is not None
                        or not isinstance(cost[2], list) or seq not in json.dumps(cost[0])):
                    raise ValueError(f"Cost validation failed for {name}: {cost}")
                out.write(json.dumps({"protein": name, "state": "submitting", "payload": payload}) + "\n")
                out.flush()
                result = rpc(cookie, "kMnDgb", payload)
                out.write(json.dumps({"protein": name, "state": "submitted", "result": result}) + "\n")
                out.flush()
                print(f"Submitted {name}: {result}", flush=True)
    else:
        if args.threads < 1:
            parser.error("--threads must be positive")
        if args.output.exists():
            parser.error("output already exists")
        if not args.structures.exists() or not args.foldseek.is_file():
            parser.error("structures or Foldseek executable does not exist")
        cmd = [str(args.foldseek), "easy-search", str(args.structures),
               str(args.database), str(args.output), str(args.work_dir),
               "--threads", str(args.threads)]
        print("Running:", subprocess.list2cmdline(cmd), flush=True)
        subprocess.run(cmd, check=True)


if __name__ == "__main__":
    main()
