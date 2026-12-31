"""Build five accession-ordered raw count indexes in one pass over full SRA STAT."""
import argparse
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from build_stat_groups import (Array, FIELDS, PTR, TYPES, buf, cuts, fingerprint,
                               log, save, setup, taxonomy)


class View(ct.Structure):
    _fields_ = [(key, PTR) for key in ("offset", "tax", "count", "total")]


class Block(ct.Structure):
    _fields_ = [("rows", ct.c_int64), ("offset", PTR), ("names", PTR),
                ("invalid", PTR), ("groups", View * 5)]


def native(cfg, out):
    dest = out / f"absolute-{os.getpid()}.so"
    if dest.exists():
        raise FileExistsError(dest)
    subprocess.run([cfg["compiler"], "-std=c++17", "-O3", "-shared", "-fPIC",
                    "-static-libstdc++", "-static-libgcc", str(Path(__file__).with_name("stat_absolute.cpp")),
                    "-o", str(dest)], env={**os.environ, "TMPDIR": str(out)}, check=True)
    lib = ct.CDLL(str(dest))
    lib.failure.restype = ct.c_char_p
    lib.create.argtypes = [PTR, ct.c_int, PTR]
    lib.create.restype = PTR
    lib.feed.argtypes = [PTR, PTR, ct.c_int64, ct.POINTER(Block)]
    lib.release.argtypes = [PTR, PTR]
    lib.release.restype = None
    return lib


def copied(ptr, n, dtype):
    if not n:
        return np.empty(0, dtype=dtype)
    return np.frombuffer(ct.string_at(ptr, n * np.dtype(dtype).itemsize), dtype=dtype)


def unpack(block):
    n = block.rows
    offsets = copied(block.offset, n + 1, "i4")
    acc = pa.Array.from_buffers(pa.string(), n, [
        None, pa.py_buffer(offsets), pa.py_buffer(ct.string_at(block.names, int(offsets[-1])))])
    invalid = copied(block.invalid, n, "u1").astype(bool)
    for group in block.groups:
        pos = copied(group.offset, n + 1, "i4")
        size = int(pos[-1])
        idx = pa.array(pos)
        total = copied(group.total, n, "i8")
        status = pa.array(np.where(invalid, 2, (total == 0).astype(np.int8)).astype(np.int8))
        yield pa.table({
            "acc": acc,
            "tax_id": pa.ListArray.from_arrays(idx, pa.array(copied(group.tax, size, "i4"))),
            "self_count": pa.ListArray.from_arrays(idx, pa.array(copied(group.count, size, "i8"))),
            "retained_sum": pa.array(total),
            "status": pc.take(pa.array(["ok", "zero_self_count", "conflicting_or_invalid"]), status),
        })


def digest(table):
    # Digest the logical data buffers, independent of Parquet encoding.
    h = hashlib.sha256()
    for col in table.columns:
        a = col.chunk(0)
        if col.num_chunks != 1 or a.offset or a.null_count:
            raise ValueError("invalid column")
        if pa.types.is_list(a.type):
            if a.values.null_count:
                raise ValueError("null vector element")
            buffers = [a.buffers()[1], a.values.buffers()[1]]
        else:
            buffers = a.buffers()[1:]
        for b in buffers:
            if b is not None and b.size:
                h.update(b)
    return h.digest()


def check_table(t, limit, previous):
    acc, tax, count, total, status = (c.chunk(0) for c in t.columns)
    if (previous and previous >= acc[0].as_py()) or pc.any(pc.less_equal(acc[1:], acc[:-1])).as_py():
        raise ValueError("unsorted run accessions")
    offsets = tax.offsets.to_numpy()
    sizes = np.diff(offsets)
    if not np.array_equal(offsets, count.offsets.to_numpy()) or np.any(sizes > limit):
        raise ValueError("bad vector dimensions")
    ids, counts = tax.values.to_numpy(), count.values.to_numpy()
    ok = pc.equal(status, "ok").to_numpy(zero_copy_only=False)
    if not np.array_equal(sizes > 0, ok) or np.any(ids <= 0) or np.any(counts <= 0):
        raise ValueError("invalid counts or status")
    expected = np.zeros(len(t), dtype=np.int64)
    expected[ok] = np.add.reduceat(counts, offsets[:-1][ok])
    if not np.array_equal(expected, total.to_numpy()):
        raise ValueError("retained sum mismatch")
    if len(counts):
        errors = ((counts[1:] > counts[:-1]) |
                  ((counts[1:] == counts[:-1]) & (ids[1:] <= ids[:-1])))
        errors[offsets[:-1][ok][1:] - 1] = False
        if np.any(errors):
            raise ValueError("count or tie order")
    bad = pc.sum(pc.cast(pc.equal(status, "conflicting_or_invalid"), pa.int64())).as_py()
    return acc[-1].as_py(), np.array([len(t), int(ok.sum()), bad, len(ids)], dtype=np.int64)


def build(cfg):
    out = setup(cfg)
    if not 1 <= cfg["global_limit"] <= 100:
        raise ValueError("global_limit")
    specs = [dict(name="Global", limit=cfg["global_limit"])] + cfg["groups"]
    limits = np.array([s["limit"] for s in specs], dtype="i4")
    folders = [out / f"{s['name'].lower()}_top{s['limit']}" for s in specs]
    if any(f.exists() for f in folders) or (out / "complete.json").exists():
        raise FileExistsError("use a fresh output directory")
    src, tax = Path(cfg["source"]), Path(cfg["taxonomy"])
    inputs = [src, tax / "nodes.dmp", tax / "merged.dmp"]
    before = fingerprint(inputs)
    start = time.monotonic()
    lib = native(cfg, out)
    lineage = taxonomy(tax, [s["root"] for s in cfg["groups"]])
    meta = pq.read_metadata(src)
    edges = cuts(meta, cfg["workers"])
    for folder in folders:
        folder.mkdir()
    log("source", meta.num_rows, "edges", edges, "limits", limits.tolist())

    def worker(i):
        w = lib.create(lineage.ctypes.data, len(lineage), limits.ctypes.data)
        if not w:
            raise RuntimeError(lib.failure())
        rows = runs = batches = pending = 0
        block = Block()
        stats = np.zeros(3, dtype="i8")
        parts = [f / f"part-{i:03d}.parquet" for f in folders]
        chunks = [[] for _ in specs]
        hashes = [[] for _ in specs]
        writers = [None] * len(specs)

        def flush():
            nonlocal pending, runs
            if not pending:
                return
            for j, pieces in enumerate(chunks):
                t = pa.concat_tables(pieces).combine_chunks()
                pieces.clear()
                if writers[j] is None:
                    writers[j] = stack.enter_context(pq.ParquetWriter(
                        parts[j], t.schema, compression=cfg["compression"],
                        compression_level=cfg["compression_level"],
                        use_dictionary=["status", "tax_id.list.element"]))
                hashes[j].append(digest(t))
                writers[j].write_table(t, row_group_size=len(t))
            runs += pending
            pending = 0

        def feed(batch):
            nonlocal pending
            n = 0
            ptr = None
            if batch is not None:
                if batch.schema.names != FIELDS or batch.schema.types != TYPES:
                    raise ValueError(batch.schema)
                n = batch.num_rows
                ptr = (Array * len(FIELDS))(*(buf(col) for col in batch.columns))
            if lib.feed(w, ptr, n, ct.byref(block)):
                raise RuntimeError(lib.failure())
            if block.rows:
                for pieces, t in zip(chunks, unpack(block)):
                    pieces.append(t)
                pending += block.rows
                if pending >= cfg["row_group_size"]:
                    flush()

        try:
            with ExitStack() as stack:
                step = cfg["reader_row_groups"]
                for lo in range(edges[i], edges[i + 1], step):
                    with pq.ParquetFile(src, metadata=meta, pre_buffer=False) as pf:
                        for batch in pf.iter_batches(batch_size=cfg["batch_rows"],
                                row_groups=range(lo, min(lo + step, edges[i + 1])),
                                columns=FIELDS, use_threads=False):
                            feed(batch)
                            rows += batch.num_rows
                            batches += 1
                            if batches == 1 or batches % cfg["log_batches"] == 0:
                                log("extract", i, rows, "rows", runs + pending, "runs")
                feed(None)
                flush()
        finally:
            lib.release(w, stats.ctypes.data)
        log("checking", i, rows, runs)
        counts = np.zeros((5, 4), dtype="i8")
        first = last = None
        for j, path in enumerate(parts):
            prev = None
            with pq.ParquetFile(path, pre_buffer=False) as pf:
                if pf.metadata.num_rows != runs or pf.num_row_groups != len(hashes[j]):
                    raise ValueError("incomplete " + str(path))
                for k, expected in enumerate(hashes[j]):
                    t = pf.read_row_group(k, use_threads=False).combine_chunks()
                    if digest(t) != expected:
                        raise ValueError(f"round trip failed {path} group {k}")
                    if not k:
                        first = t.column("acc")[0].as_py()
                    prev, totals = check_table(t, limits[j], prev)
                    counts[j] += totals
            last = prev
        log("validated", i, runs, counts.tolist())
        return dict(rows=rows, runs=runs, first=first, last=last, counts=counts.tolist(),
                    duplicates=int(stats[0]), outside=int(stats[1]), unknown=int(stats[2]))

    with ThreadPoolExecutor(max_workers=cfg["workers"]) as pool:
        shards = list(pool.map(worker, range(cfg["workers"])))
    if sum(p["rows"] for p in shards) != meta.num_rows or before != fingerprint(inputs):
        raise ValueError("source coverage or identity changed")
    if any(a["last"] >= b["first"] for a, b in zip(shards, shards[1:])):
        raise ValueError("overlapping accession ranges")
    sums = np.sum([p["counts"] for p in shards], axis=0)
    indexes = []
    for spec, folder, (runs, usable, invalid, positive) in zip(specs, folders, sums.tolist()):
        indexes.append(dict(**spec, directory=folder.name, runs=runs, usable=usable,
                            empty=runs-usable-invalid, invalid=invalid, positive_rows=positive,
                            bytes=sum(p.stat().st_size for p in folder.glob("*.parquet"))))
    save(out / "complete.json", dict(config=cfg, inputs=before, source_rows=meta.num_rows,
         indexes=indexes, parts=shards, elapsed_seconds=time.monotonic()-start))
    log("complete", indexes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    build(json.loads(parser.parse_args().config.read_text()))
