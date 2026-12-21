"""Build sparse, taxon-ordered Parquet indexes of group-specific SRA STAT profiles."""
import argparse
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import resource
import subprocess
import time

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

FIELDS = ["acc", "tax_id", "rank", "name", "self_count", "total_count"]
TYPES = [pa.string(), pa.int32(), pa.string(), pa.string(), pa.int64(), pa.int64()]
RAW = np.dtype([("tax", "u4"), ("ridpos", "u4"), ("count", "i8"), ("fraction", "f8")])
PTR = ct.c_void_p


class Array(ct.Structure):
    _fields_ = [("valid", PTR), ("values", PTR), ("text", PTR), ("offset", ct.c_int64)]


def log(*args):
    print(time.strftime("%Y-%m-%d %H:%M:%S"), *args, flush=True)


def save(path, value):
    with path.open("x") as f:
        json.dump(value, f, indent=2)
        f.write("\n")


def fingerprint(paths):
    return [(str(p), p.stat().st_size, p.stat().st_mtime_ns) for p in paths]


def taxonomy(folder, roots):
    parent = {}
    for name in ["nodes.dmp", "merged.dmp"]:
        with (Path(folder) / name).open("rb") as f:
            for line in f:
                k, v, _ = line.split(b"|", 2)
                parent[int(k)] = int(v)
    groups = np.zeros(max(parent) + 1, np.uint8)
    for i, k in enumerate(roots, 1):
        if k not in parent:
            raise ValueError(f"root {k} missing")
        groups[k] = i
    resolved = bytearray(len(groups))
    for k in roots:
        resolved[k] = 1
    for k in parent:
        p = k
        trail = []
        while not resolved[p]:
            trail.append(p)
            if parent[p] == p:
                break
            if len(trail) > 1000:
                raise ValueError("cycle")
            p = parent[p]
        for x in trail:
            resolved[x] = 1
            groups[x] = groups[p]
    groups[np.frombuffer(resolved, dtype=np.uint8).astype(bool) & (groups == 0)] = 255
    return groups


def open_native(libpath):
    lib = ct.CDLL(str(libpath))
    lib.failure.restype = ct.c_char_p
    lib.create.argtypes = [PTR, ct.c_int, PTR, ct.c_char_p]
    lib.create.restype = PTR
    lib.feed.argtypes = [PTR, PTR, ct.c_int64]
    lib.close_worker.argtypes = [PTR, PTR, PTR]
    return lib


def buf(column):
    addresses = [b.address if b else None for b in column.buffers()]
    if len(addresses) == 2:
        addresses.append(None)
    return Array(*addresses, column.offset)


def cuts(meta, n):
    # Only split between accessions. Multiple row groups can share an accession.
    edges = [0]
    for i in range(1, n):
        j = max(edges[-1] + 1, meta.num_row_groups * i // n)
        while j < meta.num_row_groups:
            a = meta.row_group(j - 1).column(0).statistics.max
            b = meta.row_group(j).column(0).statistics.min
            if a < b:
                break
            if a > b:
                raise ValueError("Input is not sorted")
            j += 1
        if j >= meta.num_row_groups:
            raise ValueError("Insufficient clean boundaries for worker count")
        edges.append(j)
    return edges + [meta.num_row_groups]


def extract(cfg, out, lib, src, meta, edges, groups):
    limits = np.array([v["limit"] for v in cfg["groups"]], dtype="i4")

    def work(i):
        prefix = out / f"part{i}"
        worker = lib.create(
            groups.ctypes.data, len(groups), limits.ctypes.data, os.fsencode(prefix)
        )
        if not worker:
            raise RuntimeError(lib.failure())
        rows = 0
        start = time.monotonic()

        def batches():
            step = cfg["reader_row_groups"]
            for lo in range(edges[i], edges[i + 1], step):
                with pq.ParquetFile(src, metadata=meta, pre_buffer=False) as pf:
                    yield from pf.iter_batches(
                        batch_size=cfg["batch_rows"],
                        row_groups=range(lo, min(lo + step, edges[i + 1])),
                        columns=FIELDS,
                        use_threads=False,
                    )

        for j, b in enumerate(batches()):
            if b.schema.names != FIELDS or b.schema.types != TYPES:
                raise ValueError(b.schema)
            pointers = (Array * len(FIELDS))(*(buf(col) for col in b.columns))
            if lib.feed(worker, pointers, b.num_rows):
                raise RuntimeError(lib.failure())
            rows += b.num_rows
            if j == 0 or j % cfg["log_batches"] == 0:
                log("extract", i, rows, "rows", round(time.monotonic() - start, 2), "seconds")
        stats = np.zeros(21, dtype="i8")
        masses = np.zeros(4, dtype="f8")
        if lib.close_worker(worker, stats.ctypes.data, masses.ctypes.data):
            raise RuntimeError(lib.failure())
        for g in range(4):
            if Path(f"{prefix}.{g}.bin").stat().st_size != stats[5 + 4 * g] * RAW.itemsize:
                raise ValueError("incomplete output")
        log("worker finished", i, rows, stats.tolist())
        return dict(rows=rows, counts=stats.tolist(), mass=masses.tolist())

    with ThreadPoolExecutor(max_workers=cfg["workers"]) as pool:
        return list(pool.map(work, range(len(edges) - 1)))


def setup(cfg):
    out = Path(cfg["output"])
    if not out.is_absolute() or not out.is_dir():
        raise ValueError("Supply an existing absolute output directory")
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    ram = cfg["ram_gib"] * 1024**3
    resource.setrlimit(resource.RLIMIT_AS, (ram, ram))
    pa.set_memory_pool(pa.system_memory_pool())
    pa.set_cpu_count(cfg["workers"])
    pa.set_io_thread_count(cfg["workers"])
    if len(cfg["groups"]) != 4 or len({s["root"] for s in cfg["groups"]}) != 4:
        raise ValueError("Supply four distinct roots")
    for s in cfg["groups"]:
        if not 1 <= s["limit"] <= 100 or not s["name"].isalpha():
            raise ValueError("Invalid group name or limit")
    if len({s["name"] for s in cfg["groups"]}) != 4:
        raise ValueError("Repeated group name")
    for k in ["batch_rows", "reader_row_groups", "row_group_size", "log_batches", "workers"]:
        if not isinstance(cfg[k], int) or cfg[k] < 1:
            raise ValueError(k)
    return out


def reduce_source(cfg, out):
    src = Path(cfg["source"])
    folder = Path(cfg["taxonomy"])
    inputs = [src, folder / "nodes.dmp", folder / "merged.dmp"]
    original = fingerprint(inputs)
    libpath = out / "reduce.so"
    if any(out.glob("part*")) or libpath.exists():
        raise FileExistsError("Use a clean build directory")
    subprocess.run(
        [
            cfg["compiler"],
            "-std=c++17",
            "-O3",
            "-shared",
            "-fPIC",
            "-static-libstdc++",
            "-static-libgcc",
            str(Path(__file__).with_name("stat_groups.cpp")),
            "-o",
            str(libpath),
        ],
        env={**os.environ, "TMPDIR": str(out)},
        check=True,
    )
    log("loading lineages and source metadata")
    groups = taxonomy(folder, [s["root"] for s in cfg["groups"]])
    meta = pq.read_metadata(src)
    edges = cuts(meta, cfg["workers"])
    log("source rows", meta.num_rows, "worker boundaries", edges)
    parts = extract(cfg, out, open_native(libpath), src, meta, edges, groups)
    if sum(x["rows"] for x in parts) != meta.num_rows or original != fingerprint(inputs):
        raise ValueError("Source coverage or identity changed")
    receipt = dict(config=cfg, inputs=original, parts=parts, edges=edges, taxonomy_size=len(groups))
    save(out / "extracted.json", receipt)
    return receipt


def sorter(path):
    lib = ct.CDLL(str(path))
    lib.failure.restype = ct.c_char_p
    lib.checker.restype = PTR
    lib.check_chunk.argtypes = [PTR, PTR, ct.c_int64, PTR, ct.c_int, ct.c_int, ct.c_int, PTR]
    lib.check_end.argtypes = [PTR, PTR]
    lib.scatter.argtypes = [PTR, ct.c_int64, PTR, PTR, PTR, ct.c_int, ct.c_uint32]
    return lib


def chunks(path, size):
    with path.open("rb") as f:
        while True:
            data = np.fromfile(f, RAW, size)
            if not data.size:
                break
            yield data


def accession_list(out, parts):
    import pyarrow.csv as csv

    arrays = []
    for i, part in enumerate(parts):
        tab = csv.read_csv(
            out / f"part{i}.ids",
            read_options=csv.ReadOptions(column_names=["acc"], use_threads=False),
            convert_options=csv.ConvertOptions(column_types={"acc": pa.string()}),
        )
        if tab.num_rows != part["counts"][0] or tab["acc"].null_count:
            raise ValueError("run inventory")
        arrays.extend(tab["acc"].chunks)
    ids = pa.concat_arrays(arrays)
    if not pc.all(pc.greater(ids.slice(1), ids.slice(0, len(ids) - 1))).as_py():
        raise ValueError("accession sort")
    return ids


def arrange(lib, out, cfg, parts, g, lineage):
    # Counts give disjoint write ranges for each worker and taxon.
    spec = cfg["groups"][g]

    def raw(i):
        return out / f"part{i}.{g}.bin"

    def tally(i):
        counts = parts[i]["counts"]
        h = np.zeros(len(lineage), dtype="i8")
        state = lib.checker()
        for block in chunks(raw(i), cfg["batch_rows"]):
            if lib.check_chunk(
                state,
                block.ctypes.data,
                len(block),
                lineage.ctypes.data,
                len(h),
                g + 1,
                spec["limit"],
                h.ctypes.data,
            ):
                raise ValueError(lib.failure())
        test = np.empty(4, dtype="i8")
        if lib.check_end(state, test.ctypes.data):
            raise ValueError(lib.failure())
        if test.tolist() != [counts[0], counts[6 + 4 * g], counts[1], counts[5 + 4 * g]]:
            raise ValueError(("profile counts", test))
        return h

    workers = range(len(parts))
    with ThreadPoolExecutor(max_workers=cfg["workers"]) as pool:
        counts = np.stack(list(pool.map(tally, workers)))
        totals = counts.sum(axis=0)
        n = int(totals.sum())
        if n * RAW.itemsize > cfg["ram_gib"] * 1024**3 * 0.8:
            raise MemoryError("sorted array would leave insufficient headroom")
        starts = np.zeros_like(totals)
        starts[0] = n - totals[0]
        starts[2:] = totals[1:-1].cumsum()
        ends = starts + counts.cumsum(axis=0)
        cursors = ends - counts
        dest = np.empty(n, dtype=RAW)
        log(spec["name"], "scattering", n, "validated rows")
        base = np.array([0] + [p["counts"][0] for p in parts], dtype="i8").cumsum()
        if base[-1] >= 2**32:
            raise ValueError("run overflow")

        def fill(i):
            for b in chunks(raw(i), cfg["batch_rows"]):
                if lib.scatter(
                    b.ctypes.data,
                    len(b),
                    dest.ctypes.data,
                    cursors[i].ctypes.data,
                    ends[i].ctypes.data,
                    len(lineage),
                    int(base[i]),
                ):
                    raise ValueError("scatter overflow")

        list(pool.map(fill, workers))
        if not np.array_equal(cursors, ends):
            raise ValueError("unfilled slots")
    return dest


def arrow_table(batch, ids):
    ids_col = pc.take(ids, pa.array(batch["ridpos"]))
    tax = batch["tax"] & 0xFFFFFF
    pos = (batch["tax"] >> 24).astype("i2")
    empty = tax == 0
    status = pc.take(
        pa.array(["ok", "zero_self_count", "conflicting_or_invalid"]),
        pa.array(empty.astype("i1") + (pos == 255)),
    )
    pos[empty] = 1
    return pa.table(
        dict(
            acc=ids_col,
            position=pa.array(pos),
            tax_id=pa.array(tax.view("i4"), mask=empty),
            self_count=pa.array(batch["count"]),
            fraction=pa.array(batch["fraction"]),
            status=status,
        )
    )


def publish_group(out, cfg, parts, g, ids, lib, lineage):
    spec = cfg["groups"][g]
    name = spec["name"]
    final = out / f"stat_{name.lower()}_top{spec['limit']}_taxid_sorted.parquet"
    tmp = final.with_suffix(".partial")
    if final.exists() or tmp.exists():
        raise FileExistsError(final)
    log(name, "validating profiles")
    dest = arrange(lib, out, cfg, parts, g, lineage)
    step = cfg["row_group_size"]
    schema = arrow_table(dest[:1], ids).schema
    with pq.ParquetWriter(
        tmp,
        schema,
        compression=cfg["compression"],
        compression_level=cfg["compression_level"],
        use_dictionary=["position", "tax_id", "status"],
    ) as writer:
        last = -1
        for start in range(0, len(dest), step):
            b = dest[start : start + step]
            key = b["tax"] & 0xFFFFFF
            key[key == 0] = 0xFFFFFF
            if (
                key[0] < last
                or np.any(key[1:] < key[:-1])
                or np.any((key[1:] == key[:-1]) & (b["ridpos"][1:] <= b["ridpos"][:-1]))
            ):
                raise ValueError("taxon/accession order")
            last = int(key[-1])
            writer.write_table(arrow_table(b, ids), row_group_size=step)
            if start % (step * 1024) == 0:
                log(name, "writing", start, "/", len(dest))
    # Compare all six columns against the sorted, validated in-memory postings.
    meta = pq.read_metadata(tmp)
    if meta.num_rows != len(dest) or meta.schema.to_arrow_schema() != schema:
        raise ValueError("schema or length")
    offset = 0
    window = cfg["reader_row_groups"]
    log(name, "reading back", len(dest), "rows")
    for begin in range(0, meta.num_row_groups, window):
        with pq.ParquetFile(tmp, metadata=meta, pre_buffer=False) as pf:
            groups = range(begin, min(begin + window, meta.num_row_groups))
            for batch in pf.iter_batches(batch_size=step, row_groups=groups, use_threads=False):
                need = arrow_table(dest[offset : offset + batch.num_rows], ids)
                if not pa.Table.from_batches([batch]).equals(need):
                    raise ValueError(f"read-back failure at {offset}")
                offset += batch.num_rows
        if begin % (window * 8) == 0:
            log(name, "read back", offset, "/", len(dest))
    if offset != len(dest):
        raise ValueError("short read")
    totals = np.sum([p["counts"] for p in parts], axis=0).tolist()
    usable = totals[6 + 4 * g]
    summary = dict(
        **spec,
        file=final.name,
        bytes=tmp.stat().st_size,
        rows=len(dest),
        usable=usable,
        empty=totals[0] - usable - totals[1],
        invalid=totals[1],
        positive_rows=totals[7 + 4 * g],
        retained_at_least_95=totals[8 + 4 * g],
        mean_retention=sum(p["mass"][g] for p in parts) / usable if usable else None,
    )
    if summary["positive_rows"] + summary["empty"] + summary["invalid"] != len(dest):
        raise ValueError("output counts")
    tmp.rename(final)
    log("verified", summary)
    save(final.with_suffix(".json"), summary)
    return summary


def publish(cfg, out):
    receipt = json.loads((out / "extracted.json").read_text())
    if receipt["config"] != cfg or [tuple(r) for r in receipt["inputs"]] != fingerprint(
        [Path(r[0]) for r in receipt["inputs"]]
    ):
        raise ValueError("Configuration or inputs changed")
    parts = receipt["parts"]
    lineage = taxonomy(cfg["taxonomy"], [s["root"] for s in cfg["groups"]])
    ids = accession_list(out, parts)
    lib = sorter(out / "reduce.so")
    # Share the worker and memory budgets across disjoint output files.
    sizes = [sum(p["counts"][5 + i * 4] for p in parts) * RAW.itemsize for i in range(4)]
    available = cfg["ram_gib"] * 1024**3
    jobs = min(4, cfg["workers"])
    while jobs > 1 and sum(sorted(sizes, reverse=True)[:jobs]) > 0.70 * available:
        jobs -= 1
    per_job = dict(cfg, workers=cfg["workers"] // jobs)

    def build(i):
        return publish_group(out, per_job, parts, i, ids, lib, lineage)

    log("parallel groups", jobs, "workers per sort", per_job["workers"])
    # Give the largest index an early start.
    order = sorted(range(4), key=lambda i: -sizes[i])
    if jobs == 1:
        summaries = list(map(build, order))
    else:
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            summaries = list(pool.map(build, order))
    totals = np.sum([p["counts"] for p in parts], axis=0).tolist()
    save(
        out / "complete.json",
        dict(
            source_rows=sum(p["rows"] for p in parts),
            runs=len(ids),
            invalid=totals[1],
            identical_duplicates=totals[2],
            outside_groups=totals[3],
            unknown_taxid=totals[4],
            groups=summaries,
        ),
    )
    for i in range(len(parts)):
        for suffix in ["ids"] + [f"{j}.bin" for j in range(4)]:
            (out / f"part{i}.{suffix}").unlink()
    log("Completed", len(ids), "runs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--stage", choices=["extract", "publish"], required=True)
    args = parser.parse_args()
    cfg = json.loads(args.config.read_text())
    out = setup(cfg)
    if args.stage == "extract":
        reduce_source(cfg, out)
    else:
        publish(cfg, out)
