"""Exact Manhattan nearest neighbors for accession-ordered STAT count indexes."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import resource

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq


def queries(parts, wanted):
    """Read query rows from matching accession ranges only."""
    out = {}
    keys = pa.array(wanted)
    for part in parts:
        with pq.ParquetFile(part, pre_buffer=False) as reader:
            for i in range(reader.num_row_groups):
                stats = reader.metadata.row_group(i).column(0).statistics
                if stats and stats.has_min_max and not any(stats.min <= a <= stats.max for a in wanted):
                    continue
                t = reader.read_row_group(i, use_threads=False)
                for row in t.filter(pc.is_in(t["acc"], value_set=keys)).to_pylist():
                    name = row["acc"]
                    if name in out or row["status"] != "ok":
                        raise ValueError(f"{name}: duplicate or unusable profile ({row['status']})")
                    vector = dict(zip(row["tax_id"], row["self_count"], strict=True))
                    if len(vector) != len(row["tax_id"]) or sum(vector.values()) != row["retained_sum"]:
                        raise ValueError(f"{name}: invalid profile")
                    out[name] = vector
    if missing := set(wanted) - out.keys():
        raise ValueError(f"Missing queries: {sorted(missing)}")
    return out


def lookup(vector):
    # Use a dense lookup for ordinary TaxIDs and bounded storage for unusual IDs.
    stop = max(vector) + 1
    if stop <= 2**23:
        counts = np.zeros(stop + 1, dtype=np.int64)
        for tax, count in vector.items():
            counts[tax] = count
        return lambda ids: np.take(counts, ids, mode="clip")  # last cell is always zero
    keys = pa.array(list(vector), type=pa.int32())
    values = pa.array(list(vector.values()), type=pa.int64())

    def sparse(ids):
        return pc.fill_null(pc.take(values, pc.index_in(pa.array(ids), value_set=keys)), 0).to_numpy()
    return sparse


def minimum_rows(d, k):
    """First k by distance then accession. Input is already accession-sorted."""
    if len(d) <= k:
        return np.arange(len(d))
    limit = np.partition(d, k-1)[k-1]
    first = np.flatnonzero(d < limit)
    return np.concatenate([first, np.flatnonzero(d == limit)[:k-len(first)]])


def rank(parts, refs, k, workers):
    # For nonnegative integer counts, L1 = sum(x) + sum(y) - 2 sum(min(x,y)).
    # Each query lookup maps an unretained TaxID to zero.
    lookups = {a: (sum(v.values()), lookup(v)) for a, v in refs.items()}

    def scan(part):
        best = {a: [] for a in refs}
        usable = 0
        with pq.ParquetFile(part, pre_buffer=False) as reader:
            for i in range(reader.num_row_groups):
                t = reader.read_row_group(i, use_threads=False).combine_chunks()
                names, tax, counts, total, status = (col.chunk(0) for col in t.columns)
                mask = pc.equal(status, "ok").to_numpy(zero_copy_only=False)
                rows = np.flatnonzero(mask)
                if not len(rows):
                    continue
                usable += len(rows)
                sums = total.to_numpy()[rows]
                tax_ids = tax.values.to_numpy()
                values = counts.values.to_numpy()
                offsets = tax.offsets.to_numpy()
                if not np.array_equal(counts.offsets.to_numpy(), offsets) or not np.array_equal(
                        np.diff(offsets) > 0, mask):
                    raise ValueError("Inconsistent vectors or status")
                starts = offsets[:-1][mask]
                lo, hi = names[0].as_py(), names[-1].as_py()
                for name, (mass, get_counts) in lookups.items():
                    if mass > np.iinfo(np.int64).max - int(sums.max()):
                        raise OverflowError("L1 sum exceeds int64")
                    shared = np.add.reduceat(np.minimum(values, get_counts(tax_ids)), starts)
                    distances = sums + mass - 2 * shared
                    has_query = lo <= name <= hi
                    chosen = minimum_rows(distances, k + int(has_query))
                    for pos in chosen:
                        j = int(rows[pos])
                        other = names[j].as_py()
                        if other != name:
                            best[name].append((int(distances[pos]), other, int(sums[pos]),
                                               int(offsets[j+1]-offsets[j])))
                    best[name] = sorted(best[name])[:k]
        return usable, best

    with ThreadPoolExecutor(max_workers=workers) as pool:
        partial = list(pool.map(scan, parts))
    hits = {q: sorted(h for _, block in partial for h in block[q])[:k] for q in refs}
    return sum(n for n, _ in partial), hits


def search(index, wanted, k, workers):
    if k < 1 or workers < 1 or not wanted or len(wanted) != len(set(wanted)):
        raise ValueError("Use positive neighbor and worker counts and distinct queries")
    if not index.is_absolute():
        raise ValueError("Supply an absolute index directory")
    receipt = json.loads((index.parent / "complete.json").read_text())
    spec, = [s for s in receipt["indexes"] if s["directory"] == index.name]
    parts = [index / f"part-{i:03d}.parquet" for i in range(len(receipt["parts"]))]
    if sum(p.stat().st_size for p in parts) != spec["bytes"]:
        raise ValueError("Index size differs from build record")
    refs = queries(parts, wanted)
    usable, hits = rank(parts, refs, k, workers)
    if usable != spec["usable"]:
        raise ValueError("Profile count differs from build record")
    # Check final rankings using the independent, directly expanded L1 expression.
    names = sorted({a for values in hits.values() for _, a, _, _ in values})
    neighbors = queries(parts, names) if names else {}
    for q, x in refs.items():
        for distance, a, total, size in hits[q]:
            y = neighbors[a]
            direct = sum(abs(x.get(t, 0) - y.get(t, 0)) for t in x.keys() | y.keys())
            if (direct, sum(y.values()), len(y)) != (distance, total, size):
                raise ValueError(f"Failed direct verification: {q} vs {a}")
    return usable, hits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", required=True, type=Path)
    parser.add_argument("--queries", required=True, nargs="+")
    parser.add_argument("--top", required=True, type=int)
    parser.add_argument("--workers", required=True, type=int)
    parser.add_argument("--ram-gib", required=True, type=int)
    args = parser.parse_args()
    if args.ram_gib < 1:
        parser.error("Supply a positive memory limit")
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    resource.setrlimit(resource.RLIMIT_AS, (args.ram_gib * 1024**3,) * 2)
    pa.set_memory_pool(pa.system_memory_pool())
    pa.set_cpu_count(args.workers)
    usable, hits = search(args.index, args.queries, args.top, args.workers)
    print("query\trank\taccession\tdistance\tretained_sum\ttaxa\tusable_profiles")
    for q in args.queries:
        for rank_no, (dist, acc, count, taxa) in enumerate(hits[q], 1):
            print(q, rank_no, acc, dist, count, taxa, usable, sep="\t")


if __name__ == "__main__":
    main()
