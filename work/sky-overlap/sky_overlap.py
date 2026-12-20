"""Small event-index prototype. No raw telescope clock conversion or network calls."""
import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path
import tempfile
from time import perf_counter

import numpy as np


KEY = ("target", "stream", "clock")
EVENT = KEY + ("event_id", "start_us")
COVER = KEY + ("lo_us", "hi_us")
WINDOW = COVER + ("query_id",)
LIMITS = np.iinfo(np.int64)


def read_rows(path, fields):
    with open(path, newline="", encoding="utf-8-sig") as src:
        reader = csv.DictReader(src)
        if not reader.fieldnames or set(fields) - set(reader.fieldnames):
            raise ValueError(f"{path}: required columns are {fields}")
        for i, row in enumerate(reader, 2):
            if None in row or any(not (row.get(k) or "").strip() for k in fields):
                raise ValueError(f"{path}:{i}: incomplete row or extra delimiters")
            yield {k: (v or "").strip() for k, v in row.items()}


def sha(path):
    with open(path, "rb") as f:
        h = hashlib.sha256()
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def tick(x):
    n = int(x)
    if n < LIMITS.min or n > LIMITS.max:
        raise ValueError("time exceeds int64")
    return n


def key(row):
    return tuple(row[k] for k in KEY)


def bounds(r):
    a, b = tick(r["lo_us"]), tick(r["hi_us"])
    if a >= b:
        raise ValueError("every interval must be nonempty and half-open")
    return a, b


def coalesce(spans):
    """Union of good observation intervals for one stream and one clock."""
    merged = []
    for a, b in sorted(spans):
        if b <= a:
            raise ValueError("invalid exposure")
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return np.array(merged, dtype="<i8").reshape(-1, 2)


def query(times, lo, hi):
    """Vector of index ranges. Requires sorted timestamps and half-open windows."""
    if np.any(lo >= hi):
        raise ValueError("empty or negative window")
    return np.searchsorted(times, lo), np.searchsorted(times, hi)


def coverage_state(spans, lo, hi):
    if not len(spans):
        return np.full(len(lo), "unknown", dtype="<U8")
    i = np.searchsorted(spans[:, 1], lo, side="right")
    k = np.minimum(i, len(spans)-1)
    intersects = (i < len(spans)) & (spans[k, 0] < hi)
    full = intersects & (spans[k, 0] <= lo) & (hi <= spans[k, 1])
    return np.where(full, "full", np.where(intersects, "partial", "none"))


def build(events, exposures, dest):
    """Build a fresh disposable index from already normalized CSV data."""
    groups, spans = defaultdict(list), defaultdict(list)
    seen = set()
    for row in read_rows(events, EVENT):
        k, event_id = key(row), row["event_id"]
        if (k, event_id) in seen:
            raise ValueError(f"duplicate event {event_id} within stream {k}")
        seen.add((k, event_id))
        groups[k].append((tick(row["start_us"]), event_id))
    for row in read_rows(exposures, COVER):
        spans[key(row)].append(bounds(row))
    keys = sorted(set(groups) | set(spans))
    if not keys:
        raise ValueError("no event streams or exposures")
    meta = {"format": 1, "unit": "us", "interval": "[lo,hi)",
            "events_sha256": sha(events), "coverage_sha256": sha(exposures), "groups": []}
    dest = Path(dest)
    if dest.exists():
        raise FileExistsError(f"choose a new index directory: {dest}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        base = Path(tmp) / "index"
        base.mkdir()
        for n, k in enumerate(keys):
            entries = sorted(groups[k])
            times = np.array([a for a, _ in entries], dtype="<i8")
            labels = np.array([label for _, label in entries], dtype="U")
            good = coalesce(spans[k])
            if len(good) and len(times):
                ix = np.searchsorted(good[:, 0], times, side="right") - 1
                if np.any(ix < 0) or np.any(times >= good[ix, 1]):
                    raise ValueError(f"event outside recorded coverage in {k}")
            for name, array in (("t", times), ("id", labels), ("good", good)):
                np.save(base / f"{n}_{name}.npy", array, allow_pickle=False)
            meta["groups"].append({"key": k, "events": len(times), "intervals": len(good)})
        (base / "index.json").write_text(json.dumps(meta, indent=2) + "\n")
        base.rename(dest)
    return meta


def match(index, windows, max_ids=8):
    """Return one row per prediction and instrument, even if a window is empty."""
    if max_ids < 0:
        raise ValueError("negative max_ids")
    index = Path(index)
    meta = json.loads((index / "index.json").read_text())
    if (meta["format"], meta["unit"], meta["interval"]) != (1, "us", "[lo,hi)"):
        raise ValueError("unsupported index")
    groups = {tuple(g["key"]): n for n, g in enumerate(meta["groups"])}
    batch = defaultdict(list)
    seen = set()
    for row in read_rows(windows, WINDOW):
        k = key(row)
        if k not in groups:
            raise ValueError(f"unindexed target, stream or time frame: {k}")
        rid = (k, row["query_id"])
        if rid in seen:
            raise ValueError(f"duplicate query in same stream: {rid}")
        seen.add(rid)
        batch[k].append((row["query_id"], *bounds(row)))
    for k, queries in batch.items():
        def column(name):
            return np.load(index / f"{groups[k]}_{name}.npy", mmap_mode="r", allow_pickle=False)
        times, labels, good = (column(name) for name in ("t", "id", "good"))
        low, high = np.array([(a, b) for _, a, b in queries], dtype="<i8").T
        left, right = query(times, low, high)
        states = coverage_state(good, low, high)
        for (qid, a, b), i, j, status in zip(queries, left, right, states):
            first = slice(int(i), min(int(i)+max_ids, int(j)))
            yield {**dict(zip(KEY, k)), "query_id": qid, "lo_us": a, "hi_us": b,
                   "coverage": str(status), "count": int(j-i),
                   "eligible_for_full_window_test": bool(status == "full"),
                   "event_ids": labels[first].tolist(), "ids_truncated": bool(j-i > max_ids)}


def benchmark(n=500_000, m=1024, reps=3):
    """Warm query kernel only. Compare exact counts with a complete mask per window."""
    if min(n, m, reps) < 1:
        raise ValueError("benchmark sizes must be positive")
    rng = np.random.default_rng(20261220)
    size = 100 * 86400 * 10**6
    raw = rng.integers(0, size, size=n, dtype=np.int64)
    lo = np.sort(rng.integers(0, size, size=m, dtype=np.int64))
    hi = lo + rng.integers(1, 300_000_000, size=m, dtype=np.int64)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "starts.npy"
        start = perf_counter()
        np.save(path, np.sort(raw), allow_pickle=False)
        build_ms = (perf_counter()-start)*1e3
        times = np.load(path, mmap_mode="r", allow_pickle=False)
        times.sum()  # warm the memory map for both methods
        def masked():
            return np.array([np.count_nonzero((times >= a) & (times < b))
                             for a, b in zip(lo, hi)])
        def indexed():
            i, j = query(times, lo, hi)
            return j-i
        def measure(fn, repetitions):
            durations = []
            for _ in range(repetitions):
                t = perf_counter()
                values = fn()
                durations.append((perf_counter()-t)*1e3)
            return values, float(np.median(durations))
        fast, fast_ms = measure(indexed, max(9, reps))
        slow, slow_ms = measure(masked, reps)
        np.testing.assert_array_equal(fast, slow)
        report = {"seed": 20261220, "events": n, "windows": m, "index_bytes": path.stat().st_size,
                  "count_sum_including_reuse": int(fast.sum()), "all_counts_equal": True,
                  "numpy": np.__version__, "sort_and_save_ms": round(build_ms, 3),
                  "warm_index_median_ms": round(fast_ms, 4), "warm_scan_median_ms": round(slow_ms, 3),
                  "index_reps": max(9, reps), "scan_reps": reps,
                  "scope": "integer range counts only, prebuilt warmed arrays, no ingest or inference"}
        del times
        return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="cmd", required=True)
    p = subs.add_parser("build")
    for x in ("events", "coverage", "index"):
        p.add_argument(x)
    p = subs.add_parser("match")
    p.add_argument("index")
    p.add_argument("windows")
    p.add_argument("--max-ids", type=int, default=8)
    p = subs.add_parser("bench")
    for k, val in (("events", 500000), ("windows", 1024), ("reps", 3)):
        p.add_argument("--"+k, type=int, default=val)
    a = parser.parse_args()
    if a.cmd == "build":
        print(json.dumps(build(a.events, a.coverage, a.index), indent=2))
    elif a.cmd == "match":
        for row in match(a.index, a.windows, a.max_ids):
            print(json.dumps(row))
    else:
        print(json.dumps(benchmark(a.events, a.windows, a.reps), indent=2))


if __name__ == "__main__":
    main()
