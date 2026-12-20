"""Per-trigger joint analysis: eligibility, counterparts, censoring.

Reusable joint machinery: given a trigger sidecar (BJD onsets), TESS
fragments and Swift coverage, emits one row per trigger per TESS stream
with eligibility, counterpart offsets and window coverage fractions.
Windows and match semantics reuse joint_control + sky_overlap (the same
code path as the joint control), so verdicts cannot drift from it.

A trigger is eligible on a stream when TESS coverage intersects its
+/-300 s window; "no counterpart" (eligible, zero hits) is distinct
from "not eligible" (no coverage). covered_frac quantifies censoring;
swift_cover_frac reports simultaneous Swift coverage of the window.
An optional second sidecar (e.g. the screened reduction) marks each
trigger measurable or unmeasurable under it; an optional published
reference adds UV cross-ids via the frozen greedy match.
"""
import argparse
import csv
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import joint_control as jc
import swift_apcol as sa
from sky_overlap import build, match

STREAMS = (jc.STREAMS[0], jc.STREAMS[1])
V3_PAIR_TOL_S = 300.0


def coverage_fraction(intervals, lo, hi):
    """Fraction of [lo, hi) covered by the union of intervals."""
    if hi <= lo:
        raise ValueError("empty window")
    total = 0
    cur = None
    for a, b in sorted(intervals):
        if b <= lo or a >= hi:
            continue
        a, b = max(a, lo), min(b, hi)
        if cur is None:
            cur = [a, b]
        elif a <= cur[1]:
            cur[1] = max(cur[1], b)
        else:
            total += cur[1] - cur[0]
            cur = [a, b]
    if cur is not None:
        total += cur[1] - cur[0]
    return total / (hi - lo)


def load_coverage(path, stream=None):
    """Coverage intervals from a fragments CSV, optionally one stream."""
    iv = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            if stream is not None and row["stream"] != stream:
                continue
            iv.append((int(row["lo_us"]), int(row["hi_us"])))
    return iv


def load_sidecar(path):
    """Trigger rows with float onset times."""
    with open(path, newline="") as f:
        return [{**r, "onset_met": float(r["onset_met"]),
                 "onset_bjd": float(r["onset_bjd"])}
                for r in csv.DictReader(f)]


def pair_v3(triggers, v3rows):
    """Nearest same-obsid v3 onset within tolerance, else None."""
    by_obs = {}
    for r in v3rows:
        by_obs.setdefault(r["obsid"], []).append(r)
    out = {}
    for t in triggers:
        best, gap = None, V3_PAIR_TOL_S
        for r in by_obs.get(t["obsid"], []):
            d = abs(r["onset_met"] - t["onset_met"])
            if d <= gap:
                best, gap = r, d
        out[t["event_id"]] = best
    return out


def analyze(sidecar_path, tess_events_path, tess_coverage_path,
            swift_coverage_path, out_path, v3_sidecar_path=None,
            ref_path=None):
    """Per-trigger joint rows; also writes them to out_path CSV."""
    triggers = load_sidecar(sidecar_path)
    if not triggers:
        raise ValueError(f"no triggers in sidecar: {sidecar_path}")
    starts = {}
    with open(tess_events_path, newline="") as f:
        for row in csv.DictReader(f):
            starts[(row["stream"], row["event_id"])] = int(row["start_us"])
    published = {}
    if ref_path is not None:
        ref = sa.load_reference(ref_path)
        derived = [{"event_id": t["event_id"], "onset_bjd": t["onset_bjd"]}
                   for t in triggers]
        for eid, uv in sa.match_report(derived, ref)["matches"]:
            published[eid] = uv
    v3map = pair_v3(triggers, load_sidecar(v3_sidecar_path)) \
        if v3_sidecar_path else {}
    swift_iv = load_coverage(swift_coverage_path)
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        win_path = tmp / "windows.csv"
        jc.write_windows(Path(sidecar_path), win_path)
        build(tess_events_path, tess_coverage_path, tmp / "index")
        hits = {(h["stream"], h["query_id"]): h
                for h in match(tmp / "index", win_path)}
        half = int(jc.HALF_WINDOW_S * 1_000_000)
        for t in triggers:
            met_c = int(round(t["onset_met"] * 1_000_000))
            swift_frac = coverage_fraction(swift_iv, met_c - half,
                                           met_c + half)
            v3 = v3map.get(t["event_id"])
            for stream in STREAMS:
                h = hits[(stream, t["event_id"])]
                lo, hi = int(h["lo_us"]), int(h["hi_us"])
                center = (lo + hi) / 2
                offs = [(starts[(stream, eid)] - center) / 1e6
                        for eid in h["event_ids"]]
                iv = load_coverage(tess_coverage_path, stream)
                state = h["coverage"]
                rows.append({
                    "trigger_id": t["event_id"], "obsid": t["obsid"],
                    "onset_met": repr(t["onset_met"]),
                    "onset_bjd": repr(t["onset_bjd"]),
                    "published_uv": str(published.get(t["event_id"], "")),
                    "v3_status": "measurable" if v3 else "unmeasurable",
                    "v3_onset_met": repr(v3["onset_met"]) if v3 else "",
                    "v3_onset_bjd": repr(v3["onset_bjd"]) if v3 else "",
                    "stream": stream, "coverage_state": state,
                    "covered_frac": f"{coverage_fraction(iv, lo, hi):.4f}",
                    "eligible": str(state in ("full", "partial")),
                    "count": str(h["count"]),
                    "counterpart_ids": ";".join(h["event_ids"]),
                    "offsets_s": ";".join(f"{o:.2f}" for o in offs),
                    "swift_cover_frac": f"{swift_frac:.4f}",
                })
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]),
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("sidecar")
    ap.add_argument("tess_events")
    ap.add_argument("tess_coverage")
    ap.add_argument("swift_coverage")
    ap.add_argument("out_csv")
    ap.add_argument("--v3", default=None)
    ap.add_argument("--ref", default=None)
    ns = ap.parse_args(argv)
    rows = analyze(ns.sidecar, ns.tess_events, ns.tess_coverage,
                   ns.swift_coverage, ns.out_csv, v3_sidecar_path=ns.v3,
                   ref_path=ns.ref)
    print(f"wrote {len(rows)} trigger-stream rows -> {ns.out_csv}")


if __name__ == "__main__":
    main()
