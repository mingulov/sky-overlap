"""Shift-trial null model for Swift-triggered joint coincidences.

Trial 0 is the observed measurement (zero shift). Every other trial
shifts ALL trigger onsets by one common offset drawn uniform over
+/-shift_range_s excluding the dead zone around zero. The TESS data
(events and coverage) and the Swift coverage stay fixed, so
observation gaps are preserved exactly; the common shift preserves
the trigger pattern (activity). Each trial re-runs the ENTIRE joint
selection (joint_analysis.analyze: windows, match, per-trigger rows),
so null verdicts come from the same code as the observed one.

Only eligible windows (TESS coverage intersects the shifted window)
enter the null rate. The per-stream p-value is the exact binomial
tail P(X >= observed hits) over the observed eligible count at the
pooled null per-window rate. With zero null hits the rate is an
upper bound (p reported against 1/N as "<1/N" style bound).

Approximation: shifted BJDs add delta/86400 exactly, i.e.
d(BJD)/d(MET) = 1, ignoring barycentric-rate (<=1e-4) and clock-drift
terms. The error over +/-2 d is <= ~17 s, 3% of the 600 s window,
and averages out over trials; trial 0 (the observed measurement) is
exact. Re-running nulls through the full MET->BJD conversion would
need astropy and per-file clock terms for a negligible correction.

Usage (from work/sky-overlap):
  ../.venv/bin/python -B nulls.py events_swift_v2_bjd.csv \\
      tess_fragments/events.csv tess_fragments/coverage.csv \\
      coverage_swift_v2.csv null_v2.csv --trials 2000 --seed 7
"""
import argparse
import csv
import math
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import joint_analysis as ja
import swift_apcol as sa

NULL_FIELDS = ["trial", "delta_s", "stream", "eligible", "hits"]


def binomial_tail(n, k, p):
    """Exact P(X >= k) for X ~ Binomial(n, p)."""
    if k <= 0:
        return 1.0
    if p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i)
               for i in range(k, n + 1))


def run(sidecar_path, tess_events_path, tess_coverage_path,
        swift_coverage_path, out_csv, n_trials=2000, seed=7,
        shift_range_s=172800.0, dead_zone_s=1200.0):
    """Shift trials; writes per-trial tallies, returns the summary."""
    triggers = ja.load_sidecar(sidecar_path)
    rng = np.random.default_rng(seed)
    deltas = [0.0]
    while len(deltas) < n_trials + 1:
        d = rng.uniform(-shift_range_s, shift_range_s)
        if abs(d) >= dead_zone_s:
            deltas.append(d)
    tally = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for trial, delta in enumerate(deltas):
            dd = delta / 86400.0
            frag = tmp / "shift.csv"
            side = tmp / "shift_bjd.csv"
            with open(frag, "w", newline="") as f:
                w = csv.writer(f, lineterminator="\n")
                w.writerow(["target", "stream", "clock", "event_id",
                            "start_us"])
                for t in triggers:
                    w.writerow(["AP_Col", sa.STREAM_ONSET, "c",
                                t["event_id"],
                                int(round((t["onset_met"] + delta)
                                          * 1_000_000))])
            with open(side, "w", newline="") as f:
                w = csv.writer(f, lineterminator="\n")
                w.writerow(["event_id", "obsid", "utcfinit_s",
                            "onset_met", "peak_met", "end_met",
                            "onset_bjd", "peak_bjd", "end_bjd"])
                for t in triggers:
                    w.writerow([t["event_id"], t["obsid"], "-26.0",
                                repr(t["onset_met"] + delta),
                                repr(t["onset_met"] + delta + 10.0),
                                repr(t["onset_met"] + delta + 20.0),
                                repr(t["onset_bjd"] + dd),
                                repr(t["onset_bjd"] + dd + 10.0 / 86400.0),
                                repr(t["onset_bjd"] + dd + 20.0 / 86400.0)])
            rows = ja.analyze(str(side), tess_events_path,
                              tess_coverage_path, swift_coverage_path,
                              str(tmp / "rows.csv"))
            for stream in ja.STREAMS:
                sub = [r for r in rows if r["stream"] == stream]
                tally.append({"trial": str(trial),
                              "delta_s": repr(delta), "stream": stream,
                              "eligible": str(sum(r["eligible"] == "True"
                                                  for r in sub)),
                              "hits": str(sum(r["count"] != "0"
                                              for r in sub))})
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=NULL_FIELDS,
                           lineterminator="\n")
        w.writeheader()
        w.writerows(tally)
    print(f"wrote {len(tally)} trial-stream tallies -> {out_csv}")
    summary = {}
    for stream in ja.STREAMS:
        sub = [t for t in tally if t["stream"] == stream]
        obs = sub[0]
        n_el = sum(int(t["eligible"]) for t in sub[1:])
        n_hit = sum(int(t["hits"]) for t in sub[1:])
        rate = n_hit / n_el if n_el else float("nan")
        o_el, o_hit = int(obs["eligible"]), int(obs["hits"])
        if n_hit:
            p = binomial_tail(o_el, o_hit, rate)
            bound = False
        else:
            p = binomial_tail(o_el, o_hit, 1 / n_el) if n_el else 1.0
            bound = True
        summary[stream] = {"null_eligible": n_el, "null_hits": n_hit,
                           "null_rate": rate, "observed_eligible": o_el,
                           "observed_hits": o_hit, "p_value": p,
                           "p_is_upper_bound": bound}
        tag = "p<" if bound else "p="
        print(f"{stream}: null {n_hit}/{n_el} = {rate:.4f}; "
              f"observed {o_hit}/{o_el}; {tag}{p:.4g}")
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("sidecar")
    ap.add_argument("tess_events")
    ap.add_argument("tess_coverage")
    ap.add_argument("swift_coverage")
    ap.add_argument("out_csv")
    ap.add_argument("--trials", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--range-s", type=float, default=172800.0)
    ap.add_argument("--dead-zone-s", type=float, default=1200.0)
    ns = ap.parse_args(argv)
    run(ns.sidecar, ns.tess_events, ns.tess_coverage,
        ns.swift_coverage, ns.out_csv, n_trials=ns.trials,
        seed=ns.seed, shift_range_s=ns.range_s,
        dead_zone_s=ns.dead_zone_s)


if __name__ == "__main__":
    main()
