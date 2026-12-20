"""Held-out control re-runs: the full selection on data without the source.

Swift background control: the unchanged process_file at four blank-sky
positions (+/-120 arcsec in RA/Dec from AP Col), each with the full
centroid/bin/detect chain. A control aperture is CLEAN when its median
quiescent stays under CLEAN_Q_MAX (blank-sky background-subtracted
rate is ~0; the source runs at ~0.7 c/s, so 0.2 separates them by an
order of magnitude on each side). Contaminated apertures are excluded
by this pre-registered rule, decided from quiescent levels only --
never from trigger counts. Every trigger in a clean aperture is a
measured false positive; the control re-runs with any future
threshold change, before the new threshold is accepted.

Usage (from work/sky-overlap):
  ../.venv/bin/python -B control.py ../cache/swift control_out
"""
import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import swift_apcol as sa

OFFSET_ARCSEC = 120.0
CLEAN_Q_MAX = 0.2  # c/s; blank sky ~0, source ~0.7

OFFSETS = {
    "E": (OFFSET_ARCSEC / 3600.0, 0.0),
    "W": (-OFFSET_ARCSEC / 3600.0, 0.0),
    "N": (0.0, OFFSET_ARCSEC / 3600.0),
    "S": (0.0, -OFFSET_ARCSEC / 3600.0),
}


def control_coords(name):
    """J2000 (ra, dec) for a control aperture (RA offset deprojected)."""
    dra, ddec = OFFSETS[name]
    import math
    ra = sa.APCOL_RA + dra / math.cos(math.radians(sa.APCOL_DEC))
    return ra, sa.APCOL_DEC + ddec


def run_control(cache_dir, out_dir, process_fn=None):
    """Full pipeline at each control position; summary + fragments."""
    process_fn = process_fn or sa.process_file
    files = sorted(Path(cache_dir).glob("*.evt*"))
    if not files:
        raise ValueError(f"no event files in {cache_dir}")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    summary = {}
    for name in sorted(OFFSETS):
        ra, dec = control_coords(name)
        target = f"AP_Col_ctrl_{name}"
        rows, gti_all, triggers, qs = [], [], [], []
        exposure = 0.0
        for path in files:
            res = process_fn(path, ra, dec)
            gti_all.extend(res["gti"])
            exposure += res["exposure_s"]
            if res["quiescent"] == res["quiescent"]:  # not NaN
                qs.append(res["quiescent"])
            for n, e in enumerate(res["events"], 1):
                base = f"sw_{res['obsid']}_{name}_{n:02d}"
                triggers.append({"event_id": base + "_onset",
                                 "obsid": res["obsid"],
                                 "onset_met": e["onset_met"],
                                 "peak_met": e["peak_met"],
                                 "end_met": e["end_met"]})
                rows.append({"event_id": base + "_onset",
                             "start_met": e["onset_met"],
                             "stream": sa.STREAM_ONSET})
                rows.append({"event_id": base + "_peak",
                             "start_met": e["peak_met"],
                             "stream": sa.STREAM_PEAK})
                rows.append({"event_id": base + "_end",
                             "start_met": e["end_met"],
                             "stream": sa.STREAM_END})
        qs.sort()
        q_med = qs[len(qs) // 2] if qs else float("nan")
        clean = q_med == q_med and q_med < CLEAN_Q_MAX
        prefix = out_dir / f"control_{name}"
        _write_fragments(rows, gti_all, target,
                         str(prefix) + "_events.csv",
                         str(prefix) + "_coverage.csv")
        with open(str(prefix) + "_triggers.json", "w") as f:
            json.dump(triggers, f, indent=2)
        summary[name] = {"ra_deg": ra, "dec_deg": dec,
                         "n_files": len(files),
                         "exposure_s": exposure,
                         "quiescent_median": q_med, "clean": clean,
                         "n_triggers": len(triggers)}
        print(f"{name}: q_med={q_med:.3f} clean={clean} "
              f"triggers={len(triggers)} exposure={exposure / 3600:.1f}h")
    with open(out_dir / "control_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    return summary


def _write_fragments(events, gti, target, events_csv, coverage_csv):
    with open(events_csv, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["target", "stream", "clock", "event_id", "start_us"])
        for e in events:
            w.writerow([target, e["stream"], sa.CLOCK, e["event_id"],
                        sa.met_to_us(e["start_met"])])
    with open(coverage_csv, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["target", "stream", "clock", "lo_us", "hi_us"])
        for s in sa.STREAMS:
            for _, _, _, lo, hi in sa.gti_to_coverage_rows(gti, target,
                                                           s, sa.CLOCK):
                w.writerow([target, s, sa.CLOCK, lo, hi])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cache")
    ap.add_argument("out")
    ns = ap.parse_args(argv)
    run_control(ns.cache, ns.out)


if __name__ == "__main__":
    main()
