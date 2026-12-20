"""Synthetic flare injection and recovery for the AP Col detectors.

Flares follow a fast-rise exponential-decay (FRED) profile and enter
BEFORE detection: photon-level for Swift (Poisson times, uniform disk
positions around the measured centroid, clipped to the GTI union the
same way select_photons would cut them), flux-level for TESS (added
to SAP_FLUX, detected by the unchanged detect_flares). All detector
code runs unmodified; only the input is augmented.

Amplitude grids are principled, never tuned to published flares:
peaks at k local-sigma EXCESS above quiescent (k in {3,5,8,13}
brackets the 5-sigma threshold geometrically; the quiescent itself
is already in the data, so it must not enter the peak),
durations spanning sub-bin to multi-run. Truth end is t0 + 3*tau
(95% fluence), a documented convention; threshold-crossing ends
truncate earlier by construction. Grid-setting uses each file's own
quiescent and sigma, which on flaring files includes the flare
itself (mildly conservative there); the alternative -- a global
scale -- would mislabel every file instead of one.

Matching gate: a detection confirms an injection when its onset is
within tol of t0 (Swift 60 s; TESS 3 cadences). A detection that also
sits within tol of a BASELINE (pre-injection) detection is ambiguous,
not a hit: real flares must not inflate recovery. Sites are cleared
of baseline detections, spaced to avoid merging, and every injection
records its distance to the nearest coverage edge.

Usage (from work/sky-overlap):
  ../.venv/bin/python -B inject.py swift ../cache/swift rec_swift.csv --seed 7
  ../.venv/bin/python -B inject.py tess ../cache/tess rec_tess.csv --seed 7 \\
      --scope scope/apcol-scope.json
  ../.venv/bin/python -B inject.py summarize rec_swift.csv
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import swift_apcol as sa
import tess_apcol as ta

SWIFT_TOL_S = 60.0
SWIFT_KS = (3.0, 5.0, 8.0, 13.0)
SWIFT_TAUS = (20.0, 60.0, 180.0)
SWIFT_GAP_CELLS = ((5.0, 60.0), (13.0, 60.0))
TESS_KS = (3.0, 5.0, 8.0, 13.0)
TESS_TAUS = (30.0, 120.0, 480.0)
TESS_GAP_CELLS = ((5.0, 120.0), (13.0, 120.0))
TRUTH_END_TAUS = 3.0

LEDGER_FIELDS = ["side", "stream", "trial", "file", "flare_id",
                 "t0_native", "peak_k", "peak_abs", "tau_s",
                 "placement", "gap_dist_s", "status", "onset_err_s",
                 "end_err_s", "matched_id"]


def fred_times(rng, t0, peak_cps, tau):
    """Poisson photon times for a FRED flare (instant rise, exp decay)."""
    n = rng.poisson(max(peak_cps * tau, 0.0))
    if n <= 0:
        return np.zeros(0)
    return t0 - tau * np.log1p(-rng.uniform(0, 1, n))


def fred_flux(times, t0, peak_flux, tau):
    """FRED flux increment; times, t0 and tau share one time unit."""
    dt = np.asarray(times, dtype=np.float64) - t0
    out = np.zeros_like(dt)
    pos = dt >= 0
    out[pos] = peak_flux * np.exp(-dt[pos] / tau)
    return out


def gap_distance(t0, intervals):
    """Distance from t0 to the nearest interval edge; 0 outside."""
    best = None
    for a, b in intervals:
        if a <= t0 <= b:
            d = min(t0 - a, b - t0)
            best = d if best is None else min(best, d)
    return float(best) if best is not None else 0.0


def quiet_sites(rng, intervals, exclude, n, spacing, margin):
    """t0 sites inside coverage, clear of edges/exclusions/each other."""
    iv = sorted((float(a), float(b)) for a, b in intervals if b > a)
    total = sum(b - a for a, b in iv)
    if total <= 0:
        return []
    excl = [float(e) for e in exclude]
    sites = []
    for _ in range(1000 * max(n, 1)):
        if len(sites) >= n:
            break
        pick = rng.uniform(0, total)
        for a, b in iv:
            if pick < b - a:
                s = a + pick
                break
            pick -= b - a
        if gap_distance(s, iv) < margin:
            continue
        if any(abs(s - e) < margin for e in excl):
            continue
        if any(abs(s - q) < spacing for q in sites):
            continue
        sites.append(s)
    return sorted(sites)


def thin_sites(sites, min_sep):
    """Greedily drop sites closer than min_sep to an earlier one."""
    kept = []
    for s in sorted(sites):
        if all(abs(s - q) >= min_sep for q in kept):
            kept.append(s)
    return kept


def trial_batches(sites, max_per):
    """Deal sorted sites round-robin into trials of at most max_per.

    Round-robin keeps same-trial spacing at least as wide as the
    input spacing while capping simultaneous flares (crowded trials
    would bias the quiescent median and sigma).
    """
    sites = sorted(sites)
    if not sites:
        return []
    n = (len(sites) + max_per - 1) // max_per
    return [[s for i, s in enumerate(sites) if i % n == b]
            for b in range(n)]


def near_gap_sites(rng, intervals, deltas, jitter):
    """(t0, edge) at fixed offsets inside each interval edge.

    t0 carries uniform jitter in [-jitter, +jitter] (sampling phase
    must stay random: phase-locked sites would bias recovery where
    the flare duration is near the sampling). Sites jittered outside
    coverage are dropped, so every trial probes the detector, not
    the coverage fraction.
    """
    out = []
    for a, b in intervals:
        for d in deltas:
            for s in (a + d, b - d):
                if not a < s < b:
                    continue
                t0 = s + rng.uniform(-jitter, jitter)
                if a <= t0 <= b:
                    out.append((t0, a if s == a + d else b))
    return sorted(out)


def match_injections(detections, baseline, truth, tol):
    """Match detections to injected truth with a baseline veto.

    detections/baseline: {"onset","end","id"} in common units.
    truth: {"t0","tau","id"}. A detection within tol of t0 confirms the
    injection unless it is also within tol of a baseline onset
    (ambiguous: a real event, not recovery). End error is measured
    against t0 + 3*tau.
    """
    rows = []
    for t in truth:
        cands = [d for d in detections if abs(d["onset"] - t["t0"]) <= tol]
        if not cands:
            rows.append({"id": t["id"], "status": "miss",
                         "onset_err": "", "end_err": "", "matched_id": ""})
            continue
        best = min(cands, key=lambda d: abs(d["onset"] - t["t0"]))
        if any(abs(best["onset"] - b["onset"]) <= tol for b in baseline):
            rows.append({"id": t["id"], "status": "ambiguous",
                         "onset_err": "", "end_err": "",
                         "matched_id": best["id"]})
            continue
        rows.append({"id": t["id"], "status": "hit",
                     "onset_err": best["onset"] - t["t0"],
                     "end_err": best["end"] - (t["t0"] + TRUTH_END_TAUS * t["tau"]),
                     "matched_id": best["id"]})
    return rows


def swift_excess_peak(sig, k):
    """Injected Swift peak rate for grid point k: excess over quiescent.

    Takes sigma only -- quiescent is deliberately not a parameter, so
    adding it twice (once in the data, once in the injection) is
    unrepresentable. The TESS side uses k*sig0 the same way.
    """
    return k * sig


def swift_trial(t, x, y, gti, deadc, cx, cy, injections):
    """Bin + detect photons augmented with FRED injections.

    injections: (t0, peak_cps, tau, rng) with peak_cps the EXCESS rate
    above quiescent: synthetic photons are added on top of data that
    already contains q. They fall in a uniform disk of aperture radius
    around the measured centroid and are clipped to the GTI union
    (what selection would keep). Returns the event list plus
    quiescent, typical per-bin sigma and the injected photon count.
    """
    t = np.asarray(t, dtype=np.float64)
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    ap = sa.PROTOCOL["aperture_pix"]
    n_inj = 0
    for t0, peak, tau, rng in injections:
        ts = fred_times(rng, t0, peak, tau)
        ts = ts[sa.photon_inside_gti(ts, gti)]
        n_inj += len(ts)
        r = ap * np.sqrt(rng.uniform(0, 1, len(ts)))
        th = rng.uniform(0, 2 * np.pi, len(ts))
        t = np.concatenate([t, ts])
        x = np.concatenate([x, cx + r * np.cos(th)])
        y = np.concatenate([y, cy + r * np.sin(th)])
    lc = sa.bin_lightcurve(t, x, y, cx, cy, gti, deadc=deadc)
    sig = float(np.median(lc["sigma"][lc["valid"]])) \
        if np.any(lc["valid"]) else float("nan")
    return {"events": sa.detect_events(lc), "quiescent": lc["quiescent"],
            "sigma_typ": sig, "n_injected": n_inj}


def tess_sigma0(flux, window=91):
    """Robust per-point sigma of clean flux (grid-setting only).

    window defaults to the 120 s protocol detrend width; pass the
    20 s width for short-cadence files.
    """
    flux = np.asarray(flux, dtype=np.float64)
    w = min(int(window) | 1, (len(flux) | 1))
    resid = flux - ta.rolling_median(flux, w)
    return 1.4826 * float(np.median(np.abs(resid - np.median(resid))))


def tess_trial(time, flux, good, cadence_sec, cadence_no, injections):
    """Detect flares on flux augmented with FRED injections.

    injections: (t0_btjd, peak_flux, tau_s). Runs the unchanged
    detect_flares.
    """
    flux = np.asarray(flux, dtype=np.float64)
    time = np.asarray(time, dtype=np.float64)
    for t0, peak, tau in injections:
        flux = flux + fred_flux((time - t0) * 86400.0, 0.0, peak, tau)
    good = np.asarray(good)
    return ta.detect_flares(time, flux, good, cadence_sec,
                            cadence_no=cadence_no)


def run_swift(cache_dir, out_csv, seed, ks=SWIFT_KS, taus=SWIFT_TAUS,
              sites_per_cell=6, screen="inclusive"):
    """Inject into every cached Swift file; write the recovery ledger."""
    from astropy.io import fits  # noqa: F401 (ensures FITS backend present)
    files = sorted(Path(cache_dir).glob("*.evt*"))
    if not files:
        raise ValueError(f"no event files in {cache_dir}")
    rows = []
    fid = 0
    for fi, path in enumerate(files):
        ev = sa.read_event_file(path)
        if screen == "mission":
            gti = sa.reconstruct_screen_gti(ev["time"], ev["quality"],
                                            ev["gti"])
            accept = (0,)
        else:
            gti, accept = ev["gti"], None
        t, x, y = sa.select_photons(ev["time"], ev["x"], ev["y"],
                                    ev["quality"], gti, accept=accept)
        mjd = sa.met_to_mjd_utc(ev["tstart"], ev["utcfinit"])
        nx, ny = sa.project_radec(sa.APCOL_RA, sa.APCOL_DEC, ev["wcs"],
                                  mjd)
        if not len(t):
            continue
        cx, cy = sa.centroid_source(x, y, nx, ny)
        base = swift_trial(t, x, y, gti, ev["deadc"], cx, cy, [])
        q, sig = base["quiescent"], base["sigma_typ"]
        if not np.isfinite(sig):
            continue
        bl = [{"onset": e["onset_met"], "end": e["end_met"],
               "id": f"base{k}"} for k, e in enumerate(base["events"])]
        excl = [e["onset_met"] for e in base["events"]]
        used = sa.merge_gti(gti)
        # Placement and photon draws use independent streams, so the
        # site sequence never shifts when the peak scale changes.
        place_rng = np.random.default_rng([seed, fi, 0])
        phot_rng = np.random.default_rng([seed, fi, 1])
        for k in ks:
            for tau in taus:
                sites = quiet_sites(place_rng, used, excl, sites_per_cell,
                                    max(600.0, 10 * tau), 300.0)
                for bno, batch in enumerate(trial_batches(sites, 6)):
                    trial = f"{path.name}:q{k:g}/{tau:g}s/b{bno}"
                    inj = [(s, swift_excess_peak(sig, k), tau, phot_rng)
                           for s in batch]
                    det = swift_trial(t, x, y, gti, ev["deadc"], cx, cy,
                                      inj)["events"]
                    dd = [{"onset": e["onset_met"], "end": e["end_met"],
                           "id": f"d{j}"} for j, e in enumerate(det)]
                    truth = [{"t0": s, "tau": tau, "id": f"f{fid + j}"}
                             for j, s in enumerate(batch)]
                    for tr, m in zip(truth,
                                     match_injections(dd, bl, truth,
                                                      SWIFT_TOL_S)):
                        fid += 1
                        rows.append(_ledger(
                            "swift", sa.STREAM_ONSET, trial, path.name,
                            tr, k, swift_excess_peak(sig, k), tau, "quiet",
                            gap_distance(tr["t0"], used), m))
        for k, tau in SWIFT_GAP_CELLS:
            sites = thin_sites([s for s, _ in near_gap_sites(
                place_rng, used, [20.0, 60.0], 5.0)], max(120.0, 3 * tau))
            for bno, batch in enumerate(trial_batches(sites, 6)):
                trial = f"{path.name}:g{k:g}/{tau:g}s/b{bno}"
                inj = [(s, swift_excess_peak(sig, k), tau, phot_rng)
                       for s in batch]
                det = swift_trial(t, x, y, gti, ev["deadc"], cx, cy,
                                  inj)["events"]
                dd = [{"onset": e["onset_met"], "end": e["end_met"],
                       "id": f"d{j}"} for j, e in enumerate(det)]
                truth = [{"t0": s, "tau": tau, "id": f"f{fid + j}"}
                         for j, s in enumerate(batch)]
                for tr, m in zip(truth, match_injections(dd, bl, truth,
                                                         SWIFT_TOL_S)):
                    fid += 1
                    rows.append(_ledger(
                        "swift", sa.STREAM_ONSET, trial, path.name, tr,
                        k, swift_excess_peak(sig, k), tau, "near-gap",
                        gap_distance(tr["t0"], used), m))
    _write_ledger(out_csv, rows)
    return rows


def run_tess(cache_dir, out_csv, seed, scope_path=None, ks=TESS_KS,
             taus=TESS_TAUS, sites_per_cell=24):
    """Inject into cached TESS files; write the recovery ledger."""
    cache_dir = Path(cache_dir)
    if scope_path is not None:
        import json
        needed = json.loads(Path(scope_path).read_text())["tess"]["needed"]
        files = [needed[k] for k in sorted(needed)]
    else:
        files = sorted(p.name for p in cache_dir.glob("*.fits"))
    rows = []
    fid = 0
    for fi, name in enumerate(files):
        lc = ta.read_lightcurve(cache_dir / name)
        fast = lc["cadence_sec"] < 60.0
        window = ta.DETREND_WINDOW_20S if fast else ta.DETREND_WINDOW_120S
        good = ta.good_mask(lc["time"], lc["flux"], lc["quality"])
        idx = np.flatnonzero(good)
        segs = ta.gap_segments(idx, lc["time"], lc["timedel_days"],
                               lc["cadence_no"])
        iv = [(float(lc["time"][idx[a]]), float(lc["time"][idx[b - 1]]))
              for a, b in segs]
        base = tess_trial(lc["time"], lc["flux"], good, lc["cadence_sec"],
                          lc["cadence_no"], [])
        bl = [{"onset": ta.us_to_btjd(e["start_us"]),
               "end": ta.us_to_btjd(e["end_us"]), "id": f"base{k}"}
              for k, e in enumerate(base)]
        excl = [b["onset"] for b in bl]
        sig0 = tess_sigma0(lc["flux"][good],
                           min(window, (int(good.sum()) | 1)))
        tol = 3 * lc["cadence_sec"] / 86400.0
        margin = tol + 600.0 / 86400.0
        frng = np.random.default_rng([seed, fi])
        stream = ta.STREAM_20S if fast else ta.STREAM_120S
        for k in ks:
            for tau in taus:
                sites = quiet_sites(frng, iv, excl, sites_per_cell,
                                    max(1800.0, 10 * tau) / 86400.0,
                                    margin)
                for bno, batch in enumerate(trial_batches(sites, 6)):
                    trial = f"{name}:q{k:g}/{tau:g}s/b{bno}"
                    inj = [(s, k * sig0, tau) for s in batch]
                    det = tess_trial(lc["time"], lc["flux"], good,
                                     lc["cadence_sec"], lc["cadence_no"],
                                     inj)
                    dd = [{"onset": ta.us_to_btjd(e["start_us"]),
                           "end": ta.us_to_btjd(e["end_us"]),
                           "id": f"d{j}"} for j, e in enumerate(det)]
                    truth = [{"t0": s, "tau": tau / 86400.0,
                              "id": f"f{fid + j}"}
                             for j, s in enumerate(batch)]
                    for tr, m in zip(truth, match_injections(dd, bl,
                                                             truth, tol)):
                        fid += 1
                        m = _to_seconds(m)
                        rows.append(_ledger("tess", stream, trial, name,
                                            tr, k, k * sig0, tau, "quiet",
                                            gap_distance(tr["t0"], iv)
                                            * 86400.0, m))
        for k, tau in TESS_GAP_CELLS:
            sites = []
            half = 0.5 * lc["cadence_sec"] / 86400.0
            for a, b in segs:
                if b - a >= 10:
                    lo, hi = float(lc["time"][idx[a]]), \
                        float(lc["time"][idx[b - 1]])
                    for s in (float(lc["time"][idx[a]]),
                              float(lc["time"][idx[a + 1]]),
                              float(lc["time"][idx[b - 2]]),
                              float(lc["time"][idx[b - 1]])):
                        t0 = s + frng.uniform(-half, half)
                        if lo <= t0 <= hi:
                            sites.append(t0)
            sites = thin_sites(sites, max(1800.0, 10 * tau) / 86400.0)
            for bno, batch in enumerate(trial_batches(sites, 24)):
                trial = f"{name}:g{k:g}/{tau:g}s/b{bno}"
                inj = [(s, k * sig0, tau) for s in batch]
                det = tess_trial(lc["time"], lc["flux"], good,
                                 lc["cadence_sec"], lc["cadence_no"], inj)
                dd = [{"onset": ta.us_to_btjd(e["start_us"]),
                       "end": ta.us_to_btjd(e["end_us"]), "id": f"d{j}"}
                      for j, e in enumerate(det)]
                truth = [{"t0": s, "tau": tau / 86400.0,
                          "id": f"f{fid + j}"}
                         for j, s in enumerate(batch)]
                for tr, m in zip(truth, match_injections(dd, bl, truth,
                                                         tol)):
                    fid += 1
                    m = _to_seconds(m)
                    rows.append(_ledger("tess", stream, trial, name, tr,
                                        k, k * sig0, tau, "near-gap",
                                        gap_distance(tr["t0"], iv)
                                        * 86400.0, m))
    _write_ledger(out_csv, rows)
    return rows


def _to_seconds(m):
    return {**m, "onset_err": m["onset_err"] * 86400.0
            if m["onset_err"] != "" else "",
            "end_err": m["end_err"] * 86400.0
            if m["end_err"] != "" else ""}


def _ledger(side, stream, trial, fname, truth, k, peak_abs, tau,
            placement, gap_d, m):
    return {"side": side, "stream": stream, "trial": trial,
            "file": fname, "flare_id": truth["id"],
            "t0_native": repr(truth["t0"]), "peak_k": str(k),
            "peak_abs": repr(peak_abs), "tau_s": str(tau),
            "placement": placement, "gap_dist_s": f"{gap_d:.1f}",
            "status": m["status"],
            "onset_err_s": "" if m["onset_err"] == ""
            else f"{m['onset_err']:.1f}",
            "end_err_s": "" if m["end_err"] == ""
            else f"{m['end_err']:.1f}",
            "matched_id": m["matched_id"]}


def _write_ledger(out_csv, rows):
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=LEDGER_FIELDS,
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {len(rows)} injections -> {out_csv}")


def summarize(ledger_csv):
    """Recovery by (peak, duration, placement) + onset/end error stats."""
    with open(ledger_csv, newline="") as f:
        rows = list(csv.DictReader(f))
    groups = {}
    for r in rows:
        key = (r["stream"], r["peak_k"], r["tau_s"], r["placement"])
        g = groups.setdefault(key, {"n": 0, "hit": 0, "amb": 0,
                                    "on": [], "end": []})
        g["n"] += 1
        if r["status"] == "hit":
            g["hit"] += 1
            g["on"].append(float(r["onset_err_s"]))
            g["end"].append(float(r["end_err_s"]))
        elif r["status"] == "ambiguous":
            g["amb"] += 1
    print(f"{'stream':>16} {'k':>5} {'tau':>7} {'place':>8} {'n':>4} "
          f"{'rec':>4} {'frac':>5} {'on_bias':>7} {'on_scat':>7} "
          f"{'end_bias':>8}")
    out = {}
    for key in sorted(groups, key=lambda t: (t[0], t[3], float(t[1]),
                                             float(t[2]))):
        g = groups[key]
        n, h = g["n"], g["hit"]
        frac = h / n if n else float("nan")
        on = np.array(g["on"])
        end = np.array(g["end"])
        ob = float(np.mean(on)) if len(on) else float("nan")
        os = float(np.std(on)) if len(on) else float("nan")
        eb = float(np.mean(end)) if len(end) else float("nan")
        print(f"{key[0]:>16} {key[1]:>5} {key[2]:>7} {key[3]:>8} "
              f"{n:>4} {h:>4} {frac:>5.2f} {ob:>7.1f} {os:>7.1f} "
              f"{eb:>8.1f}")
        out[key] = {"n": n, "hit": h, "ambiguous": g["amb"],
                    "frac": frac, "on_bias": ob, "on_scatter": os,
                    "end_bias": eb}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    subs = ap.add_subparsers(dest="cmd", required=True)
    p = subs.add_parser("swift")
    p.add_argument("cache")
    p.add_argument("out")
    p.add_argument("--seed", type=int, default=7)
    p.add_argument("--screen", default="inclusive")
    p = subs.add_parser("tess")
    p.add_argument("cache")
    p.add_argument("out")
    p.add_argument("--seed", type=int, default=7)
    p.add_argument("--scope", default=None)
    p = subs.add_parser("summarize")
    p.add_argument("ledger")
    ns = ap.parse_args(argv)
    if ns.cmd == "swift":
        run_swift(ns.cache, ns.out, ns.seed, screen=ns.screen)
    elif ns.cmd == "tess":
        run_tess(ns.cache, ns.out, ns.seed, scope_path=ns.scope)
    else:
        summarize(ns.ledger)


if __name__ == "__main__":
    main()
