"""TESS half of the AP Col control: download SPOC lightcurves, build coverage,
derive flare events, emit index fragments. No Swift handling here.

Native clock is preserved end to end: the TIME column is already BTJD
(BJD - 2457000, TDB, barycentric-corrected by the SPOC pipeline), and
fragments store integer microseconds of that same BTJD day count.
No conversion to UTC, MJD, or any other scale is applied.

Detection protocol (DECLARED before any comparison with published rows;
committed frozen -- never retune these to match the reference):
  flux column ...... SAP_FLUX (preserves flare amplitudes; PDCSAP can
                     suppress them; our own detrending removes systematics)
  detrend .......... rolling median, ~3 h window (91 samples at 120 s,
                     541 samples at 20 s), computed on good cadences only
  threshold ........ residual > 5.0 * robust sigma, robust sigma =
                     1.4826 * MAD of the detrended good residuals
  min duration ..... >= 2 consecutive good cadences above threshold
                     at 120 s; >= 3 at 20 s (single-cadence spikes rejected)
  quality .......... strict: QUALITY == 0 only
  coverage gaps .... a block splits when consecutive good cadences are
                     more than 3.0x the nominal cadence apart

Usage:
  python3 -B tess_apcol.py download scope/apcol-scope.json ../cache/tess
  python3 -B tess_apcol.py process ../cache/tess tess_fragments
  python3 -B tess_apcol.py compare tess_fragments reference/paudel_apcol_tess.csv
"""
import argparse
import csv
import hashlib
import json
import sys
import urllib.request
from decimal import Decimal
from pathlib import Path

import numpy as np

TARGET = "AP_Col"
STREAM_120S = "TESS_SPOC_120s"
STREAM_20S = "TESS_SPOC_20s"

# Explicit clock label: unique to scale, origin, and applied corrections.
CLOCK = "TESS_SPOC_BTJD_TDB_barycentric"
CLOCK_INFO = {
    "scale": "TDB",
    "origin": "BTJD = BJD - 2457000",
    "corrections": "barycentric light-travel correction applied by the "
                   "SPOC pipeline (direction-specific, per target)",
    "source_column": "TIME of the SPOC lightcurve FITS files",
    "timestamp_convention": "TIMEPIXR = 0.5 (TIME stamps the bin center; "
                            "asserted per file); bin edges from TIMEDEL",
    "storage": "signed int64 microseconds of the native BTJD day count",
}

# ---- Declared detection protocol (frozen; see module docstring) ----
FLUX_COLUMN = "SAP_FLUX"
DETREND_DESCRIPTION = "rolling median, ~3 h window, good cadences only"
DETREND_WINDOW_120S = 91
DETREND_WINDOW_20S = 541
SIGMA_THRESHOLD = 5.0
MIN_POINTS_120S = 2
MIN_POINTS_20S = 3
GAP_SPLIT_FACTOR = 3.0

MAST_DOWNLOAD = ("https://mast.stsci.edu/api/v0.1/Download/file"
                 "?uri=mast:TESS/product/")
US_PER_DAY = Decimal(86_400_000_000)


def btjd_to_us(day):
    """Native BTJD days -> int microseconds (Decimal; float64 lacks the
    resolution at BTJD ~2000)."""
    return int(Decimal(str(day)) * US_PER_DAY)


def us_to_btjd(us):
    return float(Decimal(us) / US_PER_DAY)


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _manifest_entry(cache_dir, filename):
    """Expected download record from a previous manifest, or None."""
    try:
        with open(Path(cache_dir) / "manifest.json") as f:
            manifest = json.load(f)
    except (OSError, ValueError):
        return None
    for m in manifest.get("files", []):
        if m.get("filename") == filename:
            return m
    return None


def _cache_matches_manifest(dest, url, cache_dir):
    """True when the cached file agrees with the previous manifest.

    A missing manifest (or entry) keeps the old accept behavior; a
    present entry with a different URL, size or sha256 forces a
    re-download instead of trusting a stale file.
    """
    expected = _manifest_entry(cache_dir, dest.name)
    if expected is None:
        return True
    if expected.get("url") != url:
        return False
    if dest.stat().st_size != expected.get("bytes"):
        return False
    return sha256_of(dest) == expected.get("sha256")


def download_needed(scope_path, cache_dir):
    """Fetch the SPOC files named in the scope manifest (anonymous MAST
    download) and write a manifest of URL, bytes, sha256. Returns it."""
    scope = json.loads(Path(scope_path).read_text())
    needed = scope["tess"]["needed"]
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    manifest = {"target": scope["target"], "tic": scope.get("tic"),
                "clock": scope["tess"].get("clock"), "files": []}
    for key in sorted(needed):
        filename = needed[key]
        url = MAST_DOWNLOAD + filename
        dest = cache_dir / filename
        if not dest.exists() or not _cache_matches_manifest(dest, url,
                                                             cache_dir):
            import os
            import tempfile
            req = urllib.request.Request(url, headers={"User-Agent":
                                                         "sky-overlap/1.0"})
            fd, tmp = tempfile.mkstemp(dir=cache_dir,
                                       prefix=dest.name + ".part")
            try:
                with urllib.request.urlopen(req, timeout=300) as resp, \
                        open(fd, "wb") as out:
                    while True:
                        block = resp.read(1 << 20)
                        if not block:
                            break
                        out.write(block)
                    out.flush()
                    os.fsync(out.fileno())
                os.replace(tmp, dest)
            except BaseException:
                try:
                    os.unlink(tmp)
                except OSError:
                    pass
                raise
        entry = {"key": key, "filename": filename, "url": url,
                 "bytes": dest.stat().st_size, "sha256": sha256_of(dest)}
        manifest["files"].append(entry)
    import os
    import tempfile
    fd, tmp = tempfile.mkstemp(dir=cache_dir, prefix="manifest.json.part")
    try:
        with open(fd, "w") as f:
            json.dump(manifest, f, indent=2)
            f.write("\n")
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, cache_dir / "manifest.json")
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise
    return manifest


def read_lightcurve(path):
    """Read TIME/FLUX/QUALITY from a SPOC lightcurve FITS file.

    astropy is used for FITS I/O only. Returns plain NumPy arrays.
    """
    from astropy.io import fits

    with fits.open(path) as hdul:
        hdu = next(h for h in hdul
                   if getattr(h, "columns", None) is not None
                   and "TIME" in h.columns.names)
        data, header = hdu.data, hdu.header
        time = np.asarray(data["TIME"], dtype=np.float64)
        flux = np.asarray(data[FLUX_COLUMN], dtype=np.float64)
        quality = np.asarray(data["QUALITY"], dtype=np.int64)
        ticid = header.get("TICID")
        timepixr = header.get("TIMEPIXR")
        timedel_days = header.get("TIMEDEL")
        timeref = header.get("TIMEREF")
        timesys = header.get("TIMESYS")
    if timepixr is None or abs(float(timepixr) - 0.5) > 1e-9:
        raise ValueError(f"{path}: unexpected TIMEPIXR {timepixr!r}; "
                         "pipeline implements the mid-cadence convention")
    if timedel_days is None or not float(timedel_days) > 0:
        raise ValueError(f"{path}: bad TIMEDEL {timedel_days!r}; bin edges "
                         "need a positive exposure")
    if timesys != "TDB" or timeref != "SOLARSYSTEM":
        raise ValueError(f"{path}: unexpected TIMESYS/TIMEREF "
                         f"{timesys!r}/{timeref!r}; pipeline implements "
                         "TDB/SOLARSYSTEM (BTJD) only")
    dt = np.diff(time[np.isfinite(time)])
    dt = dt[dt > 0]
    cadence_sec = float(np.median(dt)) * 86400.0 if len(dt) else float("nan")
    if not np.isfinite(cadence_sec):
        raise ValueError(f"{path}: cannot determine cadence from TIME column")
    expect = float(timedel_days) * 86400.0
    if abs(cadence_sec - expect) / expect > 0.01:
        raise ValueError(f"{path}: median cadence {cadence_sec:.3f}s "
                         f"disagrees with TIMEDEL {expect:.3f}s")
    return {"time": time, "flux": flux, "quality": quality,
            "cadence_sec": cadence_sec, "ticid": ticid,
            "timepixr": 0.5, "timedel_days": timedel_days,
            "timeref": timeref, "timesys": timesys,
            "filename": Path(path).name}


def nominal_cadence_days(time):
    dt = np.diff(time[np.isfinite(time)])
    dt = dt[dt > 0]
    if not len(dt):
        raise ValueError("no finite increasing timestamps")
    return float(np.median(dt))


def good_mask(time, flux, quality):
    """Strictly usable cadences: finite TIME and flux, QUALITY == 0."""
    return (np.isfinite(time) & np.isfinite(flux) & (quality == 0))


def build_coverage(time, good, cadence_days, timepixr=0.5):
    """Half-open [lo, hi) coverage in int microseconds of native BTJD.

    TIME stamps the bin center (TIMEPIXR, asserted 0.5 on read). Each
    block covers [first center - pixr * cadence,
    last center + (1 - pixr) * cadence). A block splits at every unusable
    cadence (non-adjacent good rows) and at time gaps wider than
    GAP_SPLIT_FACTOR cadences (missing rows).
    """
    idx = np.flatnonzero(good)
    if not len(idx):
        return []
    pixr = Decimal(str(timepixr))
    cadd = Decimal(str(cadence_days))
    steps = np.diff(time[idx])
    breaks = np.flatnonzero((np.diff(idx) > 1)
                            | (steps > GAP_SPLIT_FACTOR * cadence_days))
    bounds = np.concatenate(([0], breaks + 1, [len(idx)]))
    out = []
    for a, b in zip(bounds[:-1], bounds[1:]):
        lo = btjd_to_us(Decimal(str(time[idx[a]])) - pixr * cadd)
        hi = btjd_to_us(Decimal(str(time[idx[b - 1]]))
                        + (1 - pixr) * cadd)
        out.append((lo, hi))
    return out


def rolling_median(x, window):
    w = max(int(window) | 1, 1)
    pad = w // 2
    xp = np.pad(np.asarray(x, dtype=np.float64), pad, mode="edge")
    view = np.lib.stride_tricks.sliding_window_view(xp, w)
    return np.median(view, axis=-1)


def detect_flares(time, flux, good, cadence_sec, timepixr=0.5,
                  cadence_days=None):
    """Run the declared detection protocol. Returns event dicts with
    start_us/peak_us/end_us in int microseconds of native BTJD.

    TIME stamps the bin center: onset is the first above-threshold bin's
    left edge, end the last bin's right edge, peak the peak bin's center.
    Runs never bridge time gaps (same step limit as coverage).
    """
    if cadence_days is None:
        cadence_days = cadence_sec / 86400.0
    fast = cadence_sec < 60.0
    window = DETREND_WINDOW_20S if fast else DETREND_WINDOW_120S
    min_pts = MIN_POINTS_20S if fast else MIN_POINTS_120S
    idx = np.flatnonzero(good)
    if len(idx) < window:
        return []
    fg = flux[idx]
    trend = rolling_median(fg, min(window, len(fg) | 1))
    resid = fg - trend
    med = float(np.median(trend))
    sigma = 1.4826 * float(np.median(np.abs(resid - np.median(resid))))
    if not np.isfinite(sigma) or sigma <= 0:
        return []
    above = resid > SIGMA_THRESHOLD * sigma
    pixr = Decimal(str(timepixr))
    cadd = Decimal(str(cadence_days))
    events = []
    i = 0
    while i < len(idx):
        if not above[i]:
            i += 1
            continue
        j = i
        # Consecutive in the good subseries, adjacent in the file, and
        # close in time (no bridging across missing-row gaps).
        while (j + 1 < len(idx) and above[j + 1]
               and idx[j + 1] == idx[j] + 1
               and time[idx[j + 1]] - time[idx[j]]
               <= GAP_SPLIT_FACTOR * cadence_days):
            j += 1
        if j - i + 1 >= min_pts:
            peak = i + int(np.argmax(resid[i:j + 1]))
            events.append({
                "start_us": btjd_to_us(Decimal(str(time[idx[i]]))
                                        - pixr * cadd),
                "peak_us": btjd_to_us(time[idx[peak]]),
                "end_us": btjd_to_us(Decimal(str(time[idx[j]]))
                                      + (1 - pixr) * cadd),
                "amplitude": float(resid[peak] / med) if med else float("nan"),
                "npts": int(j - i + 1),
            })
        i = j + 1
    return events


def write_fragments(events_by_stream, coverage_by_stream, out_dir):
    """Write events.csv/coverage.csv fragments matching the README schema."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ev_path, cov_path = out_dir / "events.csv", out_dir / "coverage.csv"
    with open(ev_path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["target", "stream", "clock", "event_id", "start_us"])
        n = 0
        for stream in sorted(events_by_stream):
            for k, e in enumerate(events_by_stream[stream], 1):
                n += 1
                w.writerow([TARGET, stream, CLOCK,
                            f"{stream.lower()}_{k:03d}", e["start_us"]])
    with open(cov_path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["target", "stream", "clock", "lo_us", "hi_us"])
        for stream in sorted(coverage_by_stream):
            for lo, hi in coverage_by_stream[stream]:
                w.writerow([TARGET, stream, CLOCK, lo, hi])
    return ev_path, cov_path


def process_cache(cache_dir, out_dir, scope_path=None):
    """Read cached SPOC files, derive coverage + events, write fragments."""
    cache_dir = Path(cache_dir)
    if scope_path is not None:
        needed = json.loads(Path(scope_path).read_text())["tess"]["needed"]
        files = [needed[k] for k in sorted(needed)]
    else:
        files = sorted(p.name for p in cache_dir.glob("*.fits"))
    events_by_stream, coverage_by_stream, detail = {}, {}, {}
    for name in files:
        lc = read_lightcurve(cache_dir / name)
        fast = lc["cadence_sec"] < 60.0
        stream = STREAM_20S if fast else STREAM_120S
        good = good_mask(lc["time"], lc["flux"], lc["quality"])
        cov = build_coverage(lc["time"], good, lc["timedel_days"],
                             lc["timepixr"])
        events = detect_flares(lc["time"], lc["flux"], good,
                               lc["cadence_sec"], lc["timepixr"],
                               lc["timedel_days"])
        events_by_stream.setdefault(stream, []).extend(events)
        coverage_by_stream.setdefault(stream, []).extend(cov)
        detail[name] = {
            "stream": stream, "cadence_sec": lc["cadence_sec"],
            "cadences": int(len(lc["time"])),
            "good_cadences": int(good.sum()),
            "coverage_hours": sum((hi - lo) / 3.6e9 for lo, hi in cov),
            "intervals": len(cov), "events": len(events),
            "event_peaks_btjd": [us_to_btjd(e["peak_us"]) for e in events],
        }
    for stream in events_by_stream:
        events_by_stream[stream].sort(key=lambda e: e["start_us"])
    for stream in coverage_by_stream:
        coverage_by_stream[stream].sort()
    ev_path, cov_path = write_fragments(events_by_stream,
                                        coverage_by_stream, out_dir)
    return {"events_csv": str(ev_path), "coverage_csv": str(cov_path),
            "detail": detail}


def compare_to_reference(fragments_dir, reference_csv, tolerance_s=120.0):
    """Match derived TESS events against the published TESS rows.

    Validation reference only: symmetric +/-tolerance window on START
    times, greedy nearest match. Reports hits, misses, and extra
    (false-match candidate) derived events. Both sides are BTJD-based;
    labels differ (native SPOC vs as-printed), so values are compared
    numerically here, never mixed under one index clock.
    """
    fragments_dir = Path(fragments_dir)
    derived = []
    with open(fragments_dir / "events.csv", newline="") as f:
        for row in csv.DictReader(f):
            derived.append((row["event_id"], row["stream"],
                            int(row["start_us"])))
    published = []
    with open(reference_csv, newline="") as f:
        for row in csv.DictReader(f):
            published.append((row["nuv_id"], btjd_to_us(row["tstart"])))
    tol_us = int(tolerance_s * 1e6)
    used, hits = set(), []
    for nuv_id, pref in published:
        best = None
        for k, (_, _, d) in enumerate(derived):
            if k in used:
                continue
            if abs(d - pref) <= tol_us and (
                    best is None or abs(d - pref) < abs(derived[best][2] - pref)):
                best = k
        if best is None:
            hits.append({"nuv_id": nuv_id, "match": None,
                         "offset_s": None})
        else:
            used.add(best)
            eid, stream, d = derived[best]
            hits.append({"nuv_id": nuv_id,
                         "match": f"{stream}:{eid}",
                         "offset_s": (d - pref) / 1e6})
    extras = [f"{s}:{e}" for k, (e, s, _) in enumerate(derived)
              if k not in used]
    return {"tolerance_s": tolerance_s, "published": len(published),
            "derived": len(derived), "hits": hits,
            "misses": [h["nuv_id"] for h in hits if h["match"] is None],
            "extras": extras}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="cmd", required=True)
    p = subs.add_parser("download")
    p.add_argument("scope")
    p.add_argument("cache")
    p = subs.add_parser("process")
    p.add_argument("cache")
    p.add_argument("out")
    p.add_argument("--scope", default=None)
    p = subs.add_parser("compare")
    p.add_argument("fragments")
    p.add_argument("reference")
    p.add_argument("--tolerance-s", type=float, default=120.0)
    a = parser.parse_args(argv)
    if a.cmd == "download":
        manifest = download_needed(a.scope, a.cache)
        print(json.dumps(manifest, indent=2))
    elif a.cmd == "process":
        print(json.dumps(process_cache(a.cache, a.out, a.scope), indent=2))
    else:
        print(json.dumps(compare_to_reference(a.fragments, a.reference,
                                              a.tolerance_s), indent=2))


if __name__ == "__main__":
    main(sys.argv[1:])
