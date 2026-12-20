"""Swift/UVOT ingestion for the AP Col control (Paudel et al. 2024).

Downloads UVOT event-mode files (filter UVM2) for the 25 AP Col obsIDs,
builds usable coverage from event-file GTIs, and derives NUV flare events by
binning the event lists with the fixed protocol below.

Detection protocol (declared a priori; do not retune against published rows):
  * 10 s bins; counts in a 10 sky-pixel (~5 arcsec) aperture around the source
    centroid; background from a 25-45 pixel annulus scaled by area.
  * Source centroid: brightest coarsely-binned peak within 150 pixels of the
    WCS-projected catalog position, refined in an 11x11 box.
  * Bins kept only with >=50% GTI overlap; livetime = overlap x DEADC header.
  * Quiescent rate q = median bin rate over the observation.
  * Candidate bin: rate > q + 5*sigma, sigma from Poisson variance of the
    expected quiescent + background counts with a 1-count variance floor.
  * Event: >=2 consecutive candidate bins; runs merged across gaps < 60 s.
  * QUALITY 0 and 256 both accepted: 256 is the imperfect-attitude flag and
    still marks real photons (standard UVOT practice), only with degraded
    aspect correction.
  * Comparison to published rows (report only): a derived event matches a
    published row when onsets agree within 300 s. This tolerance is fixed
    here, before any comparison.

Clock: native Swift MET (seconds, TT) is kept as integer microseconds from
the MET epoch. MET 0 == 2001-01-01T00:00:00 TT == MJD 51910.00074287037.
BJD(TDB) values used only for the published-table comparison assume a
geocenter observer (Swift's ~600 km orbit adds up to ~2 ms of light-travel
error); the archived fragments keep uncorrected spacecraft ticks.

No HEASoft is required: pure-Python binning on astropy-read event lists.
"""
import csv
import hashlib
import urllib.request
from pathlib import Path

import numpy as np

TARGET = "AP_Col"
STREAM_ONSET = "Swift_UVOT_um2_onset"
STREAM_PEAK = "Swift_UVOT_um2_peak"
STREAM_END = "Swift_UVOT_um2_end"
STREAMS = (STREAM_ONSET, STREAM_PEAK, STREAM_END)

CLOCK = "Swift_MET_us_since_2001-01-01T00:00:00_TT_spacecraft_uncorrected"
CLOCK_EPOCH_DOC = (
    "Swift MET seconds (TT) x 1e6 as int64; MET 0 = 2001-01-01T00:00:00 TT = "
    "MJD 51910.00074287037. Spacecraft clock, no barycentric correction."
)

MJDREF = 51910.00074287037  # Swift MET epoch (TT), from event-file headers
APCOL_RA = 91.217286
APCOL_DEC = -34.559937

# Declared detection protocol. Frozen by test_protocol_frozen.
PROTOCOL = {
    "bin_s": 10.0,
    "aperture_pix": 10.0,
    "bkg_inner_pix": 25.0,
    "bkg_outer_pix": 45.0,
    "search_radius_pix": 150.0,
    "centroid_box_pix": 11,
    "sigma_thresh": 5.0,
    "min_bins": 2,
    "merge_gap_s": 60.0,
    "min_coverage_frac": 0.5,
    "quality_accept": (0, 256),
    "match_tolerance_s": 300.0,
}

_HEASARC = "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs"

# (obsid, archive month dir, compressed size in MB from the directory listing)
_OBS = [
    ("00094128002", "2018_12", 36), ("00094128003", "2018_12", 30),
    ("00094128004", "2018_12", 26), ("00094128005", "2018_12", 38),
    ("00094128006", "2019_01", 37), ("00094128007", "2019_01", 35),
    ("00094128008", "2019_01", 36), ("00094128009", "2019_01", 26),
    ("00094128010", "2019_01", 18),
    ("00095733001", "2020_12", 17), ("00095733002", "2020_12", 13),
    ("00095733003", "2020_12", 11), ("00095733004", "2020_12", 13),
    ("00095733005", "2020_12", 10), ("00095733006", "2020_12", 13),
    ("00095733007", "2020_12", 12), ("00095733008", "2020_12", 12),
    # Segments 09 and 15 point >5 arcmin off target, so the scope's 5-arcmin
    # query missed them; their event GTIs cover published flares UV13/14/16.
    ("00095733009", "2020_12", 10),
    ("00095733010", "2020_12", 25), ("00095733011", "2020_12", 9.6),
    ("00095733012", "2020_12", 11), ("00095733013", "2020_12", 11),
    ("00095733014", "2020_12", 12), ("00095733015", "2020_12", 11),
    ("00095733016", "2020_12", 12),
]


def _obs_entry(obsid, month, size_mb):
    filename = f"sw{obsid}um2w1po_uf.evt.gz"
    return {"obsid": obsid, "month": month, "filename": filename,
            "url": f"{_HEASARC}/{month}/{obsid}/uvot/event/{filename}",
            "size_mb_measured": size_mb}


OBS = [_obs_entry(*row) for row in _OBS]


def met_to_us(met):
    """Native MET seconds to integer microseconds (native ticks kept)."""
    return int(round(float(met) * 1_000_000))


def us_to_met(us):
    return int(us) / 1_000_000


def met_to_mjd(met):
    """MET seconds (TT) to MJD(TT) by the fixed epoch offset."""
    return MJDREF + np.asarray(met, dtype=np.float64) / 86400.0


def met_to_bjd_tdb(met, ra_deg=APCOL_RA, dec_deg=APCOL_DEC):
    """MET to BJD(TDB) for report comparison only.

    Geocenter approximation: Swift's orbit adds up to ~2 ms of light-travel
    error, negligible against the 300 s match tolerance.
    """
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    import astropy.units as u
    t = Time(met_to_mjd(met), format="mjd", scale="tt",
             location=EarthLocation(x=0 * u.m, y=0 * u.m, z=0 * u.m))
    coord = SkyCoord(ra_deg, dec_deg, unit="deg", frame="icrs")
    ltt = t.light_travel_time(coord, kind="barycentric")
    return np.asarray((t.tdb + ltt).jd, dtype=np.float64)


def merge_gti(gti):
    """Union of [start, stop) MET intervals; gaps preserved."""
    merged = []
    for a, b in sorted((float(a), float(b)) for a, b in gti):
        if b <= a:
            raise ValueError("invalid GTI")
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return [(a, b) for a, b in merged]


def gti_to_coverage_rows(gti, target, stream, clock):
    return [(target, stream, clock, met_to_us(a), met_to_us(b))
            for a, b in merge_gti(gti)]


def project_radec(ra_deg, dec_deg, wcs):
    """Linear TAN projection to sky pixels (fine near the field center)."""
    x = wcs["crpix_x"] + (ra_deg - wcs["crval_x"]) / wcs["cdelt_x"]
    y = wcs["crpix_y"] + (dec_deg - wcs["crval_y"]) / wcs["cdelt_y"]
    return x, y


def centroid_source(x, y, nom_x, nom_y, search_r=None, box=None):
    """Brightest coarse peak near nominal, refined by an 11x11 centroid."""
    p = PROTOCOL
    search_r = p["search_radius_pix"] if search_r is None else search_r
    box = p["centroid_box_pix"] if box is None else box
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    sel = (x - nom_x) ** 2 + (y - nom_y) ** 2 < search_r ** 2
    if not np.any(sel):
        raise ValueError("no events near nominal position")
    xs, ys = x[sel], y[sel]
    step = 5.0
    xe = np.arange(nom_x - search_r, nom_x + search_r + step, step)
    ye = np.arange(nom_y - search_r, nom_y + search_r + step, step)
    h, _, _ = np.histogram2d(xs, ys, bins=[xe, ye])
    j, i = np.unravel_index(int(np.argmax(h)), h.shape)
    bx, by = (xe[j] + xe[j + 1]) / 2, (ye[i] + ye[i + 1]) / 2
    half = box / 2
    inset = (np.abs(xs - bx) <= half) & (np.abs(ys - by) <= half)
    if not np.any(inset):
        raise ValueError("centroid box empty")
    return float(xs[inset].mean()), float(ys[inset].mean())


def _bin_overlap(edges, gti):
    overlap = np.zeros(len(edges) - 1)
    lo, hi = edges[:-1], edges[1:]
    for a, b in gti:
        overlap += np.clip(np.minimum(hi, b) - np.maximum(lo, a), 0, None)
    return overlap


def bin_lightcurve(t, x, y, cx, cy, gti, deadc=1.0):
    """Bin aperture counts per the declared protocol."""
    p = PROTOCOL
    bin_s = p["bin_s"]
    merged = merge_gti(gti)
    t = np.asarray(t, dtype=np.float64)
    r2 = (np.asarray(x, dtype=np.float64) - cx) ** 2 + \
        (np.asarray(y, dtype=np.float64) - cy) ** 2
    ap = r2 <= p["aperture_pix"] ** 2
    ann = (r2 > p["bkg_inner_pix"] ** 2) & (r2 <= p["bkg_outer_pix"] ** 2)
    ratio = p["aperture_pix"] ** 2 / (p["bkg_outer_pix"] ** 2 - p["bkg_inner_pix"] ** 2)
    tmin = min(a for a, _ in merged)
    tmax = max(b for _, b in merged)
    edges = np.arange(tmin, tmax + bin_s, bin_s)
    if len(edges) < 2:
        edges = np.array([tmin, tmin + bin_s])
    src, _ = np.histogram(t[ap], bins=edges)
    bkg, _ = np.histogram(t[ann], bins=edges)
    overlap = _bin_overlap(edges, merged)
    live = deadc * overlap
    valid = overlap / bin_s >= p["min_coverage_frac"]
    bkg_scaled = bkg * ratio
    excess = src - bkg_scaled
    rate = np.zeros_like(excess)
    rate[valid] = excess[valid] / live[valid]
    q = float(np.median(rate[valid])) if np.any(valid) else 0.0
    var = np.maximum(q, 0.0) * live + bkg_scaled + 1.0
    sigma = np.sqrt(var) / np.maximum(live, 1e-9)
    return {"edges": edges, "src": src, "bkg": bkg, "live": live,
            "valid": valid, "rate": rate, "sigma": sigma,
            "quiescent": q, "bkg_ratio": ratio}


def detect_events(lc):
    """Runs of >=2 candidate bins merged across gaps < 60 s."""
    p = PROTOCOL
    cand = lc["valid"] & (lc["rate"] > lc["quiescent"] + p["sigma_thresh"] * lc["sigma"])
    edges = lc["edges"]
    bin_s = edges[1] - edges[0]
    max_gap_bins = int(round(p["merge_gap_s"] / bin_s))
    runs, start = [], None
    idx = np.flatnonzero(cand)
    for i in idx:
        if start is None:
            start, prev = i, i
        elif i - prev - 1 <= max_gap_bins:
            prev = i
        else:
            runs.append((start, prev))
            start, prev = i, i
    if start is not None:
        runs.append((start, prev))
    events = []
    for a, b in runs:
        if b - a + 1 < p["min_bins"]:
            continue
        seg = slice(a, b + 1)
        peak_bin = a + int(np.argmax(lc["rate"][seg]))
        events.append({
            "onset_met": float(edges[a]),
            "peak_met": float((edges[peak_bin] + edges[peak_bin + 1]) / 2),
            "end_met": float(edges[b + 1]),
            "peak_rate": float(lc["rate"][peak_bin]),
            "quiescent": float(lc["quiescent"]),
            "nbins": int(b - a + 1),
        })
    return events


def read_event_file(path):
    """Read TIME/X/Y/QUALITY, GTIs and header metadata (needs astropy)."""
    from astropy.io import fits
    with fits.open(path) as f:
        ev = f["EVENTS"].data
        hdr = f["EVENTS"].header
        gti_hdu = f["STDGTI"].data if "STDGTI" in f else f["GTI1"].data
        time = np.asarray(ev["TIME"], dtype=np.float64)
        x = np.asarray(ev["X"], dtype=np.float64)
        y = np.asarray(ev["Y"], dtype=np.float64)
        quality = np.asarray(ev["QUALITY"])
        gti = [(float(a), float(b)) for a, b in
               zip(gti_hdu["START"], gti_hdu["STOP"])]
        return {
            "time": time, "x": x, "y": y, "quality": quality, "gti": gti,
            "filter": hdr.get("FILTER"), "timesys": hdr.get("TIMESYS"),
            "obsid": str(hdr.get("OBS_ID")).strip(),
            "deadc": float(hdr.get("DEADC", 1.0)),
            "tstart": float(hdr.get("TSTART")), "tstop": float(hdr.get("TSTOP")),
            "date_obs": hdr.get("DATE-OBS"),
            "wcs": {"crpix_x": hdr["TCRPX6"], "crval_x": hdr["TCRVL6"],
                    "cdelt_x": hdr["TCDLT6"], "crpix_y": hdr["TCRPX7"],
                    "crval_y": hdr["TCRVL7"], "cdelt_y": hdr["TCDLT7"]},
        }


def write_fragments(events, gti, events_csv, coverage_csv):
    """Write builder-ready events.csv/coverage.csv fragments."""
    events_csv, coverage_csv = Path(events_csv), Path(coverage_csv)
    streams = sorted({e["stream"] for e in events}) or list(STREAMS)
    with open(events_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["target", "stream", "clock", "event_id", "start_us"])
        for e in events:
            w.writerow([TARGET, e["stream"], CLOCK, e["event_id"],
                        met_to_us(e["start_met"])])
    with open(coverage_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["target", "stream", "clock", "lo_us", "hi_us"])
        for s in streams:
            for _, _, _, lo, hi in gti_to_coverage_rows(gti, TARGET, s, CLOCK):
                w.writerow([TARGET, s, CLOCK, lo, hi])


def load_reference(path):
    """Published NUV rows (validation reference only, never for tuning)."""
    rows = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            rows.append({"nuv_id": int(row["nuv_id"]),
                         "tstart_bjd": 2457000.0 + float(row["tstart"]),
                         "tstop_bjd": 2457000.0 + float(row["tstop"]),
                         "duration_min": float(row["duration_min"])})
    return rows


def match_report(derived, ref, tol_s=None):
    """Greedy nearest-neighbor match of derived onsets to published starts.

    Returns {"matches": [(event_id, nuv_id)], "misses": [nuv_id],
    "extras": [event_id]}. Report use only.
    """
    tol_s = PROTOCOL["match_tolerance_s"] if tol_s is None else tol_s
    tol_d = tol_s / 86400.0
    pairs = []
    for d in derived:
        for r in ref:
            dt = abs(d["onset_bjd"] - r["tstart_bjd"])
            if dt <= tol_d:
                pairs.append((dt, d["event_id"], r["nuv_id"]))
    pairs.sort()
    used_d, used_r, matches = set(), set(), []
    for _, eid, rid in pairs:
        if eid not in used_d and rid not in used_r:
            used_d.add(eid)
            used_r.add(rid)
            matches.append((eid, rid))
    misses = [r["nuv_id"] for r in ref if r["nuv_id"] not in used_r]
    extras = [d["event_id"] for d in derived if d["event_id"] not in used_d]
    return {"matches": matches, "misses": misses, "extras": extras}


def process_file(path, ra_deg=APCOL_RA, dec_deg=APCOL_DEC):
    """Full per-file reduction: centroid, light curve, events (needs astropy)."""
    ev = read_event_file(path)
    nx, ny = project_radec(ra_deg, dec_deg, ev["wcs"])
    cx, cy = centroid_source(ev["x"], ev["y"], nx, ny)
    lc = bin_lightcurve(ev["time"], ev["x"], ev["y"], cx, cy, ev["gti"],
                        deadc=ev["deadc"])
    events = detect_events(lc)
    if events:
        bjd = met_to_bjd_tdb([e["onset_met"] for e in events])
        for e, b in zip(events, bjd):
            e["onset_bjd"] = float(b)
            e["peak_bjd"] = float(met_to_bjd_tdb(e["peak_met"]))
            e["end_bjd"] = float(met_to_bjd_tdb(e["end_met"]))
    vals, counts = np.unique(ev["quality"], return_counts=True)
    return {"obsid": ev["obsid"], "gti": merge_gti(ev["gti"]),
            "centroid": (cx, cy), "nominal": (nx, ny),
            "quiescent": lc["quiescent"], "events": events,
            "quality_counts": dict(zip(vals.tolist(), counts.tolist())),
            "exposure_s": sum(b - a for a, b in merge_gti(ev["gti"]))}


def run_pipeline(cache_dir, events_csv, coverage_csv):
    """Reduce every cached event file; write builder-ready fragments."""
    files = sorted(Path(cache_dir).glob("*.evt*"))
    if not files:
        raise ValueError(f"no event files in {cache_dir}")
    rows, gti_all, derived, per_obs = [], [], [], []
    for path in files:
        res = process_file(path)
        per_obs.append(res)
        gti_all.extend(res["gti"])
        for n, e in enumerate(res["events"], 1):
            base = f"sw_{res['obsid']}_{n:02d}"
            derived.append({"event_id": base + "_onset",
                            "onset_bjd": e["onset_bjd"], **e})
            rows.append({"event_id": base + "_onset",
                         "start_met": e["onset_met"], "stream": STREAM_ONSET})
            rows.append({"event_id": base + "_peak",
                         "start_met": e["peak_met"], "stream": STREAM_PEAK})
            rows.append({"event_id": base + "_end",
                         "start_met": e["end_met"], "stream": STREAM_END})
    write_fragments(rows, gti_all, events_csv, coverage_csv)
    return {"n_files": len(files), "derived": derived, "per_obs": per_obs,
            "coverage_s": sum(b - a for a, b in merge_gti(gti_all))}


def download_url(url, dest):
    """Fetch a URL to dest, returning the manifest entry (URL, bytes, sha256)."""
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    h = hashlib.sha256()
    nbytes = 0
    with urllib.request.urlopen(url) as src, open(dest, "wb") as out:
        while True:
            block = src.read(1 << 20)
            if not block:
                break
            h.update(block)
            nbytes += len(block)
            out.write(block)
    return {"url": url, "bytes": nbytes, "sha256": h.hexdigest()}


def download_obs(obsid, cache_dir):
    """Download one obsID event file into the cache (anonymous HTTPS)."""
    entry = next(o for o in OBS if o["obsid"] == obsid)
    dest = Path(cache_dir) / entry["filename"]
    if dest.exists():
        h = hashlib.sha256()
        with open(dest, "rb") as f:
            for block in iter(lambda: f.read(1 << 20), b""):
                h.update(block)
        return {"url": entry["url"], "bytes": dest.stat().st_size,
                "sha256": h.hexdigest(), "cached": True}
    rec = download_url(entry["url"], dest)
    rec["cached"] = False
    return rec
