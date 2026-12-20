"""Swift/UVOT ingestion for the AP Col control (Paudel et al. 2024).

Downloads UVOT event-mode files (filter UVM2) for the 25 AP Col obsIDs,
builds usable coverage from event-file GTIs, and derives NUV flare events by
binning the event lists with the fixed protocol below.

Detection protocol (declared a priori; do not retune against published rows):
  * 10 s bins; counts in a 10 sky-pixel (~5 arcsec) aperture around the source
    centroid; background from a 25-45 pixel annulus scaled by area.
  * Source centroid: brightest coarsely-binned peak within 40 pixels of the
    TAN-projected, proper-motion-propagated catalog position, refined in
    an 11x11 box. (The radius matches the demonstrated ~11 px prior
    accuracy; 150 px admits a comparably bright neighbor ~140 px away.)
  * Bins kept only with >=50% GTI overlap; livetime = overlap x DEADC header.
  * Quiescent rate q = median bin rate over the observation.
  * Candidate bin: rate > q + 5*sigma, sigma from Poisson variance of the
    expected quiescent + background counts with a 1-count variance floor.
  * Event: >=2 consecutive candidate bins; runs merged across gaps < 60 s.
  * QUALITY 0 and 256 both accepted: 256 is the production time-screen
    failure bit (the SDC filter adds 256 to events failing its GTI
    screen), not an attitude flag. The file STDGTIs admit a superset:
    on all 25 files every photon of both qualities falls inside the
    STDGTI union, so intersecting photons with the file STDGTIs keeps
    coverage exact and the 256 acceptance changes no event. The set
    stays (0, 256) as frozen; any other bits are rejected.
  * Comparison to published rows (report only): a derived event matches a
    published row when onsets agree within 300 s. This tolerance is fixed
    here, before any comparison.

Clock: native Swift MET (seconds, uncorrected spacecraft clock) is kept as
integer microseconds from the MET epoch. MET 0 == 2001-01-01T00:00:00 UTC
== MJD(TT) 51910.00074287037. The archived fragments keep these
uncalibrated spacecraft ticks.
BJD(TDB) values used only for the published-table comparison apply the
per-file UTCFINIT clock correction (MJD(UTC) = MJDREFI + (MET+UTCFINIT)
/ 86400, per the mission timing guide), convert UTC to TT/TDB, then add
barycentric light travel for a geocenter observer (Swift's ~600 km orbit
adds up to ~2 ms of light-travel error). Residual: UTCF drift within a
file plus the MOC alignment tolerance; the CALDB clock polynomial
drifts at most 2.4 ms across any of these files (~5.7 ms/day worst
rate; the suite pins TSTART and TSTOP agreement to 0.05 s), and
file-to-file UTCFINIT steps of ~0.01 s/day show the same scale.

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

CLOCK = "Swift_MET_us_since_2001-01-01T00:00:00_UTC_spacecraft_uncalibrated"
CLOCK_EPOCH_DOC = (
    "Swift MET seconds (uncorrected spacecraft clock) x 1e6 as int64; "
    "MET 0 = 2001-01-01T00:00:00 UTC = MJD(TT) 51910.00074287037. "
    "Uncalibrated spacecraft ticks; MJDREF applies to UTCF-corrected times."
)

MJDREFI = 51910.0  # Integer part of the Swift MET epoch (UTC midnight)
MJDREFF = 0.00074287037  # Fractional part: TT-UTC (64.184 s) at the epoch
APCOL_RA = 91.217286
APCOL_DEC = -34.559937
# J2000 coordinates above; proper motion from a Gaia DR3 cone match
# (G=11.11, 5.5" away, epoch 2016.0). pmra is pm_ra_cosdec.
APCOL_PMRA = 25.79  # mas/yr, cos-dec applied
APCOL_PMDEC = 343.02  # mas/yr

# Declared detection protocol. Frozen by test_protocol_frozen.
PROTOCOL = {
    "bin_s": 10.0,
    "aperture_pix": 10.0,
    "bkg_inner_pix": 25.0,
    "bkg_outer_pix": 45.0,
    "search_radius_pix": 40.0,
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


def met_to_mjd_utc(met, utcfinit):
    """Uncorrected MET seconds to MJD(UTC) via the per-file UTCFINIT.

    MJD(UTC) = MJDREFI + (MET + UTCFINIT) / 86400, per the mission timing
    guide. Requires CLOCKAPP == False files (verified per file).
    """
    return MJDREFI + (np.asarray(met, dtype=np.float64) + float(utcfinit)) / 86400.0


def met_to_bjd_tdb(met, utcfinit, ra_deg=APCOL_RA, dec_deg=APCOL_DEC):
    """MET to BJD(TDB) for report comparison only.

    Applies the UTCFINIT clock correction, converts UTC to TDB exactly
    (leap seconds included), then adds barycentric light travel for a
    geocenter observer (Swift's orbit adds up to ~2 ms of light-travel
    error, negligible against the 300 s match tolerance).
    """
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    import astropy.units as u
    t = Time(met_to_mjd_utc(met, utcfinit), format="mjd", scale="utc",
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


def reconstruct_screen_gti(time, quality, gti, gap_tol_s=None):
    """Mission time screen from the QUALITY 256 flag.

    The SDC pipeline adds 256 to photons outside its screen GTI, and
    the flag is a pure function of time on these files, so the screen
    is exactly the unflagged-photon time intervals: maximal runs of
    QUALITY 0 photons, broken by any flagged photon or by a data gap
    (no photons of either quality) wider than the gap tolerance,
    intersected with the STDGTI union.

    The default tolerance is 100x the median photon spacing with a
    2 s floor (twice the ~1 s flag granularity): a wider no-photon gap
    is impossible under Poisson fluctuation, so it marks a real
    coverage hole rather than sparse data.

    Bracketed run ends fall midway between the last good and the first
    flagged photon; unbracketed ends (data gaps) extend one microsecond
    past the last photon so the half-open edge keeps it. Re-applying
    the screen therefore keeps every Q0 photon and drops every Q256
    photon by construction.
    """
    time = np.asarray(time, dtype=np.float64)
    quality = np.asarray(quality)
    vals = set(np.unique(quality).tolist())
    if not vals <= {0, 256}:
        raise ValueError(f"unexpected QUALITY bits {vals}; screen "
                         "reconstruction needs the {0, 256} convention")
    if not len(time):
        return []
    order = np.argsort(time, kind="stable")
    ts = time[order]
    bad = quality[order] == 256
    if gap_tol_s is None:
        med_gap = float(np.median(np.diff(ts))) if len(ts) > 1 else 0.0
        gap_tol_s = max(2.0, 100.0 * med_gap)
    split = np.flatnonzero(bad[1:] | bad[:-1]
                           | (np.diff(ts) > gap_tol_s)) + 1
    bounds = np.concatenate(([0], split, [len(ts)]))
    runs = []
    for a, b in zip(bounds[:-1], bounds[1:]):
        if bad[a]:
            continue
        start = float(ts[a])
        if b < len(ts) and bad[b]:
            end = float((ts[b - 1] + ts[b]) / 2.0)
        else:
            end = float(ts[b - 1]) + 1e-6
        if end > start:
            runs.append((start, end))
    screen = []
    for a, b in runs:
        for c, d in merge_gti(gti):
            lo, hi = max(a, c), min(b, d)
            if hi > lo:
                screen.append((lo, hi))
    return merge_gti(screen)


def gti_to_coverage_rows(gti, target, stream, clock):
    return [(target, stream, clock, met_to_us(a), met_to_us(b))
            for a, b in merge_gti(gti)]


def project_radec(ra_deg, dec_deg, wcs, mjd_utc):
    """TAN-project the proper-motion-propagated position to sky pixels.

    Coordinates are J2000; they are propagated to the observation epoch
    with the Gaia proper motion before a real RA/DEC TAN transform
    (needs astropy). Residuals against measured centroids stay ~11 px
    on all 25 files; larger values indicate a wrong source or WCS.
    """
    if set(wcs) != {"crpix_x", "crval_x", "cdelt_x",
                    "crpix_y", "crval_y", "cdelt_y"}:
        raise ValueError("project_radec takes the unrotated-TAN dict only; "
                         f"got keys {sorted(wcs)}")
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    import astropy.units as u
    from astropy.wcs import WCS
    sc = SkyCoord(ra_deg, dec_deg, unit="deg", frame="icrs",
                  pm_ra_cosdec=APCOL_PMRA * u.mas / u.yr,
                  pm_dec=APCOL_PMDEC * u.mas / u.yr,
                  obstime=Time(2000.0, format="decimalyear"))
    now = sc.apply_space_motion(
        new_obstime=Time(mjd_utc, format="mjd", scale="utc"))
    w = WCS(naxis=2)
    w.wcs.crpix = [wcs["crpix_x"], wcs["crpix_y"]]
    w.wcs.crval = [wcs["crval_x"], wcs["crval_y"]]
    w.wcs.cdelt = [wcs["cdelt_x"], wcs["cdelt_y"]]
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    x, y = w.all_world2pix([[now.ra.deg, now.dec.deg]], 0)[0]
    return float(x), float(y)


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
    """Runs of >=2 consecutive candidate bins, merged across short gaps.

    A candidate bin is valid and above threshold. A run needs >=2
    consecutive candidate bins; runs merge only across observed
    (all-valid) gaps strictly shorter than 60 s. Records the
    above-threshold bin count and the elapsed duration.
    """
    p = PROTOCOL
    cand = lc["valid"] & (lc["rate"] > lc["quiescent"] + p["sigma_thresh"] * lc["sigma"])
    edges = lc["edges"]
    idx = np.flatnonzero(cand)
    if not len(idx):
        return []
    runs = []
    for group in np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1):
        if len(group) < p["min_bins"]:
            continue
        a, b = group[0], group[-1] + 1
        if runs:
            left, prev = runs[-1]
            if edges[a] - edges[prev] < p["merge_gap_s"] \
                    and lc["valid"][prev:a].all():
                runs[-1] = (left, b)
                continue
        runs.append((a, b))
    events = []
    for a, b in runs:
        seg = slice(a, b)
        peak_bin = a + int(np.argmax(lc["rate"][seg]))
        events.append({
            "onset_met": float(edges[a]),
            "peak_met": float((edges[peak_bin] + edges[peak_bin + 1]) / 2),
            "end_met": float(edges[b]),
            "peak_rate": float(lc["rate"][peak_bin]),
            "quiescent": float(lc["quiescent"]),
            "nbins": int(cand[a:b].sum()),
            "duration_s": float(edges[b] - edges[a]),
        })
    return events


def read_event_file(path):
    """Read TIME/X/Y/QUALITY, GTIs and header metadata (needs astropy).

    Fails closed on unexpected clock or GTI layout: requires CLOCKAPP ==
    False with a UTCFINIT correction, matching MJDREFI, and a STDGTI
    extension (records which GTI source was used).
    """
    from astropy.io import fits
    with fits.open(path) as f:
        ev = f["EVENTS"].data
        hdr = f["EVENTS"].header
        if hdr.get("CLOCKAPP", False):
            raise ValueError(f"{path}: CLOCKAPP is set; pipeline implements "
                             "the uncorrected-clock path only")
        if "UTCFINIT" not in hdr:
            raise ValueError(f"{path}: missing UTCFINIT clock correction")
        if float(hdr.get("MJDREFI", MJDREFI)) != MJDREFI:
            raise ValueError(f"{path}: unexpected MJDREFI "
                             f"{hdr.get('MJDREFI')}")
        if "MJDREFF" not in hdr or abs(float(hdr["MJDREFF"]) - MJDREFF) > 1e-12:
            raise ValueError(f"{path}: unexpected MJDREFF "
                             f"{hdr.get('MJDREFF')}; pipeline assumes the "
                             "TT-epoch convention")
        for key in ("TCROT6", "TCROT7", "CROTA6", "CROTA7"):
            if key in hdr and float(hdr[key]) != 0.0:
                raise ValueError(f"{path}: rotated WCS ({key}={hdr[key]}); "
                                 "pipeline implements unrotated TAN only")
        pc_expected = {(1, 6): 1.0, (2, 6): 0.0, (1, 7): 0.0, (2, 7): 1.0}
        for (i, j), want in pc_expected.items():
            got = float(hdr.get(f"TPC{i}_{j}", want))
            if got != want:
                raise ValueError(f"{path}: rotated WCS (TPC{i}_{j}={got}); "
                                 "pipeline implements unrotated TAN only")
        for key in ("TCD6_6", "TCD6_7", "TCD7_6", "TCD7_7",
                    "CD6_6", "CD6_7", "CD7_6", "CD7_7"):
            if key in hdr:
                raise ValueError(f"{path}: CD-matrix WCS ({key} present); "
                                 "pipeline implements unrotated TAN only")
        if "STDGTI" in f:
            gti_hdu, gti_source = f["STDGTI"].data, "STDGTI"
        else:
            names = [h.name for h in f]
            raise ValueError(f"{path}: no STDGTI extension (have {names})")
        time = np.asarray(ev["TIME"], dtype=np.float64)
        x = np.asarray(ev["X"], dtype=np.float64)
        y = np.asarray(ev["Y"], dtype=np.float64)
        quality = np.asarray(ev["QUALITY"])
        gti = [(float(a), float(b)) for a, b in
               zip(gti_hdu["START"], gti_hdu["STOP"])]
        return {
            "time": time, "x": x, "y": y, "quality": quality, "gti": gti,
            "gti_source": gti_source,
            "filter": hdr.get("FILTER"), "timesys": hdr.get("TIMESYS"),
            "obsid": str(hdr.get("OBS_ID")).strip(),
            "deadc": float(hdr.get("DEADC", 1.0)),
            "clockapp": bool(hdr.get("CLOCKAPP", False)),
            "utcfinit": float(hdr["UTCFINIT"]),
            "tstart": float(hdr.get("TSTART")), "tstop": float(hdr.get("TSTOP")),
            "date_obs": hdr.get("DATE-OBS"),
            "wcs": {"crpix_x": hdr["TCRPX6"], "crval_x": hdr["TCRVL6"],
                    "cdelt_x": hdr["TCDLT6"], "crpix_y": hdr["TCRPX7"],
                    "crval_y": hdr["TCRVL7"], "cdelt_y": hdr["TCDLT7"]},
        }


def photon_inside_gti(t, gti):
    """Boolean mask of photon times inside the merged GTI union."""
    t = np.asarray(t, dtype=np.float64)
    inside = np.zeros(t.shape, dtype=bool)
    for a, b in merge_gti(gti):
        inside |= (t >= a) & (t < b)
    return inside


def select_photons(time, x, y, quality, gti, accept=None):
    """Keep photons with accepted quality bits inside the GTI union.

    Both conditions are required: the declared quality set bounds detector
    artifacts and the GTI union bounds usable time. Coverage fragments
    describe exactly the kept population. Pass accept=(0,) for the
    mission-screened subset.
    """
    time = np.asarray(time, dtype=np.float64)
    ok = (np.isin(np.asarray(quality),
                  PROTOCOL["quality_accept"] if accept is None else accept)
          & photon_inside_gti(time, gti))
    return (time[ok], np.asarray(x, dtype=np.float64)[ok],
            np.asarray(y, dtype=np.float64)[ok])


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


def process_file(path, ra_deg=APCOL_RA, dec_deg=APCOL_DEC,
                 screen="inclusive"):
    """Full per-file reduction: centroid, light curve, events (needs astropy).

    Only accepted-quality photons inside the GTI union enter centroiding
    and binning. BJD values apply the per-file UTCFINIT clock correction.
    screen="mission" instead keeps QUALITY 0 photons inside the
    reconstructed mission screen (see reconstruct_screen_gti) and uses
    the screen for exposure and coverage.
    """
    if screen not in ("inclusive", "mission"):
        raise ValueError(f"unknown screen {screen!r}")
    ev = read_event_file(path)
    if screen == "mission":
        gti = reconstruct_screen_gti(ev["time"], ev["quality"], ev["gti"])
        accept = (0,)
    else:
        gti = ev["gti"]
        accept = None
    t, x, y = select_photons(ev["time"], ev["x"], ev["y"], ev["quality"],
                             gti, accept=accept)
    mjd = met_to_mjd_utc(ev["tstart"], ev["utcfinit"])
    nx, ny = project_radec(ra_deg, dec_deg, ev["wcs"], mjd)
    used = merge_gti(gti)
    info = {"mode": screen, "intervals": len(used),
            "exposure_s": sum(b - a for a, b in used)}
    if not len(t):
        vals, counts = np.unique(ev["quality"], return_counts=True)
        return {"obsid": ev["obsid"], "gti": used,
                "gti_source": ev["gti_source"],
                "centroid": (float("nan"), float("nan")),
                "nominal": (nx, ny), "quiescent": float("nan"),
                "events": [],
                "quality_counts": dict(zip(vals.tolist(), counts.tolist())),
                "n_photons": len(ev["time"]), "n_kept": 0,
                "clockapp": ev["clockapp"], "utcfinit": ev["utcfinit"],
                "exposure_s": info["exposure_s"], "screen": info}
    cx, cy = centroid_source(x, y, nx, ny)
    lc = bin_lightcurve(t, x, y, cx, cy, gti, deadc=ev["deadc"])
    events = detect_events(lc)
    if events:
        bjd = met_to_bjd_tdb([e["onset_met"] for e in events],
                             ev["utcfinit"], ra_deg, dec_deg)
        for e, b in zip(events, bjd):
            e["onset_bjd"] = float(b)
            e["peak_bjd"] = float(met_to_bjd_tdb(e["peak_met"],
                                                ev["utcfinit"],
                                                ra_deg, dec_deg))
            e["end_bjd"] = float(met_to_bjd_tdb(e["end_met"], ev["utcfinit"],
                                               ra_deg, dec_deg))
    vals, counts = np.unique(ev["quality"], return_counts=True)
    return {"obsid": ev["obsid"], "gti": used,
            "gti_source": ev["gti_source"],
            "centroid": (cx, cy), "nominal": (nx, ny),
            "quiescent": lc["quiescent"], "events": events,
            "quality_counts": dict(zip(vals.tolist(), counts.tolist())),
            "n_photons": len(ev["time"]), "n_kept": len(t),
            "clockapp": ev["clockapp"], "utcfinit": ev["utcfinit"],
            "exposure_s": info["exposure_s"], "screen": info}


def run_pipeline(cache_dir, events_csv, coverage_csv,
                 screen="inclusive"):
    """Reduce every cached event file; write builder-ready fragments.

    Also writes a small BJD sidecar next to events_csv carrying the
    corrected onset/peak/end times and per-file UTCFINIT used for the
    published comparison and joint windows. screen="mission" runs the
    mission-screened reduction (see process_file).
    """
    files = sorted(Path(cache_dir).glob("*.evt*"))
    if not files:
        raise ValueError(f"no event files in {cache_dir}")
    rows, gti_all, derived, per_obs = [], [], [], []
    for path in files:
        res = process_file(path, screen=screen)
        per_obs.append(res)
        gti_all.extend(res["gti"])
        for n, e in enumerate(res["events"], 1):
            base = f"sw_{res['obsid']}_{n:02d}"
            derived.append({"event_id": base + "_onset",
                            "obsid": res["obsid"],
                            "utcfinit": res["utcfinit"],
                            "onset_bjd": e["onset_bjd"], **e})
            rows.append({"event_id": base + "_onset",
                         "start_met": e["onset_met"], "stream": STREAM_ONSET})
            rows.append({"event_id": base + "_peak",
                         "start_met": e["peak_met"], "stream": STREAM_PEAK})
            rows.append({"event_id": base + "_end",
                         "start_met": e["end_met"], "stream": STREAM_END})
    write_fragments(rows, gti_all, events_csv, coverage_csv)
    sidecar = Path(events_csv).with_name(
        Path(events_csv).stem + "_bjd.csv")
    with open(sidecar, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["event_id", "obsid", "utcfinit_s", "onset_met",
                    "peak_met", "end_met", "onset_bjd", "peak_bjd",
                    "end_bjd", "nbins", "duration_s"])
        for d in derived:
            w.writerow([d["event_id"], d["obsid"], d["utcfinit"],
                        d["onset_met"], d["peak_met"], d["end_met"],
                        d["onset_bjd"], d["peak_bjd"], d["end_bjd"],
                        d["nbins"], d["duration_s"]])
    return {"n_files": len(files), "derived": derived, "per_obs": per_obs,
            "bjd_sidecar": str(sidecar),
            "coverage_s": sum(b - a for a, b in merge_gti(gti_all))}


def download_url(url, dest):
    """Fetch a URL to dest, returning the manifest entry (URL, bytes, sha256).

    Writes to a temporary name and renames only after the full checksum is
    known, so an interrupted file is never mistaken for a complete cache.
    """
    import os
    import tempfile
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    h = hashlib.sha256()
    nbytes = 0
    fd, tmp = tempfile.mkstemp(dir=dest.parent, prefix=dest.name + ".part")
    try:
        with urllib.request.urlopen(url, timeout=600) as src, \
                open(fd, "wb") as out:
            while True:
                block = src.read(1 << 20)
                if not block:
                    break
                h.update(block)
                nbytes += len(block)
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
    return {"url": url, "bytes": nbytes, "sha256": h.hexdigest()}


def download_all(cache_dir):
    """Fetch every OBS event file; write manifest.json; return entries."""
    import json
    import os
    import tempfile
    cache_dir = Path(cache_dir)
    manifest = []
    for o in OBS:
        rec = download_obs(o["obsid"], cache_dir)
        manifest.append({"obsid": o["obsid"], "url": rec["url"],
                         "bytes": rec["bytes"], "sha256": rec["sha256"],
                         "cached": rec["cached"]})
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


def _manifest_entry(cache_dir, obsid):
    """Expected download record from a previous manifest, or None."""
    import json
    try:
        with open(Path(cache_dir) / "manifest.json") as f:
            manifest = json.load(f)
    except (OSError, ValueError):
        return None
    if isinstance(manifest, list):
        return next((m for m in manifest if m.get("obsid") == obsid), None)
    return None


def _cache_matches_manifest(dest, entry, cache_dir):
    """True when the cached file agrees with the previous manifest.

    A missing manifest (or entry) keeps the old accept behavior; a
    present entry with a different URL, size or sha256 forces a
    re-download instead of trusting a stale file.
    """
    expected = _manifest_entry(cache_dir, entry["obsid"])
    if expected is None:
        return True
    if expected.get("url") != entry["url"]:
        return False
    if dest.stat().st_size != expected.get("bytes"):
        return False
    h = hashlib.sha256()
    with open(dest, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest() == expected.get("sha256")


def download_obs(obsid, cache_dir):
    """Download one obsID event file into the cache (anonymous HTTPS)."""
    entry = next(o for o in OBS if o["obsid"] == obsid)
    dest = Path(cache_dir) / entry["filename"]
    if dest.exists() and _cache_matches_manifest(dest, entry, cache_dir):
        h = hashlib.sha256()
        with open(dest, "rb") as f:
            for block in iter(lambda: f.read(1 << 20), b""):
                h.update(block)
        return {"url": entry["url"], "bytes": dest.stat().st_size,
                "sha256": h.hexdigest(), "cached": True}
    rec = download_url(entry["url"], dest)
    rec["cached"] = False
    return rec
