"""Tests for the TESS/AP Col adapter. Run with python3 -B -m unittest -v.

Pure-NumPy tests run anywhere; FITS/real-file tests skip cleanly when
astropy is missing or work/cache/tess/ has not been downloaded yet.
"""
import csv
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

import tess_apcol as ta

HERE = Path(__file__).parent
CACHE = HERE.parent / "cache" / "tess"

try:
    from astropy.io import fits  # noqa: F401

    HAS_ASTROPY = True
except ImportError:
    HAS_ASTROPY = False


def synth_arrays(n=2000, cadence_days=120 / 86400, seed=7, gap_at=None,
                 bad=10, spike_at=None):
    rng = np.random.default_rng(seed)
    t = 1473.0 + np.arange(n) * cadence_days
    # A mid-series downlink gap of ~50 cadences.
    gap_at = n // 2 if gap_at is None else gap_at
    t[gap_at:] += 50 * cadence_days
    flux = 1000.0 + rng.normal(0, 1.0, n)
    qual = np.zeros(n, dtype=np.int64)
    qual[n // 10:n // 10 + bad] = 8  # flagged block excluded from coverage
    flux[n // 4] = np.nan  # NaN flux excluded too
    if spike_at is not None:
        flux[spike_at:spike_at + 4] += 40.0  # injected flare, 4 cadences
    return t, flux, qual


class ClockTests(unittest.TestCase):
    def test_clock_label_is_explicit(self):
        self.assertIn("scale", ta.CLOCK_INFO)
        self.assertIn("origin", ta.CLOCK_INFO)
        self.assertIn("corrections", ta.CLOCK_INFO)
        self.assertEqual(ta.CLOCK_INFO["scale"], "TDB")
        self.assertEqual(ta.CLOCK_INFO["origin"], "BTJD = BJD - 2457000")
        self.assertTrue(ta.CLOCK_INFO["corrections"])

    def test_native_btjd_roundtrip(self):
        for day in (1473.08486, 1482.05429, 1484.96121, 2190.03796):
            us = ta.btjd_to_us(day)
            self.assertIsInstance(us, int)
            self.assertEqual(ta.btjd_to_us(ta.us_to_btjd(us)), us)

    def test_detection_protocol_is_declared(self):
        self.assertEqual(ta.FLUX_COLUMN, "SAP_FLUX")
        self.assertEqual(ta.SIGMA_THRESHOLD, 5.0)
        self.assertGreaterEqual(ta.MIN_POINTS_120S, 2)
        self.assertGreaterEqual(ta.MIN_POINTS_20S, 2)
        self.assertTrue(ta.DETREND_DESCRIPTION)


class CoverageTests(unittest.TestCase):
    def test_gaps_quality_and_nan_split_intervals(self):
        t, flux, qual = synth_arrays()
        good = ta.good_mask(t, flux, qual)
        self.assertFalse(good[200:210].any())
        self.assertFalse(good[500])
        cov = ta.build_coverage(t, good, ta.nominal_cadence_days(t))
        # flagged block + NaN + downlink gap -> 4 intervals
        self.assertEqual(len(cov), 4)
        for lo, hi in cov:
            self.assertLess(lo, hi)
        lo_all = [c[0] for c in cov]
        self.assertEqual(lo_all, sorted(lo_all))

    def test_coverage_covers_good_cadences_only(self):
        t, flux, qual = synth_arrays()
        good = ta.good_mask(t, flux, qual)
        cov = ta.build_coverage(t, good, ta.nominal_cadence_days(t))
        # every good cadence start lies inside some interval
        starts = [ta.btjd_to_us(v) for v in t[good]]
        for s in starts[::50]:
            self.assertTrue(any(lo <= s < hi for lo, hi in cov), s)
        # flagged cadences are outside every interval
        bad_start = ta.btjd_to_us(t[205])
        self.assertFalse(any(lo <= bad_start < hi for lo, hi in cov))

    def test_cadence_gap_splitting_threshold(self):
        # CONTRACT CHANGE (review sky-overlap-next.md item 3): a single
        # missing cadence (2-cadence time step) MUST split. The old
        # factor-3 rule bridged deleted rows, counting unobserved time
        # as covered. Split threshold is 1.5 cadences: real adjacent
        # good rows step at most 1.0000 cadences on all cached files,
        # so clock jitter never splits while any missing row does.
        dt = 120 / 86400
        t = 1473.0 + np.arange(100) * dt
        t[50:] += 2 * dt  # 2-cadence hiccup: single missing cadence
        good = np.ones(100, bool)
        cov = ta.build_coverage(t, good, dt)
        self.assertEqual(len(cov), 2)
        t2 = 1473.0 + np.arange(100) * dt
        t2[50:] += 10 * dt
        cov2 = ta.build_coverage(t2, good, dt)
        self.assertEqual(len(cov2), 2)
        # Clock jitter below 1.5 cadences still does not split.
        t3 = 1473.0 + np.arange(100) * dt
        t3[50:] += 0.2 * dt
        cov3 = ta.build_coverage(t3, good, dt)
        self.assertEqual(len(cov3), 1)

    def test_missing_row_costs_no_coverage(self):
        # The review's synthetic: one deleted 120 s row must cost
        # exactly its 120 s (24,000 s covered, not 24,120 s).
        dt = 120 / 86400
        t = 1473.0 + np.arange(200) * dt
        t[100:] += dt
        good = np.ones(200, bool)
        cov = ta.build_coverage(t, good, dt)
        total = sum((b - a) / 1e6 for a, b in cov)
        self.assertEqual(len(cov), 2)
        self.assertAlmostEqual(total, 24000.0, places=3)

    def test_cadence_id_gap_splits(self):
        # CADENCENO jumps split even when timestamps look contiguous.
        dt = 120 / 86400
        t = 1473.0 + np.arange(200) * dt
        cad = np.arange(200)
        cad[100:] += 1  # one cadence number skipped, no time jump
        good = np.ones(200, bool)
        cov = ta.build_coverage(t, good, dt, cadence_no=cad)
        self.assertEqual(len(cov), 2)
        # Without the IDs the same timestamps do not split.
        cov2 = ta.build_coverage(t, good, dt)
        self.assertEqual(len(cov2), 1)

    def test_coverage_uses_bin_edges(self):
        # TIME stamps the bin center (TIMEPIXR 0.5): block bounds are the
        # outer half-cadence edges, excluding the old start-of-bin rule.
        dt = 120 / 86400
        t = 1473.0 + np.arange(10) * dt
        (lo, hi), = ta.build_coverage(t, np.ones(10, bool), dt)
        self.assertLess(abs(lo - ta.btjd_to_us(1473.0 - dt / 2)), 5)
        self.assertLess(abs(hi - ta.btjd_to_us(1473.0 + 9 * dt + dt / 2)), 5)
        self.assertLess(lo, ta.btjd_to_us(1473.0) - 30_000_000)


class DetectionTests(unittest.TestCase):
    def test_finds_injected_flare(self):
        t, flux, qual = synth_arrays(spike_at=800)
        good = ta.good_mask(t, flux, qual)
        events = ta.detect_flares(t, flux, good, cadence_sec=120.0)
        self.assertGreaterEqual(len(events), 1)
        inj = ta.btjd_to_us(t[800])
        self.assertTrue(any(e["start_us"] <= inj < e["end_us"] for e in events))

    def test_quiet_lightcurve_has_no_events(self):
        t, flux, qual = synth_arrays()
        good = ta.good_mask(t, flux, qual)
        events = ta.detect_flares(t, flux, good, cadence_sec=120.0)
        self.assertEqual(events, [])

    def test_single_spike_rejected_by_min_duration(self):
        t, flux, qual = synth_arrays()
        flux[800] += 100.0  # one huge cadence only
        good = ta.good_mask(t, flux, qual)
        events = ta.detect_flares(t, flux, good, cadence_sec=120.0)
        self.assertEqual(events, [])

    def test_flare_run_does_not_bridge_time_gap(self):
        # Adjacent good rows an hour apart must not join one event.
        dt = 120 / 86400
        t = 1473.0 + np.arange(200) * dt
        t[100:] += 3600 / 86400  # 1 h hole with no filler rows
        rng = np.random.default_rng(3)
        flux = 1000.0 + rng.normal(0, 1.0, 200)
        flux[99] += 40.0
        flux[100] += 40.0
        good = np.ones(200, bool)
        self.assertEqual(len(ta.build_coverage(t, good, dt)), 2)
        events = ta.detect_flares(t, flux, good, cadence_sec=120.0)
        self.assertEqual(events, [])

    def test_missing_row_breaks_detection_run(self):
        # The review's synthetic: two bright samples flanking a deleted
        # row are singletons, not a 2-point event.
        dt = 120 / 86400
        t = 1473.0 + np.arange(200) * dt
        t[100:] += dt
        good = np.ones(200, bool)
        rng = np.random.default_rng(42)
        flux = 1000.0 + rng.normal(0, 1.0, 200)
        flux[99:101] += 60.0
        events = ta.detect_flares(t, flux, good, 120, cadence_days=dt)
        self.assertEqual(events, [])

    def test_gap_segments_split_at_gaps(self):
        # The shared boundary helper used by coverage, detrending and
        # detection: splits on row gaps, time steps and cadence jumps.
        dt = 120 / 86400
        t = 1473.0 + np.arange(200) * dt
        t[100:] += dt  # single missing row
        idx = np.flatnonzero(np.ones(200, bool))
        segs = ta.gap_segments(idx, t, dt)
        self.assertEqual(segs, [(0, 100), (100, 200)])
        cad = np.arange(200)
        cad[150:] += 5
        segs = ta.gap_segments(idx, t, dt, cadence_no=cad)
        self.assertEqual(segs, [(0, 100), (100, 150), (150, 200)])

    def test_trend_segments_bridge_bad_rows(self):
        # The trend bridges present-but-bad rows (flagged row between
        # good rows: non-adjacent, 2-cadence step) and splits only at
        # true discontinuities (adjacent rows jumping in time/cadence).
        # Splitting the trend at every flagged row would starve the
        # ~window-point median and absorb real flares.
        dt = 120 / 86400
        t = 1473.0 + np.arange(200) * dt
        good = np.ones(200, bool)
        good[100] = False  # single flagged row, present in the file
        idx = np.flatnonzero(good)
        self.assertEqual(ta.trend_segments(idx, t, dt), [(0, 199)])
        t2 = 1473.0 + np.arange(200) * dt
        t2[100:] += dt  # deleted row: adjacent rows, jumped time
        idx2 = np.flatnonzero(np.ones(200, bool))
        self.assertEqual(ta.trend_segments(idx2, t2, dt),
                         [(0, 100), (100, 200)])

    def test_detrending_ignores_data_across_gaps(self):
        # A flare just after a downlink gap is found identically with
        # or without the pre-gap data: detrending must not leak across
        # gap boundaries.
        dt = 120 / 86400
        rng = np.random.default_rng(11)
        n1, n2 = 300, 300
        t1 = 1473.0 + np.arange(n1) * dt
        flux1 = np.linspace(1000.0, 1100.0, n1) + rng.normal(0, 1.0, n1)
        t2 = t1[-1] + 50 * dt + np.arange(n2) * dt
        flux2 = 1000.0 + rng.normal(0, 1.0, n2)
        flux2[5:9] += 40.0
        t = np.concatenate([t1, t2])
        flux = np.concatenate([flux1, flux2])
        good = np.ones(n1 + n2, bool)
        full = ta.detect_flares(t, flux, good, cadence_sec=120.0,
                                cadence_days=dt)
        seg = ta.detect_flares(t2, flux2, np.ones(n2, bool),
                               cadence_sec=120.0, cadence_days=dt)
        self.assertEqual(len(seg), 1)
        self.assertEqual(len(full), 1)
        self.assertEqual(full[0]["start_us"], seg[0]["start_us"])
        self.assertEqual(full[0]["end_us"], seg[0]["end_us"])


class FragmentTests(unittest.TestCase):
    def test_fragments_match_builder_schema(self):
        from sky_overlap import build, match

        t, flux, qual = synth_arrays(spike_at=800)
        good = ta.good_mask(t, flux, qual)
        cov = ta.build_coverage(t, good, ta.nominal_cadence_days(t))
        events = ta.detect_flares(t, flux, good, cadence_sec=120.0)
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            ev_path, cov_path = ta.write_fragments(
                {"TESS_SPOC_120s": events}, {"TESS_SPOC_120s": cov}, tmp)
            for path, cols in ((ev_path, ["target", "stream", "clock",
                                           "event_id", "start_us"]),
                                (cov_path, ["target", "stream", "clock",
                                            "lo_us", "hi_us"])):
                with open(path, newline="") as f:
                    self.assertEqual(next(csv.reader(f)), cols)
            build(ev_path, cov_path, tmp / "index")
            win = tmp / "windows.csv"
            with open(win, "w", newline="") as f:
                w = csv.writer(f, lineterminator="\n")
                w.writerow(["target", "stream", "clock", "lo_us", "hi_us",
                            "query_id"])
                e = events[0]
                w.writerow(["AP_Col", "TESS_SPOC_120s", ta.CLOCK,
                            e["start_us"] - 1, e["start_us"] + 1, "q1"])
            rows = list(match(tmp / "index", win))
            self.assertEqual(rows[0]["count"], 1)
            self.assertEqual(rows[0]["coverage"], "full")

    def test_mismatched_clock_rejected(self):
        from sky_overlap import build, match

        t, flux, qual = synth_arrays(spike_at=800)
        good = ta.good_mask(t, flux, qual)
        cov = ta.build_coverage(t, good, ta.nominal_cadence_days(t))
        events = ta.detect_flares(t, flux, good, cadence_sec=120.0)
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            ev_path, cov_path = ta.write_fragments(
                {"TESS_SPOC_120s": events}, {"TESS_SPOC_120s": cov}, tmp)
            build(ev_path, cov_path, tmp / "index")
            win = tmp / "bad_clock.csv"
            with open(win, "w", newline="") as f:
                w = csv.writer(f, lineterminator="\n")
                w.writerow(["target", "stream", "clock", "lo_us", "hi_us",
                            "query_id"])
                w.writerow(["AP_Col", "TESS_SPOC_120s",
                            "Paudel2024_BJD-2457000_as_printed",
                            cov[0][0], cov[0][1], "q1"])
            with self.assertRaises(ValueError):
                list(match(tmp / "index", win))

    def test_native_clock_never_mixed_with_printed_clock(self):
        self.assertNotEqual(ta.CLOCK, "Paudel2024_BJD-2457000_as_printed")


@unittest.skipUnless(HAS_ASTROPY, "astropy not installed")
class FitsIOTests(unittest.TestCase):
    def test_write_then_read_roundtrip(self):
        from astropy.io import fits

        t, flux, qual = synth_arrays(n=500)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "synth_lc.fits"
            hdu = fits.BinTableHDU.from_columns([
                fits.Column(name="TIME", format="D", array=t),
                fits.Column(name="SAP_FLUX", format="D", array=flux),
                fits.Column(name="QUALITY", format="J", array=qual),
                fits.Column(name="CADENCENO", format="J",
                            array=np.arange(2_000_000,
                                            2_000_000 + len(t))),
            ])
            hdu.header["TICID"] = 160329609
            hdu.header["TIMEPIXR"] = 0.5
            hdu.header["TIMEDEL"] = 120 / 86400
            hdu.header["TIMESYS"] = "TDB"
            hdu.header["TIMEREF"] = "SOLARSYSTEM"
            fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path)
            lc = ta.read_lightcurve(path)
        np.testing.assert_allclose(lc["time"], t)
        np.testing.assert_allclose(lc["flux"], flux, equal_nan=True)
        self.assertEqual(lc["ticid"], 160329609)
        self.assertEqual(lc["timepixr"], 0.5)
        np.testing.assert_array_equal(
            lc["cadence_no"], np.arange(2_000_000, 2_000_000 + len(t)))

    def test_timepixr_convention_asserted(self):
        from astropy.io import fits

        t, flux, qual = synth_arrays(n=500)
        variants = [(None, 120 / 86400, "no-pixr"),
                    (0.0, 120 / 86400, "pixr0"),
                    (1.0, 120 / 86400, "pixr1"),
                    (0.5, None, "no-timedel")]
        with tempfile.TemporaryDirectory() as tmp:
            for pixr, timedel, tag in variants:
                path = Path(tmp) / f"bad_{tag}.fits"
                hdu = fits.BinTableHDU.from_columns([
                    fits.Column(name="TIME", format="D", array=t),
                    fits.Column(name="SAP_FLUX", format="D", array=flux),
                    fits.Column(name="QUALITY", format="J", array=qual),
                    fits.Column(name="CADENCENO", format="J",
                                array=np.arange(2_000_000,
                                                2_000_000 + len(t))),
                ])
                hdu.header["TICID"] = 160329609
                hdu.header["TIMESYS"] = "TDB"
                hdu.header["TIMEREF"] = "SOLARSYSTEM"
                if pixr is not None:
                    hdu.header["TIMEPIXR"] = pixr
                if timedel is not None:
                    hdu.header["TIMEDEL"] = timedel
                fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path)
                with self.assertRaises(ValueError, msg=tag):
                    ta.read_lightcurve(path)

    def test_timesys_timeref_timedel_asserted(self):
        from astropy.io import fits

        t, flux, qual = synth_arrays(n=500)

        def make(path, time=t, **hdr):
            hdu = fits.BinTableHDU.from_columns([
                fits.Column(name="TIME", format="D", array=time),
                fits.Column(name="SAP_FLUX", format="D", array=flux),
                fits.Column(name="QUALITY", format="J", array=qual),
                fits.Column(name="CADENCENO", format="J",
                            array=np.arange(2_000_000,
                                            2_000_000 + len(time))),
            ])
            hdu.header["TICID"] = 160329609
            hdu.header["TIMEPIXR"] = 0.5
            hdu.header["TIMEDEL"] = 120 / 86400
            hdu.header["TIMESYS"] = "TDB"
            hdu.header["TIMEREF"] = "SOLARSYSTEM"
            for k, v in hdr.items():
                if v is None:
                    del hdu.header[k]
                else:
                    hdu.header[k] = v
            fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path)

        with tempfile.TemporaryDirectory() as tmp:
            ok = Path(tmp) / "ok.fits"
            make(ok)
            lc = ta.read_lightcurve(ok)
            self.assertEqual(lc["timesys"], "TDB")
            self.assertEqual(lc["timeref"], "SOLARSYSTEM")
            bad = [({"TIMESYS": "UTC"}, "timesys"),
                   ({"TIMESYS": None}, "timesys-missing"),
                   ({"TIMEREF": "TOPOCENTER"}, "timeref"),
                   ({"TIMEDEL": 0.0}, "timedel-zero"),
                   ({"TIMEDEL": -120 / 86400}, "timedel-neg")]
            for kw, tag in bad:
                path = Path(tmp) / f"bad_{tag}.fits"
                make(path, **kw)
                with self.assertRaises(ValueError, msg=tag):
                    ta.read_lightcurve(path)
            nan = Path(tmp) / "nantime.fits"
            make(nan, time=np.full(500, np.nan))
            with self.assertRaises(ValueError, msg="nan-time"):
                ta.read_lightcurve(nan)

    def test_missing_cadenceno_raises(self):
        from astropy.io import fits

        t, flux, qual = synth_arrays(n=500)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "nocad.fits"
            hdu = fits.BinTableHDU.from_columns([
                fits.Column(name="TIME", format="D", array=t),
                fits.Column(name="SAP_FLUX", format="D", array=flux),
                fits.Column(name="QUALITY", format="J", array=qual),
            ])
            hdu.header["TICID"] = 160329609
            hdu.header["TIMEPIXR"] = 0.5
            hdu.header["TIMEDEL"] = 120 / 86400
            hdu.header["TIMESYS"] = "TDB"
            hdu.header["TIMEREF"] = "SOLARSYSTEM"
            fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(path)
            with self.assertRaisesRegex(ValueError, "CADENCENO"):
                ta.read_lightcurve(path)


class DownloadTests(unittest.TestCase):
    def test_stale_cache_redownloads(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            src = tmp / "src"
            src.mkdir()
            (src / "f.fits").write_bytes(b"real-bytes")
            cache = tmp / "cache"
            cache.mkdir()
            (cache / "f.fits").write_bytes(b"stale-byte")
            url = (src / "f.fits").as_uri()
            (tmp / "scope.json").write_text(json.dumps(
                {"target": "T", "tess": {"needed": {"a": "f.fits"}}}))
            (cache / "manifest.json").write_text(json.dumps(
                {"files": [{"key": "a", "filename": "f.fits", "url": url,
                            "bytes": 10,
                            "sha256": ta.sha256_of(src / "f.fits")}]}))
            orig, ta.MAST_DOWNLOAD = ta.MAST_DOWNLOAD, src.as_uri() + "/"
            try:
                ta.download_needed(tmp / "scope.json", cache)
            finally:
                ta.MAST_DOWNLOAD = orig
            self.assertEqual((cache / "f.fits").read_bytes(), b"real-bytes")

    def test_matching_cache_accepted_without_download(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            cache = tmp / "cache"
            cache.mkdir()
            (cache / "f.fits").write_bytes(b"real-bytes")
            url = "file:///nonexistent-sky-overlap-probe/f.fits"
            (tmp / "scope.json").write_text(json.dumps(
                {"target": "T", "tess": {"needed": {"a": "f.fits"}}}))
            (cache / "manifest.json").write_text(json.dumps(
                {"files": [{"key": "a", "filename": "f.fits", "url": url,
                            "bytes": 10,
                            "sha256": ta.sha256_of(cache / "f.fits")}]}))
            orig, ta.MAST_DOWNLOAD = (ta.MAST_DOWNLOAD,
                                      "file:///nonexistent-sky-overlap-probe/")
            try:
                man = ta.download_needed(tmp / "scope.json", cache)
            finally:
                ta.MAST_DOWNLOAD = orig
            # Would raise URLError if a download were attempted.
            self.assertEqual(man["files"][0]["sha256"],
                             ta.sha256_of(cache / "f.fits"))


@unittest.skipUnless(HAS_ASTROPY, "astropy not installed")
class RealFileTests(unittest.TestCase):
    FILES = ("tess2018349182500-s0006-0000000160329609-0126-s_lc.fits",
             "tess2020324010417-s0032-0000000160329609-0200-a_fast-lc.fits",
             "tess2020324010417-s0032-0000000160329609-0200-s_lc.fits")

    def test_cached_files_parse_and_cover_sectors(self):
        missing = [f for f in self.FILES if not (CACHE / f).exists()]
        if missing:
            self.skipTest(f"cache not downloaded: {missing}")
        hours_total = 0.0
        for name in self.FILES:
            lc = ta.read_lightcurve(CACHE / name)
            self.assertGreater(len(lc["time"]), 1000)
            # Native BTJD days, sector 6 ~ 1470-1490, sector 32 ~ 2185-2212.
            # Files carry NaN TIME filler rows; only finite times count.
            fin = lc["time"][np.isfinite(lc["time"])]
            self.assertGreater(len(fin), 1000)
            self.assertTrue(np.all((fin > 1400) & (fin < 2300)))
            good = ta.good_mask(lc["time"], lc["flux"], lc["quality"])
            self.assertGreater(good.mean(), 0.5, name)
            cov = ta.build_coverage(lc["time"], good,
                                    ta.nominal_cadence_days(lc["time"]))
            self.assertTrue(len(cov) >= 1, name)
            hours_total += sum((hi - lo) / 3.6e9 for lo, hi in cov)
        self.assertGreater(hours_total, 100.0)

    def test_injected_flares_recovered_in_real_gaps(self):
        # Committed injection check on real s0006 data with real gaps:
        # strong injections recovered, weak ones not. Fixed sites.
        path = (CACHE / "tess2018349182500-s0006-0000000160329609-0126"
                "-s_lc.fits")
        if not path.exists():
            self.skipTest("cache not downloaded")
        lc = ta.read_lightcurve(path)
        good = ta.good_mask(lc["time"], lc["flux"], lc["quality"])
        idx = np.flatnonzero(good)
        med = float(np.median(lc["flux"][idx]))
        kw = dict(cadence_sec=lc["cadence_sec"], timepixr=lc["timepixr"],
                  cadence_days=lc["timedel_days"])
        base = ta.detect_flares(lc["time"], lc["flux"], good, **kw)
        base_starts = np.array([ta.us_to_btjd(e["start_us"]) for e in base])

        def check_site(k, width, amp, expect):
            self.assertTrue(all(idx[k + j + 1] == idx[k + j] + 1
                                for j in range(width - 1)), k)
            center = lc["time"][idx[k + width // 2]]
            if len(base_starts):
                self.assertGreater(np.abs(base_starts - center).min(),
                                   0.02, k)
            flux = lc["flux"].copy()
            flux[idx[k:k + width]] += amp * med
            found = ta.detect_flares(lc["time"], flux, good, **kw)
            hit = any(e["start_us"] <= ta.btjd_to_us(center) < e["end_us"]
                      for e in found)
            self.assertEqual(hit, expect, (k, width, amp))

        for k in (1000, 5000, 9000):
            check_site(k, 4, 0.10, True)
        for k in (2000, 6000, 10000):
            check_site(k, 2, 0.001, False)


if __name__ == "__main__":
    unittest.main()
