"""Tests for the Swift/UVOT AP Col adapter. Run with python3 -B -m unittest -v.

Pure-logic tests need only NumPy. FITS/network tests skip cleanly when
astropy or the cache files are unavailable, so the existing suite stays green
on a bare interpreter.
"""
import csv
import hashlib
import json
import math
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np

import swift_apcol as sa
from sky_overlap import build, match

HERE = Path(__file__).parent
CACHE = HERE.parent / "cache" / "swift"

try:
    from astropy.io import fits  # noqa: F401
    HAS_ASTROPY = True
except ImportError:
    HAS_ASTROPY = False


def real_event_files():
    if not CACHE.is_dir():
        return []
    return sorted(CACHE.glob("sw*um2*uf.evt*"))


class ProtocolTests(unittest.TestCase):
    def test_protocol_frozen(self):
        """The detection protocol is declared a priori. Changing any value
        after comparing to published rows is tuning; this test forces such a
        change to be deliberate and visible."""
        self.assertEqual(sa.PROTOCOL, {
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
        })

    def test_clock_label_unique_and_documented(self):
        self.assertIn("Swift", sa.CLOCK)
        self.assertIn("MET", sa.CLOCK)
        self.assertIn("UTC", sa.CLOCK)
        self.assertIn("uncalibrated", sa.CLOCK)
        self.assertNotIn("_TT_", sa.CLOCK)
        self.assertTrue(sa.CLOCK_EPOCH_DOC)

    def test_obs_table_complete(self):
        # 23 from the scope manifest plus segments 09/15, found via GTI gaps.
        self.assertEqual(len(sa.OBS), 25)
        ids = [o["obsid"] for o in sa.OBS]
        self.assertEqual(len(set(ids)), 25)
        for o in sa.OBS:
            self.assertTrue(o["url"].startswith("https://heasarc.gsfc.nasa.gov/"))
            self.assertIn("um2", o["filename"])
            self.assertGreater(o["size_mb_measured"], 0)


class ClockTests(unittest.TestCase):
    def test_met_to_us_keeps_native_ticks(self):
        self.assertEqual(sa.met_to_us(628951796.22956), 628951796229560)
        self.assertEqual(sa.met_to_us(0.0), 0)

    def test_met_us_roundtrip(self):
        for met in (0.0, 628951796.22956, 629000000.5):
            self.assertAlmostEqual(sa.us_to_met(sa.met_to_us(met)), met, places=6)

    def test_met_to_mjd_utc_exact(self):
        # MJD(UTC) = MJDREFI + (MET + UTCFINIT) / 86400, mission guide.
        self.assertEqual(sa.met_to_mjd_utc(0.0, 0.0), 51910.0)
        mjd = sa.met_to_mjd_utc(628951796.22956, -26.10584)
        self.assertAlmostEqual(
            mjd, 51910.0 + (628951796.22956 - 26.10584) / 86400.0,
            places=9)

    def test_met_epoch_is_utc_midnight(self):
        # MET 0 is 2001-01-01T00:00:00 UTC, an exact integer MJD.
        import datetime
        mjd = sa.met_to_mjd_utc(0.0, 0.0)
        day = datetime.date(1858, 11, 17) + datetime.timedelta(days=mjd)
        self.assertEqual((day.year, day.month, day.day), (2001, 1, 1))
        self.assertAlmostEqual(mjd % 1, 0.0, places=12)

    def test_met_to_mjd_utc_caldb_vector(self):
        # CALDB-anchored vector (swclockcor20041120v175): TSTART of obs
        # 00095733003 with the CALDB offset at that MET. Pins the epoch,
        # sign, and divisor without needing the cache.
        mjd = sa.met_to_mjd_utc(628951796.22956, -26.10593)
        self.assertAlmostEqual(mjd, 59189.534376431, places=9)


class GtiTests(unittest.TestCase):
    def test_merge_keeps_gaps(self):
        gti = [(100.0, 200.0), (300.0, 400.0)]
        self.assertEqual(sa.merge_gti(gti), gti)

    def test_merge_joins_overlaps(self):
        gti = [(300.0, 400.0), (100.0, 200.0), (150.0, 250.0)]
        self.assertEqual(sa.merge_gti(gti), [(100.0, 250.0), (300.0, 400.0)])

    def test_gti_to_ticks_half_open(self):
        rows = sa.gti_to_coverage_rows([(100.0, 200.0)], "AP_Col", "S", "C")
        self.assertEqual(rows, [("AP_Col", "S", "C", 100_000_000, 200_000_000)])


def synth_events(seed, span, bkg_rate, flare=None, cx=2000.0, cy=2000.0,
                 size=4000):
    """Flat background over uniform positions plus an optional Gaussian flare
    clustered at (cx, cy). Returns (t, x, y) arrays."""
    rng = np.random.default_rng(seed)
    n_bkg = rng.poisson(bkg_rate * span)
    t = rng.uniform(0, span, n_bkg)
    x = rng.uniform(0, size, n_bkg)
    y = rng.uniform(0, size, n_bkg)
    if flare is not None:
        t0, width, amp = flare
        n_f = rng.poisson(amp)
        t = np.concatenate([t, rng.normal(t0, width, n_f)])
        x = np.concatenate([x, rng.normal(cx, 3.0, n_f)])
        y = np.concatenate([y, rng.normal(cy, 3.0, n_f)])
    keep = (t >= 0) & (t < span)
    return t[keep], x[keep], y[keep]


class DetectionTests(unittest.TestCase):
    GTI = [(0.0, 1500.0)]

    def test_injected_flare_found(self):
        t, x, y = synth_events(7, 1500.0, 0.05, flare=(700.0, 15.0, 400.0))
        lc = sa.bin_lightcurve(t, x, y, 2000.0, 2000.0, self.GTI)
        events = sa.detect_events(lc)
        self.assertEqual(len(events), 1)
        ev = events[0]
        self.assertLessEqual(abs(ev["onset_met"] - 700.0), 60.0)
        self.assertLessEqual(abs(ev["peak_met"] - 700.0), 30.0)
        self.assertGreater(ev["end_met"], ev["peak_met"])

    def test_quiet_lightcurve_has_no_events(self):
        t, x, y = synth_events(11, 1500.0, 0.05)
        lc = sa.bin_lightcurve(t, x, y, 2000.0, 2000.0, self.GTI)
        self.assertEqual(sa.detect_events(lc), [])

    def test_single_hot_bin_is_not_an_event(self):
        # One huge bin with min_bins=2 must not trigger.
        t, x, y = synth_events(13, 1500.0, 0.001)
        t = np.concatenate([t, np.full(60, 755.0)])
        x = np.concatenate([x, np.full(60, 2000.0)])
        y = np.concatenate([y, np.full(60, 2000.0)])
        lc = sa.bin_lightcurve(t, x, y, 2000.0, 2000.0, self.GTI)
        self.assertEqual(sa.detect_events(lc), [])

    def test_gti_gap_bins_excluded(self):
        gti = [(0.0, 700.0), (800.0, 1500.0)]
        t, x, y = synth_events(7, 1500.0, 0.05, flare=(400.0, 15.0, 400.0))
        lc = sa.bin_lightcurve(t, x, y, 2000.0, 2000.0, gti)
        self.assertFalse(np.any(lc["valid"][70:80]))
        self.assertTrue(np.all(lc["valid"][:65]))
        self.assertTrue(np.all(lc["valid"][85:]))
        events = sa.detect_events(lc)
        self.assertEqual(len(events), 1)
        self.assertLess(events[0]["end_met"], 700.0)

    def test_centroid_recovers_source(self):
        t, x, y = synth_events(7, 1500.0, 0.05, flare=(700.0, 15.0, 400.0),
                               cx=2025.0, cy=2015.0)
        cx, cy = sa.centroid_source(x, y, 2000.0, 2000.0)
        self.assertLess(abs(cx - 2025.0), 3.0)
        self.assertLess(abs(cy - 2015.0), 3.0)

    def test_centroid_rejects_distant_confuser(self):
        # A bright source 58 px from nominal (outside the 40 px search
        # radius) must not be silently adopted: two cached files carry
        # such a neighbor ~140 px from AP Col.
        t, x, y = synth_events(7, 1500.0, 0.0001,
                               flare=(700.0, 15.0, 400.0),
                               cx=2050.0, cy=1970.0)
        with self.assertRaises(ValueError):
            sa.centroid_source(x, y, 2000.0, 2000.0)

    def test_centroid_rejects_empty_field(self):
        with self.assertRaises(ValueError):
            sa.centroid_source(np.array([]), np.array([]), 2000.0, 2000.0)

    def test_gap_photons_selected_out_and_yield_no_events(self):
        # Photons entirely in GTI gaps must not enter the light curve.
        t, x, y = synth_events(7, 1500.0, 0.05, flare=(700.0, 15.0, 400.0))
        q = np.zeros(len(t), dtype=np.int16)
        kt, kx, ky = sa.select_photons(t, x, y, q, [(2000.0, 2500.0)])
        self.assertEqual(len(kt), 0)
        lc = sa.bin_lightcurve(kt, kx, ky, 2000.0, 2000.0,
                               [(2000.0, 2500.0)])
        self.assertEqual(sa.detect_events(lc), [])

    def test_rejected_quality_bits_excluded(self):
        t, x, y = synth_events(7, 1500.0, 0.05, flare=(700.0, 15.0, 400.0))
        q = np.zeros(len(t), dtype=np.int16)
        q[::2] = 1  # bit outside the declared accept set
        kt, _, _ = sa.select_photons(t, x, y, q, self.GTI)
        self.assertEqual(len(kt), int((q == 0).sum()))

    def test_flare_with_only_rejected_quality_yields_no_event(self):
        t, x, y = synth_events(7, 1500.0, 0.001, flare=(700.0, 15.0, 400.0))
        q = np.ones(len(t), dtype=np.int16)  # nothing accepted
        kt, kx, ky = sa.select_photons(t, x, y, q, self.GTI)
        self.assertEqual(len(kt), 0)
        lc = sa.bin_lightcurve(kt, kx, ky, 2000.0, 2000.0, self.GTI)
        self.assertEqual(sa.detect_events(lc), [])

    @staticmethod
    def _lc(rate, valid=None, bin_s=10.0, quiescent=0.0):
        rate = np.asarray(rate, dtype=float)
        n = len(rate)
        edges = np.arange(n + 1, dtype=float) * bin_s
        if valid is None:
            valid = np.ones(n, bool)
        return {"rate": rate, "valid": np.asarray(valid, bool),
                "edges": edges, "quiescent": float(quiescent),
                "sigma": np.ones(n)}

    def test_isolated_spikes_never_merge(self):
        # Two single above-threshold bins must not form an event, at any
        # separation: a run needs >=2 consecutive candidate bins first.
        for gap_bins in (1, 6):
            rate = np.zeros(2 + gap_bins)
            rate[0] = rate[-1] = 10.0
            events = sa.detect_events(self._lc(rate))
            self.assertEqual(events, [], f"gap {gap_bins} bins")

    def test_exact_60s_gap_does_not_merge(self):
        # The merge rule is strictly shorter than 60 s.
        rate = np.array([10., 10.] + [0.] * 6 + [10., 10.])
        events = sa.detect_events(self._lc(rate))
        self.assertEqual(len(events), 2)

    def test_short_valid_gap_merges(self):
        # Positive control: 50 s of observed gap still merges.
        rate = np.array([10., 10.] + [0.] * 5 + [10., 10.])
        events = sa.detect_events(self._lc(rate))
        self.assertEqual(len(events), 1)
        self.assertEqual(events[0]["nbins"], 4)
        self.assertAlmostEqual(events[0]["duration_s"], 90.0)

    def test_invalid_bins_block_merge(self):
        rate = np.array([10., 10.] + [0.] * 5 + [10., 10.])
        valid = np.ones(len(rate), bool)
        valid[2:7] = False
        events = sa.detect_events(self._lc(rate, valid))
        self.assertEqual(len(events), 2)

    def test_event_records_counts_and_duration(self):
        rate = np.array([10., 12., 11.] + [0.] * 20)
        events = sa.detect_events(self._lc(rate))
        self.assertEqual(len(events), 1)
        ev = events[0]
        self.assertEqual(ev["nbins"], 3)
        self.assertAlmostEqual(ev["duration_s"], 30.0)
        self.assertAlmostEqual(ev["end_met"] - ev["onset_met"], 30.0)

    def test_screen_exact_intervals(self):
        # Bracketed edges fall midway between the last good and the
        # first flagged photon, so re-applying the screen keeps every
        # Q0 photon and drops every Q256 photon by construction.
        t = np.arange(0.0, 35.0, 0.1)
        q = np.zeros(len(t), dtype=np.int16)
        q[t < 10.0] = 256
        q[(t >= 20.0) & (t < 25.0)] = 256
        q[t >= 30.0] = 256
        scr = sa.reconstruct_screen_gti(t, q, [(0.0, 35.0)])
        self.assertEqual(len(scr), 2)
        self.assertAlmostEqual(scr[0][0], 10.0)
        self.assertAlmostEqual(scr[0][1], 19.95)
        self.assertAlmostEqual(scr[1][0], 25.0)
        self.assertAlmostEqual(scr[1][1], 29.95)

    def test_screen_splits_on_data_gaps(self):
        # Unbracketed run ends (data gaps) extend one microsecond past
        # the last photon so the half-open edge keeps it. The 20 s gap
        # exceeds the adaptive tolerance (100x the 0.1 s spacing).
        t = np.concatenate([np.arange(0.0, 10.0, 0.1),
                            np.arange(30.0, 40.0, 0.1)])
        q = np.zeros(len(t), dtype=np.int16)
        scr = sa.reconstruct_screen_gti(t, q, [(0.0, 40.0)])
        self.assertEqual(len(scr), 2)
        self.assertAlmostEqual(scr[0][1], 9.900001)
        self.assertAlmostEqual(scr[1][1], 39.900001)

    def test_screen_empty_when_all_flagged(self):
        t = np.arange(0.0, 10.0, 0.1)
        q = np.full(len(t), 256, dtype=np.int16)
        self.assertEqual(sa.reconstruct_screen_gti(t, q, [(0.0, 10.0)]),
                         [])

    def test_screen_rejects_foreign_bits(self):
        t = np.arange(0.0, 10.0, 0.1)
        q = np.zeros(len(t), dtype=np.int16)
        q[5] = 1
        with self.assertRaises(ValueError):
            sa.reconstruct_screen_gti(t, q, [(0.0, 10.0)])

    def test_screen_intersects_stdgti(self):
        t = np.arange(0.0, 30.0, 0.1)
        q = np.zeros(len(t), dtype=np.int16)
        scr = sa.reconstruct_screen_gti(t, q, [(0.0, 10.0), (20.0, 30.0)])
        self.assertEqual(len(scr), 2)
        self.assertAlmostEqual(scr[0][0], 0.0)
        self.assertAlmostEqual(scr[0][1], 10.0)
        self.assertAlmostEqual(scr[1][0], 20.0)
        self.assertAlmostEqual(scr[1][1], 29.900001)


class FragmentTests(unittest.TestCase):
    def test_fragments_build_and_match(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            events = [{"event_id": "sw_uv01_onset", "start_met": 150.0,
                       "stream": sa.STREAM_ONSET}]
            sa.write_fragments(events, [(100.0, 200.0)],
                               tmp / "events.csv", tmp / "coverage.csv")
            with open(tmp / "events.csv") as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(
                set(rows[0]),
                {"target", "stream", "clock", "event_id", "start_us"})
            self.assertEqual(rows[0]["clock"], sa.CLOCK)
            build(tmp / "events.csv", tmp / "coverage.csv", tmp / "index")
            w = tmp / "windows.csv"
            w.write_text("target,stream,clock,lo_us,hi_us,query_id\n"
                         f"AP_Col,{sa.STREAM_ONSET},{sa.CLOCK},"
                         "140000000,160000000,q1\n")
            rows = list(match(tmp / "index", w))
            self.assertEqual(rows[0]["count"], 1)
            self.assertEqual(rows[0]["coverage"], "full")

    def test_mismatched_clock_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            sa.write_fragments([{"event_id": "e1", "start_met": 150.0,
                                 "stream": sa.STREAM_ONSET}],
                               [(100.0, 200.0)],
                               tmp / "events.csv", tmp / "coverage.csv")
            build(tmp / "events.csv", tmp / "coverage.csv", tmp / "index")
            w = tmp / "windows.csv"
            w.write_text("target,stream,clock,lo_us,hi_us,query_id\n"
                         "AP_Col,Swift_UVOT_um2_onset,SomeOtherClock,"
                         "140000000,160000000,q1\n")
            with self.assertRaises(ValueError):
                list(match(tmp / "index", w))

    def test_event_outside_coverage_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            sa.write_fragments([{"event_id": "e1", "start_met": 500.0,
                                 "stream": sa.STREAM_ONSET}],
                               [(100.0, 200.0)],
                               tmp / "events.csv", tmp / "coverage.csv")
            with self.assertRaises(ValueError):
                build(tmp / "events.csv", tmp / "coverage.csv", tmp / "index")

    def test_download_records_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "src.bin"
            src.write_bytes(b"x" * 1000)
            dest = Path(tmp) / "dest.bin"
            entry = sa.download_url(src.as_uri(), dest)
            self.assertEqual(entry["bytes"], 1000)
            self.assertEqual(entry["sha256"], hashlib.sha256(b"x" * 1000).hexdigest())
            self.assertTrue(dest.exists())

    def test_project_radec_rejects_foreign_keys(self):
        # The check runs before the astropy imports, so no gate needed.
        good = {"crpix_x": 0.0, "crval_x": 0.0, "cdelt_x": 1.0,
                "crpix_y": 0.0, "crval_y": 0.0, "cdelt_y": 1.0}
        bad = dict(good, crota_deg=5.0)
        with self.assertRaisesRegex(ValueError, "unrotated-TAN"):
            sa.project_radec(0.0, 0.0, bad, 59000.0)

    def test_stale_cache_redownloads(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            src = tmp / "src"
            src.mkdir()
            (src / "f.evt").write_bytes(b"real-bytes")
            cache = tmp / "cache"
            cache.mkdir()
            (cache / "f.evt").write_bytes(b"stale-byte")
            url = (src / "f.evt").as_uri()
            h = hashlib.sha256(b"real-bytes").hexdigest()
            (cache / "manifest.json").write_text(json.dumps(
                [{"obsid": "test", "url": url, "bytes": 10, "sha256": h,
                  "cached": False}]))
            orig, sa.OBS = sa.OBS, [{"obsid": "test", "filename": "f.evt",
                                     "url": url}]
            try:
                rec = sa.download_obs("test", cache)
            finally:
                sa.OBS = orig
            self.assertFalse(rec["cached"])
            self.assertEqual((cache / "f.evt").read_bytes(), b"real-bytes")

    def test_matching_cache_accepted_without_download(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            cache = tmp / "cache"
            cache.mkdir()
            (cache / "f.evt").write_bytes(b"real-bytes")
            url = "file:///nonexistent-sky-overlap-probe/f.evt"
            h = hashlib.sha256(b"real-bytes").hexdigest()
            (cache / "manifest.json").write_text(json.dumps(
                [{"obsid": "test", "url": url, "bytes": 10, "sha256": h,
                  "cached": True}]))
            orig, sa.OBS = sa.OBS, [{"obsid": "test", "filename": "f.evt",
                                     "url": url}]
            try:
                rec = sa.download_obs("test", cache)
            finally:
                sa.OBS = orig
            # Would raise URLError if a download were attempted.
            self.assertTrue(rec["cached"])


@unittest.skipUnless(HAS_ASTROPY, "astropy not installed")
class RealFileTests(unittest.TestCase):
    @classmethod
    def setUpClass(self):
        files = real_event_files()
        if not files:
            raise unittest.SkipTest("no cached Swift event files")

    def test_gti_and_time_range(self):
        for path in real_event_files():
            with self.subTest(path=path.name):
                ev = sa.read_event_file(path)
                self.assertTrue(ev["gti"])
                for a, b in ev["gti"]:
                    self.assertLess(a, b)
                self.assertTrue(np.all(ev["time"] >= ev["tstart"] - 1.0))
                self.assertTrue(np.all(ev["time"] <= ev["tstop"] + 1.0))
                self.assertEqual(ev["filter"], "UVM2")
                self.assertEqual(ev["timesys"], "TT")

    def test_quality_flags_recorded(self):
        for path in real_event_files():
            with self.subTest(path=path.name):
                ev = sa.read_event_file(path)
                vals = set(np.unique(ev["quality"]).tolist())
                self.assertTrue(vals <= set(sa.PROTOCOL["quality_accept"]),
                                f"unexpected QUALITY values {vals}")

    def test_source_centroid_near_nominal(self):
        # With TAN projection plus proper motion the prior lands ~11 px
        # from the measured centroid on every file; 50 px flags a wrong
        # source or a broken WCS instead of silently accepting it.
        for path in real_event_files():
            with self.subTest(path=path.name):
                ev = sa.read_event_file(path)
                mjd = sa.met_to_mjd_utc(ev["tstart"], ev["utcfinit"])
                nx, ny = sa.project_radec(91.217286, -34.559937, ev["wcs"],
                                          mjd)
                t, x, y = sa.select_photons(ev["time"], ev["x"], ev["y"],
                                            ev["quality"], ev["gti"])
                cx, cy = sa.centroid_source(x, y, nx, ny)
                self.assertLess(math.hypot(cx - nx, cy - ny), 50.0)

    def test_coverage_hours_positive(self):
        total = 0.0
        for path in real_event_files():
            ev = sa.read_event_file(path)
            total += sum(b - a for a, b in ev["gti"])
        self.assertGreater(total, 0.0)

    def test_screen_separates_real_flags_exactly(self):
        # On real files the reconstructed screen keeps every Q0 photon
        # and drops every Q256 photon: the flag is a pure time screen.
        for path in real_event_files():
            with self.subTest(path=path.name):
                ev = sa.read_event_file(path)
                scr = sa.reconstruct_screen_gti(ev["time"], ev["quality"],
                                                ev["gti"])
                t, _, _ = sa.select_photons(ev["time"], ev["x"], ev["y"],
                                            ev["quality"], scr, accept=(0,))
                mask = (ev["quality"] == 0) & sa.photon_inside_gti(
                    ev["time"], scr)
                np.testing.assert_array_equal(t, ev["time"][mask])
                self.assertTrue(np.all(mask[ev["quality"] == 0]),
                                "Q0 photon outside screen")
                self.assertFalse(np.any(mask[ev["quality"] == 256]),
                                 "Q256 photon inside screen")

    def test_utcfinit_matches_caldb_clock_file(self):
        # The per-file UTCFINIT correction must agree with the mission
        # CALDB clock file (swclockcor, 10 us accuracy) at file start
        # and end. Formula: UTCF = -(C0 + C1*x + C2*x^2) us,
        # x = days since TSTART.
        # (DATE-OBS is NOT used: it applies leap seconds only and sits
        # ~17-21 s off the corrected scale on these files.)
        from astropy.io import fits
        cal = sorted(CACHE.glob("swclockcor*.fits"))
        if not cal:
            self.skipTest("no cached CALDB clock file")
        d = fits.open(cal[-1])["CLOCK_CORRECT"].data
        for path in real_event_files():
            with self.subTest(path=path.name):
                ev = sa.read_event_file(path)
                utcfs = []
                for met in (ev["tstart"], ev["tstop"]):
                    i = int(np.searchsorted(d["TSTART"], met,
                                            side="right")) - 1
                    self.assertGreaterEqual(met, d["TSTART"][i])
                    self.assertLessEqual(met, d["TSTOP"][i])
                    x = (met - d["TSTART"][i]) / 86400.0
                    utcf = -(d["C0"][i] + d["C1"][i] * x
                             + d["C2"][i] * x * x) * 1e-6
                    utcfs.append(utcf)
                    self.assertLess(abs(utcf - ev["utcfinit"]), 0.05)
                # In-file drift (measured <= 2.4 ms on these files).
                self.assertLess(abs(utcfs[1] - utcfs[0]), 0.01)


class ComparisonTests(unittest.TestCase):
    def test_match_report_finds_matches_misses_extras(self):
        ref = [{"nuv_id": 1, "tstart_bjd": 2459190.0},
               {"nuv_id": 2, "tstart_bjd": 2459191.0}]
        derived = [{"event_id": "a", "onset_bjd": 2459190.0 + 100 / 86400},
                   {"event_id": "b", "onset_bjd": 2459192.0}]
        rep = sa.match_report(derived, ref, tol_s=300.0)
        self.assertEqual(rep["matches"], [("a", 1)])
        self.assertEqual(rep["misses"], [2])
        self.assertEqual(rep["extras"], ["b"])

    def test_match_report_prefers_nearest(self):
        ref = [{"nuv_id": 1, "tstart_bjd": 2459190.0}]
        derived = [{"event_id": "a", "onset_bjd": 2459190.0 + 200 / 86400},
                   {"event_id": "b", "onset_bjd": 2459190.0 + 50 / 86400}]
        rep = sa.match_report(derived, ref, tol_s=300.0)
        self.assertEqual(rep["matches"], [("b", 1)])
        self.assertEqual(rep["extras"], ["a"])

    @unittest.skipUnless(HAS_ASTROPY, "astropy not installed")
    def test_bjd_correction_bounded(self):
        bjd = sa.met_to_bjd_tdb(np.array([628951796.22956]), -26.10584)
        jd_utc = sa.met_to_mjd_utc(628951796.22956, -26.10584) + 2400000.5
        # UTC->TDB (~69 s) plus barycentric light travel (< 500 s).
        self.assertLess(abs(float(bjd[0]) - jd_utc) * 86400, 600.0)
        bjd2 = sa.met_to_bjd_tdb(np.array([628951796.22956 + 86400.0]),
                                 -26.10584)
        self.assertAlmostEqual(float(bjd2[0] - bjd[0]), 1.0, places=4)

    def test_load_reference(self):
        ref = sa.load_reference(HERE / "reference" / "paudel_apcol_nuv.csv")
        self.assertEqual(len(ref), 16)
        self.assertEqual(ref[0]["nuv_id"], 1)
        self.assertAlmostEqual(ref[0]["tstart_bjd"], 2457000 + 1473.0841)


@unittest.skipUnless(HAS_ASTROPY, "astropy not installed")
class PipelineTests(unittest.TestCase):
    def make_event_fits(self, path, t, x, y, gti, quality=None):
        from astropy.io import fits
        q = (np.zeros(len(t), dtype=np.int16) if quality is None
             else np.asarray(quality, dtype=np.int16))
        cols = [fits.Column(name="TIME", format="1D", array=t),
                fits.Column(name="X", format="1I", array=x.astype(np.int16)),
                fits.Column(name="Y", format="1I", array=y.astype(np.int16)),
                fits.Column(name="QUALITY", format="1I", array=q)]
        ev = fits.BinTableHDU.from_columns(cols, name="EVENTS")
        ev.header["FILTER"] = "UVM2"
        ev.header["TIMESYS"] = "TT"
        ev.header["OBS_ID"] = "00000000000"
        ev.header["DEADC"] = 1.0
        ev.header["CLOCKAPP"] = False
        ev.header["UTCFINIT"] = -22.0
        ev.header["MJDREFI"] = 51910.0
        ev.header["MJDREFF"] = 0.00074287037
        ev.header["TSTART"] = gti[0][0]
        ev.header["TSTOP"] = gti[-1][1]
        ev.header["DATE-OBS"] = "2020-12-06T12:49:51"
        ev.header["TCRPX6"] = 2000.5
        ev.header["TCRVL6"] = sa.APCOL_RA
        ev.header["TCDLT6"] = -0.0001394444
        ev.header["TCRPX7"] = 2000.5
        ev.header["TCRVL7"] = sa.APCOL_DEC
        ev.header["TCDLT7"] = 0.0001394444
        a = np.array([g[0] for g in gti])
        b = np.array([g[1] for g in gti])
        gti_hdu = fits.BinTableHDU.from_columns(
            [fits.Column(name="START", format="1D", array=a),
             fits.Column(name="STOP", format="1D", array=b)], name="STDGTI")
        fits.HDUList([fits.PrimaryHDU(), ev, gti_hdu]).writeto(path)

    def test_process_file_mission_screen(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "synth.evt"
            t, x, y = synth_events(21, 1500.0, 0.05,
                                   flare=(1000.0, 15.0, 400.0),
                                   cx=2005.0, cy=1998.0)
            q = np.zeros(len(t), dtype=np.int16)
            q[t < 750.0] = 256
            self.make_event_fits(path, t, x, y, [(0.0, 1500.0)],
                                 quality=q)
            res = sa.process_file(path, screen="mission")
            self.assertEqual(res["screen"]["mode"], "mission")
            self.assertLess(res["n_kept"], res["n_photons"])
            self.assertLess(res["screen"]["exposure_s"], 1500.0)
            self.assertGreater(res["screen"]["exposure_s"], 0.0)
            for a, b in res["gti"]:
                self.assertGreaterEqual(a, 750.0)
            self.assertEqual(len(res["events"]), 1)
            self.assertGreaterEqual(res["events"][0]["onset_met"], 750.0)
            with self.assertRaises(ValueError):
                sa.process_file(path, screen="bogus")

    def test_process_synthetic_fits_finds_flare(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "synth.evt"
            t, x, y = synth_events(21, 1500.0, 0.05,
                                   flare=(700.0, 15.0, 400.0),
                                   cx=2005.0, cy=1998.0)
            self.make_event_fits(path, t, x, y, [(0.0, 1500.0)])
            res = sa.process_file(path)
            self.assertEqual(res["obsid"], "00000000000")
            self.assertEqual(len(res["events"]), 1)
            ev = res["events"][0]
            self.assertLessEqual(abs(ev["onset_met"] - 700.0), 60.0)
            self.assertIn("onset_bjd", ev)

    def test_run_pipeline_writes_fragments(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            t, x, y = synth_events(21, 1500.0, 0.05,
                                   flare=(700.0, 15.0, 400.0),
                                   cx=2005.0, cy=1998.0)
            self.make_event_fits(tmp / "a.evt", t, x, y, [(0.0, 1500.0)])
            summary = sa.run_pipeline(tmp, tmp / "events.csv",
                                      tmp / "coverage.csv")
            self.assertEqual(summary["n_files"], 1)
            self.assertEqual(len(summary["derived"]), 1)
            build(tmp / "events.csv", tmp / "coverage.csv", tmp / "index")
            # The sidecar persists the recorded count and duration.
            with open(tmp / "events_bjd.csv", newline="") as f:
                side = list(csv.DictReader(f))
            self.assertEqual(len(side), 1)
            ev = summary["derived"][0]
            self.assertEqual(int(side[0]["nbins"]), ev["nbins"])
            self.assertAlmostEqual(float(side[0]["duration_s"]),
                                   ev["duration_s"])

    def test_missing_stdgti_raises_clear_error(self):
        from astropy.io import fits
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "nogti.evt"
            z = np.zeros(10, dtype=np.int16)
            cols = [fits.Column(name="TIME", format="1D",
                                array=np.arange(10, dtype=float)),
                    fits.Column(name="X", format="1I", array=z),
                    fits.Column(name="Y", format="1I", array=z),
                    fits.Column(name="QUALITY", format="1I", array=z)]
            ev = fits.BinTableHDU.from_columns(cols, name="EVENTS")
            ev.header["UTCFINIT"] = -22.0
            ev.header["MJDREFF"] = 0.00074287037
            fits.HDUList([fits.PrimaryHDU(), ev]).writeto(path)
            with self.assertRaisesRegex(ValueError, "no STDGTI"):
                sa.read_event_file(path)

    def test_bad_mjdreff_raises_clear_error(self):
        from astropy.io import fits
        z = np.zeros(10, dtype=np.int16)
        cols = [fits.Column(name="TIME", format="1D",
                            array=np.arange(10, dtype=float)),
                fits.Column(name="X", format="1I", array=z),
                fits.Column(name="Y", format="1I", array=z),
                fits.Column(name="QUALITY", format="1I", array=z)]
        with tempfile.TemporaryDirectory() as tmp:
            for tag, reff in (("missing", None), ("wrong", 0.5)):
                path = Path(tmp) / f"reff_{tag}.evt"
                ev = fits.BinTableHDU.from_columns(cols, name="EVENTS")
                ev.header["UTCFINIT"] = -22.0
                if reff is not None:
                    ev.header["MJDREFF"] = reff
                fits.HDUList([fits.PrimaryHDU(), ev]).writeto(path)
                with self.assertRaisesRegex(ValueError, "MJDREFF", msg=tag):
                    sa.read_event_file(path)

    def test_rotated_wcs_raises_clear_error(self):
        from astropy.io import fits
        z = np.zeros(10, dtype=np.int16)
        cols = [fits.Column(name="TIME", format="1D",
                            array=np.arange(10, dtype=float)),
                fits.Column(name="X", format="1I", array=z),
                fits.Column(name="Y", format="1I", array=z),
                fits.Column(name="QUALITY", format="1I", array=z)]
        with tempfile.TemporaryDirectory() as tmp:
            for key, val in (("TCROT6", 5.0), ("TPC1_6", 0.9),
                               ("CROTA6", 5.0), ("TCD6_6", 1.0)):
                path = Path(tmp) / f"rot_{key}.evt"
                ev = fits.BinTableHDU.from_columns(cols, name="EVENTS")
                ev.header["UTCFINIT"] = -22.0
                ev.header["MJDREFF"] = 0.00074287037
                ev.header[key] = val
                gti = fits.BinTableHDU.from_columns([
                    fits.Column(name="START", format="1D", array=[0.0]),
                    fits.Column(name="STOP", format="1D", array=[9.0])],
                    name="STDGTI")
                fits.HDUList([fits.PrimaryHDU(), ev, gti]).writeto(path)
                with self.assertRaisesRegex(ValueError,
                                            "rotated WCS|CD-matrix WCS"):
                    sa.read_event_file(path)


if __name__ == "__main__":
    unittest.main()
