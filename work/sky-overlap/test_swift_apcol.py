"""Tests for the Swift/UVOT AP Col adapter. Run with python3 -B -m unittest -v.

Pure-logic tests need only NumPy. FITS/network tests skip cleanly when
astropy or the cache files are unavailable, so the existing suite stays green
on a bare interpreter.
"""
import csv
import hashlib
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
            "search_radius_pix": 150.0,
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
        self.assertIn("TT", sa.CLOCK)
        self.assertIn("uncorrected", sa.CLOCK)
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

    def test_met_to_mjd_epoch(self):
        # MET 0 == 2001-01-01T00:00:00 TT == MJD 51910.00074287037
        self.assertAlmostEqual(sa.met_to_mjd(0.0), 51910.00074287037, places=9)

    def test_met_to_mjd_known_date(self):
        # DATE-OBS of 00095733003 is 2020-12-06T12:49:51 UTC; MET->MJD(TT)
        # must land on 2020-12-06 (TT-UTC ~69s cannot move the day).
        import datetime
        mjd = sa.met_to_mjd(628951796.22956)
        day = datetime.date(1858, 11, 17) + datetime.timedelta(days=mjd)
        self.assertEqual((day.year, day.month, day.day), (2020, 12, 6))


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
                               cx=2050.0, cy=1970.0)
        cx, cy = sa.centroid_source(x, y, 2000.0, 2000.0)
        self.assertLess(abs(cx - 2050.0), 3.0)
        self.assertLess(abs(cy - 1970.0), 3.0)

    def test_centroid_rejects_empty_field(self):
        with self.assertRaises(ValueError):
            sa.centroid_source(np.array([]), np.array([]), 2000.0, 2000.0)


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
        for path in real_event_files():
            with self.subTest(path=path.name):
                ev = sa.read_event_file(path)
                nx, ny = sa.project_radec(91.217286, -34.559937, ev["wcs"])
                cx, cy = sa.centroid_source(ev["x"], ev["y"], nx, ny)
                self.assertLess(math.hypot(cx - nx, cy - ny),
                                sa.PROTOCOL["search_radius_pix"])

    def test_coverage_hours_positive(self):
        total = 0.0
        for path in real_event_files():
            ev = sa.read_event_file(path)
            total += sum(b - a for a, b in ev["gti"])
        self.assertGreater(total, 0.0)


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
        bjd = sa.met_to_bjd_tdb(np.array([628951796.22956]))
        jd_geo = sa.met_to_mjd(628951796.22956) + 2400000.5
        self.assertLess(abs(float(bjd[0]) - jd_geo) * 86400, 600.0)
        bjd2 = sa.met_to_bjd_tdb(np.array([628951796.22956 + 86400.0]))
        self.assertAlmostEqual(float(bjd2[0] - bjd[0]), 1.0, places=4)

    def test_load_reference(self):
        ref = sa.load_reference(HERE / "reference" / "paudel_apcol_nuv.csv")
        self.assertEqual(len(ref), 16)
        self.assertEqual(ref[0]["nuv_id"], 1)
        self.assertAlmostEqual(ref[0]["tstart_bjd"], 2457000 + 1473.0841)


@unittest.skipUnless(HAS_ASTROPY, "astropy not installed")
class PipelineTests(unittest.TestCase):
    def make_event_fits(self, path, t, x, y, gti):
        from astropy.io import fits
        q = np.zeros(len(t), dtype=np.int16)
        cols = [fits.Column(name="TIME", format="1D", array=t),
                fits.Column(name="X", format="1I", array=x.astype(np.int16)),
                fits.Column(name="Y", format="1I", array=y.astype(np.int16)),
                fits.Column(name="QUALITY", format="1I", array=q)]
        ev = fits.BinTableHDU.from_columns(cols, name="EVENTS")
        ev.header["FILTER"] = "UVM2"
        ev.header["TIMESYS"] = "TT"
        ev.header["OBS_ID"] = "00000000000"
        ev.header["DEADC"] = 1.0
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


if __name__ == "__main__":
    unittest.main()
