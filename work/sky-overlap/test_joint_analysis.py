"""Tests for joint_analysis.py (stdlib + numpy only)."""
import csv
import sys
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import tess_apcol as ta
import swift_apcol as sa

import joint_analysis as ja

US_PER_DAY = 86_400_000_000
BASE_BJD = 2459000.0


def center_us(bjd):
    return int(Decimal(str(bjd - 2457000.0)) * US_PER_DAY)


def write_csv(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def fixture(tmp):
    tmp = Path(tmp)
    onsets = [BASE_BJD + k * 0.01 for k in range(4)]
    mets = [600000000.0 + k * 1000.0 for k in range(4)]
    obsids = ["AAA", "AAA", "BBB", "BBB"]
    ids = ["T1", "T2", "T3", "T4"]
    centers = [center_us(b) for b in onsets]
    # Fragment matching the trigger sidecar (joint_control cross-check).
    write_csv(tmp / "events_trig.csv",
              ["target", "stream", "clock", "event_id", "start_us"],
              [["AP_Col", sa.STREAM_ONSET, "c", i,
                str(int(m * 1_000_000))]
               for i, m in zip(ids, mets)])
    sidecar = [[i, o, "-26.0", repr(m), repr(m + 10.0), repr(m + 20.0),
                repr(b), repr(b + 10.0 / 86400.0), repr(b + 20.0 / 86400.0)]
               for i, o, m, b in zip(ids, obsids, mets, onsets)]
    write_csv(tmp / "events_trig_bjd.csv",
              ["event_id", "obsid", "utcfinit_s", "onset_met", "peak_met",
               "end_met", "onset_bjd", "peak_bjd", "end_bjd"], sidecar)
    # TESS events: T1 has a 120 s hit at +60 s and a 20 s hit at +90 s.
    write_csv(tmp / "tess_events.csv",
              ["target", "stream", "clock", "event_id", "start_us"],
              [[ta.TARGET, ta.STREAM_120S, ta.CLOCK, "E120",
                str(centers[0] + 60_000_000)],
               [ta.TARGET, ta.STREAM_20S, ta.CLOCK, "E20",
                str(centers[0] + 90_000_000)]])
    # TESS coverage: T1/T2 full on 120 s, T4 half, T3 none; 20 s T1 only.
    cov = [
        [ta.TARGET, ta.STREAM_120S, ta.CLOCK,
         str(centers[0] - 400_000_000), str(centers[0] + 400_000_000)],
        [ta.TARGET, ta.STREAM_120S, ta.CLOCK,
         str(centers[1] - 400_000_000), str(centers[1] + 400_000_000)],
        [ta.TARGET, ta.STREAM_120S, ta.CLOCK,
         str(centers[3] - 300_000_000), str(centers[3])],
        [ta.TARGET, ta.STREAM_20S, ta.CLOCK,
         str(centers[0] - 400_000_000), str(centers[0] + 400_000_000)],
    ]
    write_csv(tmp / "tess_coverage.csv",
              ["target", "stream", "clock", "lo_us", "hi_us"], cov)
    # Swift coverage (MET us): T1 half, the rest full.
    mu = [int(m * 1_000_000) for m in mets]
    write_csv(tmp / "swift_coverage.csv",
              ["target", "stream", "clock", "lo_us", "hi_us"],
              [["AP_Col", sa.STREAM_ONSET, "c",
                str(mu[0] - 300_000_000), str(mu[0])]
               ] + [["AP_Col", sa.STREAM_ONSET, "c",
                     str(u - 300_000_000), str(u + 300_000_000)]
                    for u in mu[1:]])
    # v3 sidecar: T1 measurable, T4 shifted +10 s, T2/T3 unmeasurable.
    v3 = [[ids[0], obsids[0], "-26.0", repr(mets[0]),
           repr(mets[0] + 10.0), repr(mets[0] + 20.0), repr(onsets[0]),
           repr(onsets[0] + 10.0 / 86400.0), repr(onsets[0] + 20.0 / 86400.0)],
          [ids[3], obsids[3], "-26.0", repr(mets[3] + 10.0),
           repr(mets[3] + 20.0), repr(mets[3] + 30.0),
           repr(onsets[3] + 10.0 / 86400.0),
           repr(onsets[3] + 20.0 / 86400.0),
           repr(onsets[3] + 30.0 / 86400.0)]]
    write_csv(tmp / "events_v3_bjd.csv",
              ["event_id", "obsid", "utcfinit_s", "onset_met", "peak_met",
               "end_met", "onset_bjd", "peak_bjd", "end_bjd"], v3)
    # Published row matching T1 (+100 s).
    write_csv(tmp / "ref.csv",
              ["nuv_id", "tstart", "tstop", "duration_min", "peak_flux",
               "amplitude", "energy", "has_optical_counterpart"],
              [["7", repr(onsets[0] - 2457000.0 - 100.0 / 86400.0),
                repr(onsets[0] - 2457000.0), "4.0", "25.0", "39.0", "3.8",
                "1"]])
    return tmp


class FractionTests(unittest.TestCase):
    def test_coverage_fraction(self):
        iv = [(0, 10), (20, 30)]
        self.assertAlmostEqual(ja.coverage_fraction(iv, 5, 25), 0.5)
        self.assertAlmostEqual(ja.coverage_fraction(iv, 0, 30),
                               20.0 / 30.0)
        self.assertAlmostEqual(ja.coverage_fraction([], 0, 10), 0.0)
        self.assertAlmostEqual(ja.coverage_fraction([(0, 10)], 0, 10), 1.0)
        # Adjacent intervals merge.
        self.assertAlmostEqual(ja.coverage_fraction([(0, 10), (10, 20)],
                                                    0, 20), 1.0)


class AnalyzeTests(unittest.TestCase):
    def rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = fixture(tmp)
            rows = ja.analyze(str(d / "events_trig_bjd.csv"),
                              str(d / "tess_events.csv"),
                              str(d / "tess_coverage.csv"),
                              str(d / "swift_coverage.csv"),
                              str(d / "out.csv"),
                              v3_sidecar_path=str(d / "events_v3_bjd.csv"),
                              ref_path=str(d / "ref.csv"))
            self.assertTrue((d / "out.csv").exists())
            return rows

    def test_per_trigger_rows(self):
        rows = {(r["trigger_id"], r["stream"]): r for r in self.rows()}
        self.assertEqual(len(rows), 8)
        t1 = rows[("T1", ta.STREAM_120S)]
        self.assertEqual(t1["coverage_state"], "full")
        self.assertAlmostEqual(float(t1["covered_frac"]), 1.0)
        self.assertEqual(t1["eligible"], "True")
        self.assertEqual(t1["count"], "1")
        self.assertEqual(t1["counterpart_ids"], "E120")
        self.assertEqual(t1["offsets_s"], "60.00")
        self.assertEqual(t1["published_uv"], "7")
        self.assertEqual(t1["v3_status"], "measurable")
        self.assertAlmostEqual(float(t1["swift_cover_frac"]), 0.5)
        # 20 s consistency hit on T1.
        t1f = rows[("T1", ta.STREAM_20S)]
        self.assertEqual(t1f["count"], "1")
        self.assertEqual(t1f["offsets_s"], "90.00")
        # T2: eligible non-detection; repeat of T1's obsid; no v3 pair.
        t2 = rows[("T2", ta.STREAM_120S)]
        self.assertEqual(t2["eligible"], "True")
        self.assertEqual(t2["count"], "0")
        self.assertEqual(t2["counterpart_ids"], "")
        self.assertEqual(t2["v3_status"], "unmeasurable")
        self.assertEqual(t2["published_uv"], "")
        # T3: not eligible (no coverage).
        t3 = rows[("T3", ta.STREAM_120S)]
        self.assertEqual(t3["coverage_state"], "none")
        self.assertEqual(t3["eligible"], "False")
        self.assertEqual(t3["count"], "0")
        # T4: censored (half-covered) non-detection; v3 shifted +10 s.
        t4 = rows[("T4", ta.STREAM_120S)]
        self.assertEqual(t4["coverage_state"], "partial")
        self.assertAlmostEqual(float(t4["covered_frac"]), 0.5)
        self.assertEqual(t4["eligible"], "True")
        self.assertEqual(t4["v3_status"], "measurable")
        self.assertAlmostEqual(float(t4["v3_onset_met"]),
                               600003000.0 + 10.0)
        # 20 s has no T2 coverage: independently not eligible.
        self.assertEqual(rows[("T2", ta.STREAM_20S)]["eligible"], "False")


class EmptyTests(unittest.TestCase):
    def test_empty_sidecar_fails_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            write_csv(d / "empty_bjd.csv",
                      ["event_id", "obsid", "utcfinit_s", "onset_met",
                       "peak_met", "end_met", "onset_bjd", "peak_bjd",
                       "end_bjd"], [])
            write_csv(d / "ev.csv",
                      ["target", "stream", "clock", "event_id", "start_us"],
                      [])
            write_csv(d / "cov.csv",
                      ["target", "stream", "clock", "lo_us", "hi_us"], [])
            with self.assertRaises(ValueError):
                ja.analyze(str(d / "empty_bjd.csv"), str(d / "ev.csv"),
                           str(d / "cov.csv"), str(d / "cov.csv"),
                           str(d / "out.csv"))


if __name__ == "__main__":
    unittest.main()
