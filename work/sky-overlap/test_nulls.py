"""Tests for nulls.py (stdlib + numpy only; synthetic fixtures)."""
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
import nulls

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
    onsets = [BASE_BJD, BASE_BJD + 0.01]
    mets = [600000000.0, 600000864.0]
    ids = ["T1", "T2"]
    centers = [center_us(b) for b in onsets]
    write_csv(tmp / "trig.csv",
              ["target", "stream", "clock", "event_id", "start_us"],
              [["AP_Col", sa.STREAM_ONSET, "c", i,
                str(int(m * 1_000_000))]
               for i, m in zip(ids, mets)])
    write_csv(tmp / "trig_bjd.csv",
              ["event_id", "obsid", "utcfinit_s", "onset_met", "peak_met",
               "end_met", "onset_bjd", "peak_bjd", "end_bjd"],
              [[i, "AAA", "-26.0", repr(m), repr(m + 10.0),
                repr(m + 20.0), repr(b), repr(b + 10.0 / 86400.0),
                repr(b + 20.0 / 86400.0)]
               for i, m, b in zip(ids, mets, onsets)])
    write_csv(tmp / "tess_events.csv",
              ["target", "stream", "clock", "event_id", "start_us"],
              [[ta.TARGET, ta.STREAM_120S, ta.CLOCK, "E120",
                str(centers[0] + 60_000_000)]])
    write_csv(tmp / "tess_coverage.csv",
              ["target", "stream", "clock", "lo_us", "hi_us"],
              [[ta.TARGET, ta.STREAM_120S, ta.CLOCK,
                str(centers[0] - 400_000_000),
                str(centers[0] + 400_000_000)],
               [ta.TARGET, ta.STREAM_120S, ta.CLOCK,
                str(centers[1] - 400_000_000),
                str(centers[1] + 400_000_000)],
               [ta.TARGET, ta.STREAM_20S, ta.CLOCK,
                str(centers[0] - 400_000_000),
                str(centers[0] + 400_000_000)]])
    mu = [int(m * 1_000_000) for m in mets]
    write_csv(tmp / "swift_coverage.csv",
              ["target", "stream", "clock", "lo_us", "hi_us"],
              [["AP_Col", sa.STREAM_ONSET, "c",
                str(u - 300_000_000), str(u + 300_000_000)]
               for u in mu])
    return tmp


class NullTests(unittest.TestCase):
    def run_nulls(self, n=10):
        with tempfile.TemporaryDirectory() as tmp:
            d = fixture(tmp)
            out = str(d / "null.csv")
            res = nulls.run(str(d / "trig_bjd.csv"),
                            str(d / "tess_events.csv"),
                            str(d / "tess_coverage.csv"),
                            str(d / "swift_coverage.csv"), out,
                            n_trials=n, seed=11, shift_range_s=5000.0,
                            dead_zone_s=1200.0)
            with open(out, newline="") as f:
                rows = list(csv.DictReader(f))
            return res, rows

    def test_trial_zero_is_observed(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = fixture(tmp)
            obs = ja.analyze(str(d / "trig_bjd.csv"),
                             str(d / "tess_events.csv"),
                             str(d / "tess_coverage.csv"),
                             str(d / "swift_coverage.csv"),
                             str(d / "o.csv"))
            n_hit = sum(1 for r in obs
                        if r["stream"] == ta.STREAM_120S
                        and r["count"] != "0")
            res, rows = self.run_nulls()
            t0 = [r for r in rows if r["trial"] == "0"
                  and r["stream"] == ta.STREAM_120S]
            self.assertEqual(len(t0), 1)
            self.assertEqual(float(t0[0]["delta_s"]), 0.0)
            self.assertEqual(int(t0[0]["hits"]), n_hit)

    def test_dead_zone_and_determinism(self):
        res, rows = self.run_nulls()
        deltas = [float(r["delta_s"]) for r in rows if r["trial"] != "0"]
        self.assertTrue(all(abs(x) >= 1200.0 for x in deltas))
        self.assertTrue(all(abs(x) <= 5000.0 for x in deltas))
        res2, rows2 = self.run_nulls()
        self.assertEqual([r["delta_s"] for r in rows],
                         [r["delta_s"] for r in rows2])
        self.assertEqual(res, res2)

    def test_summary_shape(self):
        res, rows = self.run_nulls()
        self.assertEqual(len(rows), 11 * 2)  # trial 0 + 10, two streams
        for stream in (ta.STREAM_120S, ta.STREAM_20S):
            s = res[stream]
            self.assertIn("null_eligible", s)
            self.assertIn("p_value", s)
            self.assertLessEqual(s["null_rate"], 1.0)
            self.assertGreaterEqual(s["null_rate"], 0.0)

    def test_binomial_tail(self):
        self.assertAlmostEqual(nulls.binomial_tail(9, 0, 0.0), 1.0)
        self.assertAlmostEqual(nulls.binomial_tail(9, 1, 0.0), 0.0)
        self.assertAlmostEqual(nulls.binomial_tail(2, 2, 0.5), 0.25)
        self.assertAlmostEqual(nulls.binomial_tail(9, 0, 0.1), 1.0)


if __name__ == "__main__":
    unittest.main()
