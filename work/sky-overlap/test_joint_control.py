"""Tests for joint_control.py (stdlib + numpy only)."""
import csv
import sys
import tempfile
import unittest
from pathlib import Path

import joint_control as jc


def write_csv(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


EVENTS = [["AP_Col", "Swift_UVOT_um2_onset", "c", "e1_onset",
           "628951796000000"]]
SIDECAR = [["e1_onset", "00095733003", "-26.10584", "628951796.0",
            "628951800.0", "628951810.0", "2459190.040", "2459190.0401",
            "2459190.0402"]]


def run_main(sidecar, out):
    argv = sys.argv
    sys.argv = ["joint_control.py", str(sidecar), str(out)]
    try:
        jc.main()
    finally:
        sys.argv = argv


class CrossCheckTests(unittest.TestCase):
    def test_matching_sidecar_writes_windows(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            write_csv(tmp / "events_swift.csv",
                      ["target", "stream", "clock", "event_id", "start_us"],
                      EVENTS)
            write_csv(tmp / "events_swift_bjd.csv",
                      ["event_id", "obsid", "utcfinit_s", "onset_met",
                       "peak_met", "end_met", "onset_bjd", "peak_bjd",
                       "end_bjd"], SIDECAR)
            run_main(tmp / "events_swift_bjd.csv", tmp / "w.csv")
            rows = list(csv.DictReader(open(tmp / "w.csv")))
            self.assertEqual(len(rows), 2)  # one window per TESS stream

    def test_diverged_sidecar_raises(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            write_csv(tmp / "events_swift.csv",
                      ["target", "stream", "clock", "event_id", "start_us"],
                      EVENTS)
            bad = [row[:] for row in SIDECAR]
            bad[0][3] = "628951900.0"  # 104 s off the fragment MET
            write_csv(tmp / "events_swift_bjd.csv",
                      ["event_id", "obsid", "utcfinit_s", "onset_met",
                       "peak_met", "end_met", "onset_bjd", "peak_bjd",
                       "end_bjd"], bad)
            with self.assertRaises(ValueError):
                run_main(tmp / "events_swift_bjd.csv", tmp / "w.csv")

    def test_sidecar_name_enforced(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            write_csv(tmp / "weird.csv", ["event_id"], [])
            with self.assertRaises(ValueError):
                run_main(tmp / "weird.csv", tmp / "w.csv")


if __name__ == "__main__":
    unittest.main()
