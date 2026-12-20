"""Tests for control.py (stdlib + numpy only; stubbed pipeline)."""
import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import control


def stub_factory(q, events):
    def process(path, ra, dec):
        return {"obsid": Path(path).stem, "gti": [(0.0, 100.0)],
                "quiescent": q, "events": events,
                "exposure_s": 100.0}
    return process


class ControlTests(unittest.TestCase):
    def test_coords_arcsec_scale(self):
        ra, dec = control.control_coords("E")
        # 120 arcsec RA at dec -34.5, deprojected.
        self.assertAlmostEqual((ra - 91.217286) * 3600.0 * 0.824, 120.0,
                               places=0)
        _, dec_n = control.control_coords("N")
        self.assertAlmostEqual(dec_n - (-34.559937), 120.0 / 3600.0)

    def test_clean_gate_and_fragments(self):
        with tempfile.TemporaryDirectory() as tmp:
            cache = Path(tmp) / "cache"
            cache.mkdir()
            (cache / "f1.evt.gz").touch()
            out = Path(tmp) / "out"
            ev = [{"onset_met": 10.0, "peak_met": 15.0, "end_met": 20.0}]
            summary = control.run_control(
                cache, out, process_fn=stub_factory(0.01, ev))
            for name, s in summary.items():
                self.assertTrue(s["clean"])
                self.assertEqual(s["n_triggers"], 1)
                frag = out / f"control_{name}_events.csv"
                with open(frag, newline="") as f:
                    rows = list(csv.DictReader(f))
                self.assertEqual(len(rows), 3)  # onset/peak/end
                self.assertEqual(rows[0]["target"], f"AP_Col_ctrl_{name}")
                self.assertTrue((out / f"control_{name}_coverage.csv")
                                .exists())
            self.assertTrue((out / "control_summary.json").exists())

    def test_contaminated_excluded(self):
        with tempfile.TemporaryDirectory() as tmp:
            cache = Path(tmp) / "cache"
            cache.mkdir()
            (cache / "f1.evt.gz").touch()
            out = Path(tmp) / "out"
            summary = control.run_control(
                cache, out, process_fn=stub_factory(0.7, []))
            for s in summary.values():
                self.assertFalse(s["clean"])
                self.assertEqual(s["n_triggers"], 0)

    def test_no_files_fails_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError):
                control.run_control(tmp, str(Path(tmp) / "out"))


if __name__ == "__main__":
    unittest.main()
