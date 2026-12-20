"""Tests for sensitivity_plot.py (render needs matplotlib)."""
import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import sensitivity_plot as sp

try:
    import matplotlib  # noqa: F401
    HAS_MPL = True
except ImportError:
    HAS_MPL = False


def ledger(tmp, rows):
    p = Path(tmp) / "rec.csv"
    with open(p, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["side", "stream", "trial", "file", "flare_id",
                    "t0_native", "peak_k", "peak_abs", "tau_s",
                    "placement", "gap_dist_s", "status", "onset_err_s",
                    "end_err_s", "matched_id"])
        w.writerows(rows)
    return str(p)


def row(stream, k, tau, place, status):
    return ["tess", stream, "t", "f", "f0", "0", str(k), "1",
            str(tau), place, "99", status, "", "", ""]


class SensitivityTests(unittest.TestCase):
    def test_wilson_edges(self):
        lo, hi = sp.wilson(0, 0)
        self.assertEqual((lo, hi), (0.0, 1.0))
        lo, hi = sp.wilson(100, 100)
        self.assertLess(lo, 1.0)
        self.assertAlmostEqual(hi, 1.0)
        lo, hi = sp.wilson(100, 0)
        self.assertAlmostEqual(lo, 0.0)
        self.assertGreater(hi, 0.0)

    def test_load_cells(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = ledger(tmp, [row("S", 5.0, 60.0, "quiet", "hit"),
                             row("S", 5.0, 60.0, "quiet", "miss"),
                             row("S", 5.0, 60.0, "quiet", "ambiguous")])
            cells = sp.load_cells([p])
        # Ambiguous stays in the denominator, not the numerator.
        self.assertEqual(cells[("S", 5.0, 60.0, "quiet")], (3, 1))

    @unittest.skipUnless(HAS_MPL, "needs matplotlib")
    def test_render_smoke(self):
        with tempfile.TemporaryDirectory() as tmp:
            rows = []
            for stream, _ in sp.PANELS:
                for k in (3.0, 13.0):
                    for tau in (30.0, 120.0):
                        rows.append(row(stream, k, tau, "quiet", "hit"))
                        rows.append(row(stream, k, tau, "quiet", "miss"))
                rows.append(row(stream, 5.0, 60.0, "near-gap", "hit"))
            p = ledger(tmp, rows)
            out = str(Path(tmp) / "s.png")
            sp.render(sp.load_cells([p]), out)
            self.assertTrue(Path(out).exists())


if __name__ == "__main__":
    unittest.main()
