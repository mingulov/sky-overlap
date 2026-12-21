"""Tests for inject.py (stdlib + numpy only; synthetic fixtures)."""
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import inject as inj


def quiet_swift(seed=7):
    """Synthetic quiet Swift photons: 0.7 c/s source + flat background."""
    rng = np.random.default_rng(seed)
    span = 2000.0
    n_src = rng.poisson(0.7 * span)
    t_src = rng.uniform(0, span, n_src)
    xy_src = rng.normal(50.0, 2.5, (n_src, 2))
    n_bg = rng.poisson(0.75 * span)
    t_bg = rng.uniform(0, span, n_bg)
    xy_bg = rng.uniform(0, 100, (n_bg, 2))
    t = np.concatenate([t_src, t_bg])
    xy = np.concatenate([xy_src, xy_bg])
    return t, xy[:, 0], xy[:, 1], [(0.0, span)]


def quiet_tess(seed=11, n=500, cadence_s=120.0):
    rng = np.random.default_rng(seed)
    time = 2000.0 + np.arange(n) * cadence_s / 86400.0
    flux = 1.0 + rng.normal(0, 0.001, n)
    return time, flux, np.ones(n, dtype=bool), np.arange(n)


class FredTests(unittest.TestCase):
    def test_sample_moments(self):
        rng = np.random.default_rng(3)
        t = inj.fred_times(rng, 1000.0, 5.0, 60.0)
        self.assertTrue(np.all(t >= 1000.0))
        # Poisson count near peak*tau; exponential mean near tau.
        self.assertLess(abs(len(t) - 300.0), 5 * np.sqrt(300.0))
        self.assertLess(abs(float(np.mean(t - 1000.0)) - 60.0), 15.0)

    def test_flux_shape(self):
        t = np.array([999.0, 1000.0, 1060.0, 1120.0])
        f = inj.fred_flux(t, 1000.0, 2.0, 60.0)
        self.assertEqual(f[0], 0.0)
        self.assertAlmostEqual(f[1], 2.0)
        self.assertAlmostEqual(f[2], 2.0 / np.e)
        self.assertAlmostEqual(f[3], 2.0 / np.e ** 2)


class SwiftTrialTests(unittest.TestCase):
    def test_strong_detected_weak_missed(self):
        t, x, y, gti = quiet_swift()
        base = inj.swift_trial(t, x, y, gti, 1.0, 50.0, 50.0, [])
        self.assertEqual(base["events"], [])
        q, sig = base["quiescent"], base["sigma_typ"]
        rng = np.random.default_rng(23)
        got = inj.swift_trial(t, x, y, gti, 1.0, 50.0, 50.0,
                              [(1000.0, 13 * sig, 60.0, rng)])
        self.assertEqual(len(got["events"]), 1)
        self.assertLess(abs(got["events"][0]["onset_met"] - 1000.0), 30.0)
        rng = np.random.default_rng(23)
        miss = inj.swift_trial(t, x, y, gti, 1.0, 50.0, 50.0,
                               [(1000.0, 0.5 * sig, 60.0, rng)])
        self.assertEqual(miss["events"], [])

    def test_peak_is_excess_only(self):
        # Grid peaks are EXCESS over quiescent (quiescent is not even a
        # parameter, so counting it twice is unrepresentable), and the
        # trial realizes peak*tau photons on top of the data.
        self.assertAlmostEqual(inj.swift_excess_peak(0.3, 13.0), 3.9)
        t, x, y, gti = quiet_swift()
        base = inj.swift_trial(t, x, y, gti, 1.0, 50.0, 50.0, [])
        sig = base["sigma_typ"]
        rng = np.random.default_rng(23)
        got = inj.swift_trial(t, x, y, gti, 1.0, 50.0, 50.0,
                              [(1000.0, 13 * sig, 60.0, rng)])
        expect = 13 * sig * 60.0
        self.assertLess(abs(got["n_injected"] - expect),
                        5 * np.sqrt(expect))


class TessTrialTests(unittest.TestCase):
    def test_long_detected_short_missed(self):
        time, flux, good, cad = quiet_tess()
        base = inj.tess_trial(time, flux, good, 120.0, cad, [])
        self.assertEqual(base, [])
        sig0 = inj.tess_sigma0(flux)
        t0 = time[250]
        # tau 480 s: two consecutive cadences clear 5 sigma.
        got = inj.tess_trial(time, flux, good, 120.0, cad,
                             [(t0, 13 * sig0, 480.0)])
        self.assertEqual(len(got), 1)
        err = got[0]["start_us"] / 1e6 - t0 * 86400.0
        self.assertLess(abs(err), 2 * 120.0)
        # tau 30 s: single-cadence spike, below min duration.
        miss = inj.tess_trial(time, flux, good, 120.0, cad,
                              [(t0, 13 * sig0, 30.0)])
        self.assertEqual(miss, [])


class MatchTests(unittest.TestCase):
    def test_hit_miss_ambiguous(self):
        truth = [{"t0": 1000.0, "tau": 60.0, "id": "a"},
                 {"t0": 2000.0, "tau": 60.0, "id": "b"},
                 {"t0": 3000.0, "tau": 60.0, "id": "c"}]
        det = [{"onset": 1005.0, "end": 1120.0, "id": "d1"},
               {"onset": 3010.0, "end": 3120.0, "id": "d2"}]
        base = [{"onset": 3012.0, "end": 3125.0}]
        rows = inj.match_injections(det, base, truth, 60.0)
        by_id = {r["id"]: r for r in rows}
        self.assertEqual(by_id["a"]["status"], "hit")
        self.assertAlmostEqual(by_id["a"]["onset_err"], 5.0)
        self.assertAlmostEqual(by_id["b"]["status"], "miss")
        self.assertEqual(by_id["c"]["status"], "ambiguous")

    def test_nearest_wins(self):
        truth = [{"t0": 1000.0, "tau": 60.0, "id": "a"}]
        det = [{"onset": 990.0, "end": 1010.0, "id": "near"},
               {"onset": 1040.0, "end": 1100.0, "id": "far"}]
        rows = inj.match_injections(det, [], truth, 60.0)
        self.assertEqual(rows[0]["matched_id"], "near")


class PlacementTests(unittest.TestCase):
    def test_quiet_spacing_and_margins(self):
        rng = np.random.default_rng(5)
        gti = [(0.0, 1000.0), (2000.0, 4000.0)]
        sites = inj.quiet_sites(rng, gti, [500.0], n=4, spacing=300.0,
                                margin=100.0)
        self.assertEqual(len(sites), 4)
        for s in sites:
            self.assertTrue(any(a <= s <= b for a, b in gti))
            self.assertGreaterEqual(abs(s - 500.0), 100.0)
            self.assertGreaterEqual(inj.gap_distance(s, gti), 100.0)
        for i in range(len(sites)):
            for j in range(i + 1, len(sites)):
                self.assertGreaterEqual(abs(sites[i] - sites[j]), 300.0)

    def test_trial_batches(self):
        batches = inj.trial_batches([1.0, 2.0, 3.0, 4.0, 5.0], 2)
        self.assertEqual(sum(map(len, batches)), 5)
        self.assertTrue(all(len(b) <= 2 for b in batches))
        # Round-robin: neighbors land in different trials.
        flat = [s for b in batches for s in b]
        self.assertEqual(sorted(flat), [1.0, 2.0, 3.0, 4.0, 5.0])
        self.assertEqual(inj.trial_batches([], 6), [])

    def test_near_gap_inside(self):
        rng = np.random.default_rng(9)
        gti = [(0.0, 1000.0), (2000.0, 4000.0)]
        sites = inj.near_gap_sites(rng, gti, [20.0, 60.0], 5.0)
        self.assertTrue(len(sites) > 0)
        for s, edge in sites:
            self.assertTrue(any(a <= s <= b for a, b in gti))
            self.assertTrue(any(abs(abs(s - edge) - d) <= 5.0
                                for d in (20.0, 60.0)))
            self.assertAlmostEqual(inj.gap_distance(s, gti),
                                   abs(s - edge))


if __name__ == "__main__":
    unittest.main()
