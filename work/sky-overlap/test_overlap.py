"""Regression tests. Run using python3 -B -m unittest -v."""
import os
from pathlib import Path
import tempfile
import unittest
import numpy as np
from sky_overlap import build, match, query, coverage_state, coalesce, tick
from joint import join_windows
from audit49 import audit

EXAMPLES = Path(__file__).parent / "examples"


class IndexTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.dest = self.root / "index"
        self.events = EXAMPLES / "events.csv"
        self.coverage = EXAMPLES / "coverage.csv"
        self.windows = EXAMPLES / "windows.csv"
        build(self.events, self.coverage, self.dest)

    def test_published_counterparts_are_unscored(self):
        results = [r for r in match(self.dest, self.windows) if r["target"] == "AP_Col"]
        self.assertEqual(len(results), 16)
        self.assertTrue(all(r["coverage"] == "unknown" for r in results))
        self.assertFalse(any(r["eligible_for_full_window_test"] for r in results))
        self.assertEqual({r["query_id"]: r["event_ids"] for r in results if r["count"]},
                         {"uv1": ["opt1"], "uv3": ["opt2"], "uv6": ["opt3"], "uv11": ["opt4"]})

    def test_joint_uncertain_is_not_a_null(self):
        rows = list(match(self.dest, EXAMPLES/"joint.csv"))
        cases = {r["query_id"]: r for r in join_windows(rows)}
        self.assertIs(cases["both"]["all_have_event"], True)
        self.assertIs(cases["edge"]["all_have_event"], None)
        self.assertIs(cases["gap"]["all_have_event"], None)
        self.assertIs(cases["quiet"]["all_have_event"], False)
        rows[0]["clock"] = "mismatched"
        with self.assertRaises(ValueError):
            list(join_windows(rows))

    def test_duplicate_times_preserved_with_cap(self):
        rows = list(match(self.dest, self.windows, max_ids=1))
        x = next(r for r in rows if r["count"] == 2)
        self.assertEqual(x["event_ids"], ["r1"])
        self.assertTrue(x["ids_truncated"])

    def test_mismatched_clock_rejected(self):
        bad = self.root/"bad.csv"
        bad.write_text(self.windows.read_text().replace("Paudel2024", "OtherClock"))
        with self.assertRaises(ValueError):
            list(match(self.dest, bad))

    def test_degenerate_query(self):
        with self.assertRaises(ValueError):
            query(np.array([1]), np.array([3]), np.array([3]))
        with self.assertRaises(ValueError):
            tick("9223372036854775808")

    def test_group_with_coverage_but_no_events(self):
        no_events = self.root / "empty.csv"
        no_events.write_text(self.events.read_text().splitlines()[0] + "\n")
        build(no_events, self.coverage, self.root/"fresh")
        rows = list(match(self.root/"fresh", EXAMPLES/"joint.csv"))
        self.assertEqual(len(rows), 8)
        self.assertTrue(all(r["count"] == 0 for r in rows))

    def test_bad_exposure_rejected(self):
        wrong = self.root/"wrong.csv"
        wrong.write_text(self.coverage.read_text().replace(",95,104", ",103,104"))
        with self.assertRaises(ValueError):
            build(self.events, wrong, self.root/"fresh")
        self.assertFalse((self.root/"fresh").exists())

    def test_duplicate_id_and_overwrite_rejected(self):
        with self.assertRaises(FileExistsError):
            build(self.events, self.coverage, self.dest)
        bad = self.root/"duplicate.csv"
        bad.write_text(self.events.read_text() + self.events.read_text().splitlines()[1] + "\n")
        with self.assertRaises(ValueError):
            build(bad, self.coverage, self.root/"fresh")

    def test_unsorted_overlaps_and_boundaries(self):
        spans = coalesce([(10,15), (3,7), (0,3), (6,7), (11,13)])
        self.assertEqual(spans.tolist(), [[0,7], [10,15]])
        a = np.array([-1, 0, 7, 6, 15, 2, 10])
        b = np.array([0, 7, 10, 9, 17, 15, 15])
        self.assertEqual(coverage_state(spans,a,b).tolist(),
                         ["none","full","none","partial","none","partial","full"])

    def test_random_counts_against_naive_integer_masks(self):
        g = np.random.default_rng(42)
        times = np.sort(g.integers(-3000, 3000, 6000))
        start = g.integers(-4000, 4000, 1000)
        end = start + g.integers(1, 300, 1000)
        i,j = query(times, start, end)
        brute = [np.count_nonzero((a <= times) & (times < b)) for a,b in zip(start,end)]
        np.testing.assert_array_equal(j-i, brute)

    def test_random_coverage_against_sets(self):
        rng = np.random.default_rng(6)
        for _ in range(20):
            pairs = [(int(t),int(t+d)) for t,d in zip(rng.integers(-200,200,40),rng.integers(1,18,40))]
            merged = coalesce(pairs)
            covered = {v for a,b in pairs for v in range(a,b)}
            l = rng.integers(-250,250,100)
            h = l + rng.integers(1,35,100)
            truth = []
            for a,b in zip(l,h):
                w = set(range(a,b))
                truth.append("full" if w <= covered else "partial" if w & covered else "none")
            self.assertEqual(coverage_state(merged,l,h).tolist(), truth)


if "PR49_RESULTS" in os.environ:
    class MetadataTests(unittest.TestCase):
        def test_pinned_input(self):
            result = audit(os.environ["PR49_RESULTS"])
            self.assertEqual(result["distinct_optical_ids_in_nearest_rows"], 3)
            self.assertEqual(len(result["optical_timestamps_in_nominal_scan"]), 1)
            self.assertGreater(result["minimum_nearest_beam_offset_deg"], 10)
            self.assertEqual(result["packed_cutout_payload_bytes"], 64 * 2**20)
            self.assertEqual(result["source_object_bytes"], 248862716600)
