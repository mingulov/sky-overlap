"""AP Col joint control: Swift-derived UV onsets as windows on TESS streams.

Reads the committed Swift onset events (native MET ticks), converts each
onset to BTJD with swift_apcol.met_to_bjd_tdb (geocenter approximation,
~2 ms error, negligible against the 300 s half-window), and emits one
+/-300 s window per onset per TESS stream in native BTJD microseconds.

The windows are matched against an index built from the concatenated
TESS + Swift fragments. Streams keep their own clocks; conversion
happens here, explicitly, never by relabeling.

Usage (from work/sky-overlap):
  ../.venv/bin/python -B joint_control.py events_swift.csv joint_windows.csv
  cat tess_fragments/events.csv <(tail -n +2 events_swift.csv) > joint_events.csv
  cat tess_fragments/coverage.csv <(tail -n +2 coverage_swift.csv) > joint_coverage.csv
  workdir=$(mktemp -d)
  python3 -B sky_overlap.py build joint_events.csv joint_coverage.csv "$workdir/index"
  python3 -B sky_overlap.py match "$workdir/index" joint_windows.csv
"""
import csv
import sys
from decimal import Decimal
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import swift_apcol as sa
import tess_apcol as ta

HALF_WINDOW_S = 300.0
US_PER_DAY = Decimal(86_400_000_000)
STREAMS = (ta.STREAM_120S, ta.STREAM_20S)


def main():
    events_path, out_path = Path(sys.argv[1]), Path(sys.argv[2])
    onsets = []
    with open(events_path, newline="") as f:
        for row in csv.DictReader(f):
            if row["stream"] == sa.STREAM_ONSET:
                onsets.append((row["event_id"], int(row["start_us"])))
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["target", "stream", "clock", "lo_us", "hi_us",
                    "query_id"])
        for event_id, start_us in sorted(onsets):
            met = start_us / 1_000_000
            btjd = float(sa.met_to_bjd_tdb(met)) - 2457000.0
            half_us = int(HALF_WINDOW_S * 1_000_000)
            center = int(Decimal(str(btjd)) * US_PER_DAY)
            for stream in STREAMS:
                w.writerow([ta.TARGET, stream, ta.CLOCK,
                            center - half_us, center + half_us, event_id])
    print(f"wrote {len(onsets)} onsets x {len(STREAMS)} streams -> {out_path}")


if __name__ == "__main__":
    main()
