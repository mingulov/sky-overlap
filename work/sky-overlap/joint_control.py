"""AP Col joint control: Swift-derived UV onsets as windows on TESS streams.

Reads corrected onset BJDs from the pipeline's BJD sidecar
(events_swift_bjd.csv) and emits one +/-300 s window per onset per TESS
stream in native BTJD microseconds. The MET to BJD conversion (per-file
UTCFINIT clock correction, UTC to TDB, geocenter barycentric term) lives
in swift_apcol.run_pipeline, which writes the sidecar; this script only
places windows. It imports the adapters for stream constants (NumPy
comes with them).

The windows are matched against an index built from the concatenated
TESS + Swift fragments. Streams keep their own clocks; conversion
happens explicitly in the pipeline, never by relabeling.

Usage (from work/sky-overlap):
  ../.venv/bin/python -B joint_control.py events_swift_bjd.csv joint_windows.csv
  head -1 tess_fragments/events.csv > ev.csv && tail -n +2 tess_fragments/events.csv >> ev.csv && tail -n +2 events_swift.csv >> ev.csv
  head -1 tess_fragments/coverage.csv > cov.csv && tail -n +2 tess_fragments/coverage.csv >> cov.csv && tail -n +2 coverage_swift.csv >> cov.csv
  workdir=$(mktemp -d)
  python3 -B sky_overlap.py build ev.csv cov.csv "$workdir/index"
  python3 -B sky_overlap.py match "$workdir/index" joint_windows.csv
"""
import csv
import sys
from decimal import Decimal
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import tess_apcol as ta
import swift_apcol as sa

HALF_WINDOW_S = 300.0
US_PER_DAY = Decimal(86_400_000_000)
STREAMS = (ta.STREAM_120S, ta.STREAM_20S)


def write_windows(bjd_path, out_path):
    """Cross-checked sidecar onsets to +/-300 s TESS-stream windows."""
    bjd_path, out_path = Path(bjd_path), Path(out_path)
    stem = bjd_path.stem
    if not stem.endswith("_bjd"):
        raise ValueError(f"sidecar name must end with _bjd.csv: {bjd_path}")
    frag_path = bjd_path.parent / (stem[:-len("_bjd")] + ".csv")
    frag = {}
    with open(frag_path, newline="") as f:
        for row in csv.DictReader(f):
            if row["stream"] == sa.STREAM_ONSET:
                frag[row["event_id"]] = int(row["start_us"])
    onsets = []
    seen = set()
    with open(bjd_path, newline="") as f:
        for row in csv.DictReader(f):
            if row["event_id"] in seen:
                raise ValueError(f"duplicate sidecar event_id: "
                                 f"{row['event_id']}")
            seen.add(row["event_id"])
            met_us = int(round(float(row["onset_met"]) * 1_000_000))
            if row["event_id"] not in frag:
                raise ValueError(f"sidecar event missing from {frag_path}: "
                                 f"{row['event_id']}")
            if abs(frag[row["event_id"]] - met_us) > 1:
                raise ValueError(f"sidecar/fragment MET mismatch: "
                                 f"{row['event_id']}")
            onsets.append((row["event_id"], float(row["onset_bjd"])))
    if set(frag) != {e for e, _ in onsets}:
        raise ValueError(f"sidecar/fragment id sets differ: {frag_path} "
                         f"vs {bjd_path}")
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["target", "stream", "clock", "lo_us", "hi_us",
                    "query_id"])
        for event_id, onset_bjd in sorted(onsets):
            btjd = onset_bjd - 2457000.0
            half_us = int(HALF_WINDOW_S * 1_000_000)
            center = int(Decimal(str(btjd)) * US_PER_DAY)
            for stream in STREAMS:
                w.writerow([ta.TARGET, stream, ta.CLOCK,
                            center - half_us, center + half_us, event_id])
    print(f"wrote {len(onsets)} onsets x {len(STREAMS)} streams -> {out_path}")


def main():
    write_windows(Path(sys.argv[1]), Path(sys.argv[2]))


if __name__ == "__main__":
    main()
