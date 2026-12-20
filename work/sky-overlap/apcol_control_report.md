# AP Col joint control: Swift triggers on TESS streams

Independent cross-instrument control from the original observations.
The 8 Swift-derived UV onsets (`events_swift.csv`, `_onset` stream) are
used as +/-300 s windows on the two TESS streams. Both sides carry
real coverage: TESS from TIME+QUALITY with gap splitting, Swift from
event-file GTIs (51 intervals, 17.712 h).

## Method

`joint_control.py` reads corrected onset BJDs from the pipeline's BJD
sidecar (`events_swift_bjd.csv`; per-file UTCFINIT clock correction,
exact UTC to TDB conversion, geocenter barycentric term) and emits
one +/-300 s window per onset per TESS stream in native BTJD
microseconds. Streams keep their own clocks; conversion happens
explicitly in the pipeline, never by relabeling. Index built from
concatenated fragments (124 events, 4858 coverage rows, 5 groups);
shell `head`/`tail` concat verified byte-identical in match output
to a newline-normalizing concat.

## Result (16 windows)

| Swift onset (published) | TESS 120s | TESS 20s |
| --- | --- | --- |
| sw_00094128002_01 (UV1) | partial / 0 | none / 0 |
| sw_00094128003_01 (UV3) | full / 0 | none / 0 |
| sw_00094128004_01 (UV4) | full / 0 | none / 0 |
| sw_00094128004_02 (UV5) | full / 0 | none / 0 |
| sw_00094128007_01 (UV7a) | full / 0 | none / 0 |
| sw_00094128007_02 (UV7b split) | full / 0 | none / 0 |
| sw_00095733003_01 (UV11) | full / 1 (tess_spoc_120s_033) | partial / 1 (tess_spoc_20s_025) |
| sw_00095733012_01 (UV15) | full / 0 | partial / 0 |

One coincidence in eight: the largest flare (UV11), with the TESS 120 s
start 20 s after the Swift onset. The 20 s stream covers only the
sector-32 epoch, so its six `none` rows are correct no-coverage
verdicts, and the per-query `joint.py` nulls for those rows are
unknown-not-null semantics. The UV15 row keeps its genuine 120 s non-detection (full/0); the 20 s
verdict moved from full to partial because the corrected (-21 s)
onset shifted the window edge onto a coverage boundary.

## Consistency with the per-band reports

The joint result is exactly what the two honest per-band outcomes
predict. The published optical counterparts are NUV1/3/6/11: NUV6 was
never derived on the Swift side (below UV sensitivity), NUV1 sits in a
one-cadence TESS quality hole, NUV3 peaks below the frozen TESS
5-sigma trigger, and NUV11 is recovered on both sides. NUV4/5/7/15
have no published optical counterpart and show no TESS event here
either despite full 120 s coverage. No threshold was touched after
either freeze.

## Reproduce (from work/sky-overlap)

```bash
../.venv/bin/python -B joint_control.py events_swift_bjd.csv joint_windows.csv
head -1 tess_fragments/events.csv > ev.csv && tail -n +2 tess_fragments/events.csv >> ev.csv && tail -n +2 events_swift.csv >> ev.csv
head -1 tess_fragments/coverage.csv > cov.csv && tail -n +2 tess_fragments/coverage.csv >> cov.csv && tail -n +2 coverage_swift.csv >> cov.csv
workdir=$(mktemp -d)
python3 -B sky_overlap.py build ev.csv cov.csv "$workdir/index"
python3 -B sky_overlap.py match "$workdir/index" joint_windows.csv
python3 -B joint.py "$workdir/index" joint_windows.csv
```
