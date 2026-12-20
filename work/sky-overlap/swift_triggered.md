# AP Col Swift-triggered joint report (v2 triggers)

Per-trigger joint analysis over the 9 strict (Eng-1) Swift triggers:
for each trigger, one +/-300 s window per TESS stream with eligibility,
counterpart offsets and window coverage fractions on both sides.
"No counterpart" (eligible, zero hits) is distinct from "not eligible"
(no TESS coverage of the window).

## Method

`joint_analysis.py` reuses the control code path end to end:
windows via `joint_control.write_windows` (sidecar/fragment MET
cross-check, exact BTJD conversion), matches via `sky_overlap`
`build`/`match` on the Eng-3 TESS fragments. Swift coverage comes
from the v2 fragments (Eng-2 inclusive path). The `v3_status`
column pairs each trigger with the nearest same-obsid screened
(Eng-2) onset within 300 s; `published_uv` carries the frozen
greedy match. Pinned input: `joint_windows_v2.csv` (18 rows).

## Result (9 triggers x 2 streams)

| trigger (published) | TESS 120s | TESS 20s | Swift win | v3 |
| --- | --- | --- | --- | --- |
| 00094128002_01 (UV1) | partial 0.80 / 0 | none / - | 0.87 | same |
| 00094128003_01 (UV3) | full / 0 | none / - | 0.81 | same |
| 00094128004_01 (UV4) | full / 0 | none / - | 1.00 | same |
| 00094128004_02 (UV5) | full / 0 | none / - | 1.00 | same |
| 00094128007_01 (UV7) | full / 0 | none / - | 1.00 | same |
| 00094128007_02 (—) | full / 0 | none / - | 1.00 | same |
| 00094128007_03 (—) | full / 0 | none / - | 1.00 | same |
| 00095733003_01 (UV11) | full / 1 (+19.93 s) | partial 0.80 / 1 (+59.93 s) | 0.83 | +210.8 s |
| 00095733012_01 (UV15) | full / 0 | partial 0.99 / 0 | 0.78 | unmeas. |

(TESS cells: coverage state + fraction / hit count (+offset);
Swift win: Swift window coverage fraction; v3: screened pairing.)

One coincidence in nine: the largest flare (UV11), on both TESS
streams with the same event IDs as the v1 control
(`tess_spoc_120s_033`, `tess_spoc_20s_025`) and the same offsets
to the hundredth of a second. The new `00094128007_03` trigger
(the Eng-1 exact-60 s split) is 120 s-eligible with no
counterpart. Seven 20 s `none` rows are correct no-coverage
verdicts: 20 s data cover only the sector-32 epoch. The UV15
120 s non-detection is genuine (full/0); its v3 status is
honestly unmeasurable (5 s screen), and UV11's +210.8 s v3
pairing is positional only — the screened onset sits outside
the published tolerance (Eng-2), so the joint verdict for UV11
rests on the inclusive reduction.

## Drift from the v1 control

6 of 8 v1 windows are byte-identical (onset drift +0.0 s); only
the `00094128007` complex re-segmented under the strict rule
(leading isolated bins dropped, exact-60 s split). Every v1
verdict is preserved: same states, same counts, same
counterpart IDs. The per-trigger fractions add what the
control lacked: partial windows are quantified (0.80, 0.99),
and Swift's own window coverage (0.78–1.00) shows several
windows span snapshot edges.

## Reproduce (from work/sky-overlap)

```bash
../.venv/bin/python -B joint_analysis.py events_swift_v2_bjd.csv \
  tess_fragments/events.csv tess_fragments/coverage.csv \
  coverage_swift_v2.csv joint_windows_v2.csv \
  --v3 events_swift_v3_bjd.csv --ref reference/paudel_apcol_nuv.csv
```
