# AP Col recalibration (branch `apcol-recalibration`)

Implements the local engineering assignment of the
`in/sky-overlap-next.md` review (revision `c52c6a7`). The frozen
baseline — code, fragments, sidecars and reports — stays untouched on
`master` and reproducible from the cache; this branch carries the
revised detector, masks and versioned output tables (`*_v2.csv`).
Nothing below retunes thresholds against the published flares: every
change aligns the code with the declared protocol text or with mission
products, and every changed onset/end is explained from bin evidence.

## Eng-1: strict Swift runs

**Bug.** `detect_events` merged candidate bins first (spanning gaps of
up to 6 bins) and applied `min_bins` to the merged *span*, so two
isolated single-bin spikes 10–60 s apart formed one "event". Merging
counted bins rather than elapsed time (a gap of exactly 60 s merged)
and ignored bin validity. `nbins` recorded the span, not the
above-threshold count, and no duration was kept. The declared protocol
(">=2 consecutive candidate bins; runs merged across gaps < 60 s")
already required the strict behavior; the code did not implement it.

**Fix.** Runs form from >=2 consecutive candidate bins (valid and
above threshold) and merge only across all-valid gaps strictly
shorter than 60 s of elapsed time. Each event records `nbins` (the
above-threshold bin count) and `duration_s` (elapsed end minus onset).
Five regression tests pin the semantics: isolated spikes at 10 s and
60 s gaps, the exact-60 s boundary, invalid-blocked merging with a
50 s positive control, and count/duration recording.

**Verification.** The review script's independent `strict_runs`
reference now agrees with the repo detector exactly: zero diff lines
on all 25 files, 9 triggers, same 7 matched UV flares, same TESS
offsets (+19.93 s / +59.93 s on UV11).

**Re-run (25 files).** 6 of 8 baseline events are byte-identical;
only `00094128004` and `00094128007` change. Onsets/ends in MET:

| obsid | v1 onset → end | v2 onset → end | cause |
| --- | --- | --- | --- |
| 00094128004 ev1 (UV4) | 567849064.96 → 567849154.96 | 567849064.96 → 567849114.96 | trailing bin 58 is an isolated candidate (2.112 vs 2.099 c/s, +0.6% over threshold) across a 30 s sub-threshold gap; dropped |
| 00094128004 ev2 (UV5) | 567860784.96 → 567860824.96 | 567860784.96 → 567860804.96 | trailing bin 1225 isolated across one sub-threshold bin; dropped |
| 00094128007 ev1 (UV7) | 568107980.90 → 568108300.90 | 568108000.90 → 568108220.90 | leading bin 65 isolated; dropped. Bins 67–88 merge across observed 10 s and 40 s gaps |
| 00094128007 ev2 | — (merged above) | 568108280.90 → 568108300.90 | split: the gap between run end (edges[89]) and the 95–96 pair is exactly 60 s of valid bins, no longer merged |
| 00094128007 ev3 (UV7) | 568108380.90 → 568108630.90 | 568108450.90 → 568108630.90 | leading bin 105 isolated; dropped. Bins 112–129 merge across a 10 s gap |

All changed onsets still match the same published UV IDs within the
frozen 300 s tolerance (matched set unchanged:
1, 3, 4, 5, 7, 11, 15). The v2 fragments build a valid index
(9 events × 3 streams, 51 coverage intervals).

Reproduce (from `work/sky-overlap` on this branch):

```bash
../.venv/bin/python -B -c "import swift_apcol as sa; print(sa.run_pipeline('../cache/swift', 'events_swift_v2.csv', 'coverage_swift_v2.csv'))"
```
