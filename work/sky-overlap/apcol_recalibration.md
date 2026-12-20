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

## Eng-2: mission time screen

**The flag.** The SDC processing code for these files applies
`QUALITY = gtifilter('$gti') ? QUALITY : QUALITY+256` to the
unfiltered event lists, so bit 256 marks photons outside the mission
screen GTI. The 2018 files were processed with 3.18.04 and the 2020
files with 3.18.15.

**Hunt for the screen rule (all rejected).** The flag is a pure
function of time (at most a handful of mixed 1 s bins per file, all at
transition boundaries), spatially uniform with identical photon rates
inside and outside (597 vs 601 c/s on the noisiest file), and constant
within every event frame (145,784/145,784 pure). None of the following
predict it: per-file GTI1–N or WINDOW extensions, per-exposure
pass/fail, EXPREF, any MKF filter column (full scan incl. attitude,
SAA, Earth-limb, voltages, star-tracker state), star-tracker loss
function (a continuous ~1e-10 value, not a gate), attitude jitter,
attitude-file sampling, event-frame table columns, or detector
coordinates. Two median-based leads (SAC_ADERR NaNs, loss-function
range shift) collapsed under exact-fraction checks — a reminder to
distrust formatted medians. The physical cause of the screening
remains unidentified; what follows does not depend on it.

**Reconstruction.** Since the flag *is* the screen, the screen GTI is
exactly the unflagged-photon time intervals: maximal QUALITY 0 runs
broken by any flagged photon or by a no-data gap (adaptive tolerance:
100x median photon spacing, 2 s floor), intersected with the STDGTI
union. Bracketed edges fall midway between the last good and first
flagged photon; unbracketed ends extend 1 us past the last photon.
Re-applying the screen keeps every Q0 photon and drops every Q256
photon by construction — pinned by a real-file test on all 25
observations. `process_file`/`run_pipeline` take `screen="mission"`
for the screened reduction (Q0-only photons, screen exposure and
coverage); the default `"inclusive"` path is byte-identical to v2.

**Validation.** Source centroids from Q0-only vs Q256-only photons
agree to ~1 px on every usable file (0.05 px typical; 0.48 px on the
UV11 file), so flagged intervals show no measurable aspect
degradation — the screen is conservative for aperture photometry, and
its cause is not pointing scatter. Quiescent rates agree to 0.1%
inclusive-vs-screened on three quiet files, rising 12% and 7% on two
others, consistent with the screen excluding below-median-rate time.

**Screened re-run (v3).** 44,142 s of screen exposure vs 63,763 s
STDGTI (69%). 8 screened triggers:

| obsid | v1 onset → end | v3 onset → end | verdict |
| --- | --- | --- | --- |
| 00094128002/003/004 | (6 events) | identical | unaffected |
| 00094128007 ev1 | 568107980.90 → 568108300.90 | 568108000.90 → 568108160.90 | strict split as v2, plus a threshold effect: screened quiescent rises 12% (0.68 → 0.76 c/s), sinking bin 87 (2.18 vs 2.29 c/s) below threshold and isolating bin 88, which the ≥2-consecutive rule drops. Bins 87–88 are unflagged — pure threshold shift, not screening |
| 00094128007 ev2/ev3 | — / 568108380.90 → 568108630.90 | as v2 | unaffected |
| 00095733003 (UV11) | 628951996.23 → 628952246.23 | 628952207.08 → 628952247.08 | **onset unmeasurable**: first 211 s are 94% flagged in the aperture (124/2021 unflagged, sub-threshold); screened onset sits +409 s after published start, outside tolerance |
| 00095733012 (UV15) | 629027171.02 → 629027291.02 | no event (5 s screen in file) | **undetectable** under screening |

Matched published IDs shrink from {1,3,4,5,7,11,15} to {1,3,4,5,7}.
The v1 onset of UV11 was already +198 s after the published start; the
screened tail confirms real NUV activity at the flare epoch but cannot
time its onset. UV15's inclusive photons were 282/282 flagged in the
aperture. The v3 fragments build a valid index (8 events × 3 streams).

Reproduce (from `work/sky-overlap` on this branch):

```bash
../.venv/bin/python -B -c "import swift_apcol as sa; print(sa.run_pipeline('../cache/swift', 'events_swift_v3.csv', 'coverage_swift_v3.csv', screen='mission'))"
```

## Eng-3: TESS missing-row gaps

**Bug.** Gap detection keyed on row adjacency plus a factor-3 time
step, so a deleted row (2-cadence step, no filler) was bridged: the
review's synthetic yields 1 trigger and 24,120 s of coverage for
24,000 s of data. CADENCENO was never read.

**Fix.** One shared boundary helper, `gap_segments`: splits on row
gaps, time steps over 1.5 cadences, and CADENCENO jumps. Coverage and
detection runs both use it; CADENCENO is a required column (fail
closed). 1.5 cadences is safe by measurement: adjacent good rows step
at most 1.0000 cadences on all cached files, so clock jitter never
splits while any missing row does. The old threshold test pinned the
bridging behavior; it now pins the split, flagged as a contract change.

**Deliberate deviation: trend boundaries.** Applying the identical
fine-grained boundaries to the rolling-median trend destroys it: the
20 s stream fragments into ~16-point segments (median; zero reach the
541-point window) and the trend absorbs real flares — 51→6 events,
including the UV11 20 s counterpart confirmed by the 120 s stream and
Swift. A single flagged row is present-but-bad (no level information);
only a *deleted* row marks a true time discontinuity. So the trend
uses `trend_segments`, which splits only where adjacent good rows jump
in time or cadence number, and bridges bad rows. The missing-row
boundary itself is identical across coverage, detrending and
detection; the synthetic now yields 0 triggers and exactly 24,000 s.

**Re-run (3 files).** Byte-identical events and coverage: real files
contain no missing rows (max adjacent good-row step 1.0000 cadences,
CADENCENO contiguous everywhere), so no v2 TESS tables are committed —
the v1 fragments stand, reproduced by the revised code. Seven new
tests (split threshold, exact coverage cost, cadence-ID path,
run breaking, both segment helpers, cross-gap detrend invariance,
required column).

Reproduce (from `work/sky-overlap` on this branch):

```bash
D=$(mktemp -d)
../.venv/bin/python -B -c "import tess_apcol as ta; ta.process_cache('../cache/tess', '$D/v2', scope_path='scope/apcol-scope.json')"
cmp $D/v2/events.csv tess_fragments/events.csv && cmp $D/v2/coverage.csv tess_fragments/coverage.csv && echo BYTE_IDENTICAL
```

## Eng-4: Swift-triggered joint report

**Task.** Per-trigger joint verdicts over the strict triggers:
eligibility per TESS stream, counterpart offsets, window coverage
fractions on both sides, and the screened-reduction pairing —
through the same code path as the joint control, so verdicts
cannot drift from it.

**Implementation.** New `joint_analysis.py`: windows via an
extracted `joint_control.write_windows` (no behavior change;
the control CLI is byte-identical), matches via `sky_overlap`
`build`/`match` on the Eng-3 TESS fragments, Swift fractions
from the v2 coverage, v3 pairing (nearest same-obsid onset
within 300 s), published UV IDs via the frozen greedy match.
Two tests pin the contract: fraction math (overlap, union,
empty, adjacent) and a synthetic four-trigger index asserting
row shape, eligibility split (full/partial vs none), offset
math, v3 and published columns, and window fractions.

**Result.** `joint_windows_v2.csv` (9 triggers x 2 streams,
full table in `swift_triggered.md`): one coincidence in nine —
UV11 on both streams, same event IDs and same offsets
(+19.93 s / +59.93 s) as the v1 control. New trigger
`00094128007_03` is 120 s-eligible with no counterpart; seven
20 s `none` rows are correct (short-cadence covers only the
sector-32 epoch); UV15 keeps its genuine 120 s non-detection
and is honestly v3-unmeasurable. Drift from v1: 6 of 8 windows
byte-identical, every v1 verdict preserved; the new columns
quantify what the control left implicit (partial fractions
0.80/0.99, Swift window coverage 0.78–1.00).

Reproduce (from `work/sky-overlap` on this branch):

```bash
../.venv/bin/python -B joint_analysis.py events_swift_v2_bjd.csv \
  tess_fragments/events.csv tess_fragments/coverage.csv \
  coverage_swift_v2.csv /tmp/jw2.csv \
  --v3 events_swift_v3_bjd.csv --ref reference/paudel_apcol_nuv.csv
cmp /tmp/jw2.csv joint_windows_v2.csv && echo BYTE_IDENTICAL
```
