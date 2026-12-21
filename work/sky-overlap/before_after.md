# Before/after: frozen baseline (master) vs recalibration (this branch)

The v1 products on master (`c52c6a7`) are untouched on this branch
(`events_swift.csv`, `coverage_swift.csv`, `tess_fragments/`,
`joint_windows.csv` all byte-identical to master). The branch only
adds revised tables. Full per-change explanations live in
`apcol_recalibration.md` (Eng-1–Eng-5).

## Swift triggers (25 obsids, UVM2)

| | v1 (master) | v2 (strict, inclusive) | v3 (strict, screened) |
| --- | --- | --- | --- |
| triggers | 8 | 9 | 8 |
| coverage | 17.712 h, 51 intervals | 17.712 h, identical | 12.262 h (69%), 350 intervals |
| published UV matched (of 16) | 7 | 7 (same set) | 5 (UV11/15 lost) |

6 of 8 v1 onsets are byte-identical in v2 (+0.0 s). Only
`00094128004` (two trailing isolated bins dropped; onsets
unchanged) and `00094128007` (leading isolated bins dropped,
exact-60 s split adds a third trigger) change — see the Eng-1
table. v2 → v3: 7 onsets identical, UV11 shifts +210.8 s into
its screened tail (outside the published tolerance:
unmeasurable), UV15 vanishes (5 s screen in file).

## TESS events (3 files, sectors 6/32)

100 events, coverage byte-identical to master. The revised gap
code (Eng-3) reproduces the v1 fragments exactly: the real
files contain no missing rows. The fix is proven by synthetic
instead (a missing 120 s row no longer triggers and no longer
mints 24,120 s of coverage).

## Joint verdicts

| | v1 control (16 windows) | v2 triggered (18 rows) |
| --- | --- | --- |
| coincidences | 1 of 8 (UV11, both streams) | 1 of 9 (UV11, both streams) |
| counterpart offsets | +20 s / +60 s | +19.93 s / +59.93 s (same event IDs) |
| 20 s not-eligible | 6 of 8 | 7 of 9 |

Every v1 verdict is preserved; 6 of 8 windows are byte-identical.
New columns quantify censoring (partial fractions 0.80/0.99,
Swift window coverage 0.78–1.00) and screen fate (UV15
unmeasurable, UV11 positional-only pairing).

## New in this branch (no v1 equivalent)

| product | result |
| --- | --- |
| injection recovery (880 Swift + 3061 TESS) | Swift monotonic to 1.00; TESS 120 s blind to tau ≤ 120 s; plot in `plots/sensitivity.png` |
| shift nulls (2000 trials) | 0.77%/1.6% chance per window; UV11 p=0.067/0.032 |
| background control (70.8 h) | 0 false positives |
| held-out target | AD Leo s45, defined + blinded |
| one-command reproduction | `./reproduce.sh` (this file's inputs: `scope/apcol-inputs.json`) |
