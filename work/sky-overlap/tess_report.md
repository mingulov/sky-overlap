# TESS half of the AP Col control

Derived from the original SPOC lightcurves with the detection protocol
declared in `tess_apcol.py` (module docstring) and frozen in commit
`ce0237f` **before** any comparison with published rows. The protocol was
not tuned to match the reference; thresholds, windows, and quality cuts
are exactly as committed there.

Implementation-bug-fix revision (external review findings 3-4): TIME
stamps the bin center (TIMEPIXR 0.5, asserted per file), so coverage
and event edges moved half a cadence earlier, and detection runs no
longer bridge time gaps. The 100 derived events are the identical
detection set (same IDs, starts shifted exactly -60 s / -10 s).

## Inputs (work/cache/tess, not in git)

Downloaded anonymously from MAST
(`https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/<file>`);
manifest with URL, bytes, sha256 in `work/cache/tess/manifest.json`.

| File | Bytes | sha256 |
| --- | --- | --- |
| tess2018349182500-s0006-0000000160329609-0126-s_lc.fits | 1598400 | 50a5fd224c8969e77e8d4691a867b0455a64bff6d3d033acf629f81a75d843ab |
| tess2020324010417-s0032-0000000160329609-0200-s_lc.fits | 1903680 | 3a469fb2ae2d0df2662ca6d1063b91f8c333ff3007237b7f8ef38a280336c2a3 |
| tess2020324010417-s0032-0000000160329609-0200-a_fast-lc.fits | 11269440 | 4d4d959444575dada6044af1e679e02c4c254ba281070c5f29eb389384dac996 |

Total 14,771,520 bytes. Hashes verified against an independent earlier
download (identical). TIC 160329609 confirmed in all three headers.

## Clock

Native BTJD preserved end to end. Fragments use clock label
`TESS_SPOC_BTJD_TDB_barycentric` (scale TDB, origin BTJD = BJD - 2457000,
barycentric correction by the SPOC pipeline), stored as signed int64
microseconds of the BTJD day count via decimal arithmetic. This label is
deliberately different from the kit's `Paudel2024_BJD-2457000_as_printed`;
the two are compared numerically in `compare`, never mixed under one
index clock (mismatched-clock queries are rejected; tested). TIME
stamps the bin center (TIMEPIXR = 0.5, asserted per file and
cross-checked against TIMEDEL); coverage and event edges are the
half-cadence bin edges.

## Coverage (TIME + strict QUALITY == 0, cadence-gap splitting)

| File | Stream | Cadences (good/total) | Coverage hours | Intervals |
| --- | --- | --- | --- | --- |
| s0006 120s | TESS_SPOC_120s | 14573/15678 (93.0%) | 485.76 | 161 |
| s0032 120s | TESS_SPOC_120s | 17595/18730 (93.9%) | 586.51 | 48 |
| s0032 20s fast | TESS_SPOC_20s | 101524/112388 (90.3%) | 564.03 | 4496 |

120 s total: 1072.27 h across sectors 6 and 32. The fast stream overlaps
sector 32 in time, so its hours are not additive. The 20 s file fragments
into 4496 intervals because every unusable cadence splits coverage; most
holes are single cadences. BTJD spans: 1468.27-1490.05 (s0006),
2174.22-2200.24 (s0032).

## Derived events (100)

- TESS_SPOC_120s: 49 (20 in s0006, 29 in s0032)
- TESS_SPOC_20s: 51 (s0032 only)

Fragments: `tess_fragments/events.csv` (101 lines with header),
`tess_fragments/coverage.csv` (4706 lines). They build and match with the
unmodified index (`sky_overlap.py build` + `match` smoke-tested: 2 groups,
49/51 events, 209/4496 merged intervals, demo window returns full/count 1).

Injection check with real gaps, committed as
`test_injected_flares_recovered_in_real_gaps` (s0006, fixed sites):
3/3 recovered at +10% of median over 4 cadences; 0/3 at +0.1% over 2
cadences, as designed for a 5-sigma, min-duration trigger.

## Comparison with the published TESS rows (reference only, ±120 s on starts)

Reference: `reference/paudel_apcol_tess.csv` (4 counterpart rows). Result:
**0/4 within ±120 s of derived starts.** Per-row diagnosis from the data:

| NUV id | Published tstart | Verdict | Measured cause |
| --- | --- | --- | --- |
| 1 | 1473.08486 | miss | Peak cadence (dt -4 s) has QUALITY = 512, excluded by the strict cut; the epoch sits in a one-cadence coverage hole. That cadence is 1.0067x the good-cadence median (~6 sigma if it were good). Nearest good cadence (+116 s) is +1.5 sigma. Nearest derived event is 10.3 h away. |
| 3 | 1482.05429 | miss | Covered, but the peak cadence (dt -4 s) is a single 2.9-sigma point (1.0058x); below the 5-sigma threshold and the 2-cadence minimum. Nearest derived event is 13.6 h away. |
| 6 | 1484.96121 | miss | Covered; the start cadence (dt -3 s) is +1.3 sigma with a slow rise peaking at 2.9 sigma (+237 s). Below threshold. Nearest derived event is 14.6 h away. |
| 11 | 2190.03796 | recovered flare, start outside rule | Same flare in both streams: 120 s start 2190.04062 (+230 s; peak 2190.04132, only +50 s from published tpeak 2190.04074, amplitude 1.8% vs published 2.3%, 7 cadences, end 2190.05034); fast start 2190.04108, peak 2190.04236, 13 cadences. The rise (+50 s: 3.3 sigma, +170 s: 2.8 sigma) stays under 5 sigma, so the declared trigger fires late. |

Robust per-cadence noise: 0.11% (s0006), 0.10% (s0032 120 s); published
amplitudes of rows 1/3/6 (0.3-0.8%) are therefore 3-7 sigma single points,
consistent with the misses above.

## Blends and extras

- The 4 published rows are NUV-counterpart flares only, a preselected
  subset: the remaining ~99 derived events are **not** false matches, they
  are TESS flares without a simultaneous Swift NUV detection. No
  false-match rate can be estimated from this reference.
- Cross-stream duplicates by design: 18 of 29 s0032 120 s events have a
  fast-cadence neighbour within 10 min (e.g. NUV 11 above). Streams are
  kept separate, not merged.
- No merge rule was declared, so extended episodes fragment: e.g. 9 fast
  events in BTJD 2200.16-2200.19 (~40 min) are one decaying episode split
  by threshold dips.

## Reproduce (from work/sky-overlap)

```bash
../.venv/bin/python -B tess_apcol.py download scope/apcol-scope.json ../cache/tess
../.venv/bin/python -B tess_apcol.py process ../cache/tess tess_fragments --scope scope/apcol-scope.json
../.venv/bin/python -B tess_apcol.py compare tess_fragments reference/paudel_apcol_tess.csv
../.venv/bin/python -B -m unittest
```
