# Held-out controls (frozen before any threshold change)

No detection threshold has been changed on this branch. These
controls are defined now so that any future change is validated
against data it was not tuned on.

## 1. Swift background apertures (run)

Four blank-sky positions at +/-120 arcsec in RA/Dec from AP Col
(`control.py`, fixed offsets, pre-registered clean rule: median
quiescent < 0.2 c/s from levels only). Result (`control/`):
4/4 clean, **0 triggers in 70.8 h** of control exposure. Any
future threshold change re-runs `control.py` first and reports
the new trigger count alongside.

## 2. TESS held-out target (defined, data not fetched)

**AD Leo (TIC 95431305), TESS sector 45**, SPOC 120 s light curve
(sectors 46/48/72 reserved as follow-up). A flaring M dwarf of
similar class to AP Col with an independent published TESS flare
study for validation. Blinding: the light curve is not downloaded
and no published flare table for AD Leo is consulted until the
pipeline is frozen; then the pipeline runs once (`tess_apcol.py
process`) and the comparison is reported as-is. Fetching is
anonymous MAST bulk download (same route as `tess_apcol.py
download` with a new scope file).

## 3. Shift-trial nulls (run per analysis)

`nulls.py` re-runs the entire joint selection on common-shifted
trigger sets with data and gaps fixed. Tallies are pinned next
to each joint report (`null_v2.csv`). Any future joint-analysis
change re-runs the nulls and reports the new p-values alongside.

## 4. Injection ledgers (pinned)

`recovery_swift.csv` / `recovery_tess.csv` (seed 7) fix the
sensitivity baseline. A detector change re-runs `inject.py`
with the same seed and reports the recovery delta per cell;
improvement on real flares without matching injection recovery
is tuning, not progress.
