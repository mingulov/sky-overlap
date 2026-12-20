# Sky overlap

Four layers, from synthetic to real. Do not mix their claims.

1. **Synthetic example** (`sky_overlap.py`, `examples/`, `joint.py`,
   `stellar_reply_demo.py`). The index core and its toy controls. No
   telescope data; stdlib + NumPy only. Start here to learn the
   schema and the match/joint semantics.
2. **Published table lookup** (check 1 below, `reference/`). AP Col
   flare times transcribed from published tables, matched through
   the index. The optical list was preselected for known
   coincidences: it validates mechanics, not rates.
3. **Raw-data calibration** (`tess_apcol.py`, `swift_apcol.py`,
   `joint_analysis.py`, `inject.py`, `nulls.py`, `control.py`).
   Original TESS + Swift files are downloaded (anonymous),
   reduced, indexed and cross-matched; sensitivity, nulls and
   false positives are measured, not assumed. See
   [Raw-data calibration](#raw-data-calibration) and
   `./reproduce.sh`.
4. **Planned tests** (not run). The frozen protocols and held-out
   targets for future work: `controls.md` (blinded AD Leo target),
   `scope/trappist-scope.json` (TRAPPIST-1 timing inputs). No
   discovery experiment has been executed from this tree.

- Read **Local-Astronomy-Plan.md** for the local data pipeline and a prompt for the local agent.
- Use **Dot-Indirect-Technosignatures.md** to select a scientific hypothesis for Dot.
- Reproduce the separate toy experiment with `python3 -B stellar_reply_demo.py`. It runs 40,000 simulations and can take tens of seconds.

## Quick start on Linux

Run in the extracted sky-overlap directory. Python 3.12.16 and NumPy 2.3.5 were used for the supplied results. For this pinned NumPy version use Python 3.11 or newer. If NumPy is already installed, you can skip the environment setup.

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
source .venv/bin/activate
```

```bash
python3 -B -m unittest -v
workdir="$(mktemp -d)"
python3 -B sky_overlap.py build examples/events.csv examples/coverage.csv "$workdir/index"
python3 -B sky_overlap.py match "$workdir/index" examples/windows.csv
python3 -B joint.py "$workdir/index" examples/joint.csv
python3 -B sky_overlap.py bench
```

The example CSVs are ready to use. The optional generator `make_examples.py` rewrites only the four example CSVs. The build command creates a new index and refuses to replace an existing one. Reuse an existing index for subsequent queries. Outputs are printed as JSON or one JSON object per line. Save them with normal shell redirection.

## Inputs and outputs

| File | Required columns | Meaning |
| --- | --- | --- |
| events | target, stream, clock, event_id, start_us | One time mark per event. Build a separate stream for peaks or ends when needed. |
| coverage | target, stream, clock, lo_us, hi_us | Half-open intervals during which the stream could have detected the target event class. Adjacent spans are merged. |
| windows | target, stream, clock, lo_us, hi_us, query_id | The precomputed prediction in the clock of the indexed stream. Lower endpoint included, upper endpoint excluded. |

All time columns use signed integer microseconds from the epoch specified by the clock label. Keep the label unique to the scale, origin, applied corrections and direction as appropriate. The code only checks equality of labels. It cannot certify calibration. Never mix raw spacecraft time, MJD UTC and barycentric dates by giving them the same label. The file generator uses decimal arithmetic for the published AP Col values. Microsecond storage does not add accuracy to rounded times.

The index stores sorted starts, labels and merged coverage as memory-mapped NPY arrays per group. The CSV builder loads the input in memory. For larger surveys partition or implement streaming ingestion as described in the plan. Input hashes are recorded in index.json. Rebuild when source or calibration changes.

- `match` returns the exact count and up to eight IDs per window. Set `--max-ids 0` for counts only. Matching events can be reused by overlapping windows. They are not independent.
- `joint.py` expects **one row per required stream per query ID**, with all requested streams explicitly listed. The times can differ by any predicted delay. The program cannot infer a missing row. It requires the same clock for the group and distinguishes false from unknown. This is a coverage and coincidence test, without statistical inference.
- A group without coverage rows gets status unknown. If you have exposure but no events, provide the coverage rows and keep the events CSV header. A known event outside the supplied valid intervals fails the build.

## Raw-data calibration

The AP Col pipelines reduce original telescope files: `tess_apcol.py`
(SPOC light curves, BTJD native) and `swift_apcol.py` (UVOT event
lists, MET native) emit index fragments; `joint_analysis.py`
cross-matches them per trigger; `inject.py`, `nulls.py` and
`control.py` measure sensitivity, chance coincidence and false
positives. Inputs are pinned by URL + bytes + sha256 in
`scope/apcol-inputs.json` (3 TESS + 25 Swift files, anonymous
MAST/HEASARC fetch; cache lives outside Git). One command
reproduces every pinned product byte for byte (~25 min):

```bash
./reproduce.sh
```

Reports: `swift_report.md` / `tess_report.md` (per-band reductions),
`apcol_control_report.md` (frozen v1 joint baseline),
`swift_triggered.md` (per-trigger v2 verdicts),
`apcol_recalibration.md` (Eng-1–Eng-5 change log),
`before_after.md` (baseline vs recalibration), `controls.md`
(held-out controls), `plots/sensitivity.png` (measured recovery).

## Checks already run

1. **Published positive control.** The AP Col times were taken from Tables 9 and 10 of [Paudel et al. 2024](https://doi.org/10.3847/1538-4357/ad487d). The four reported optical counterparts match UV entries 1, 3, 6 and 11 within ±120 seconds of the listed starts. The optical list was selected for known coincidences. Coverage remains unknown. Neither the number matched nor the other twelve UV rows can be used to estimate a population rate.
2. **Artificial two-instrument control.** The four joint queries return true, unknown, unknown and false. The two unknown cases represent partial exposure and a gap in one stream. Two events can have an identical time and different IDs.
3. **Performance.** checks/benchmark.json gives one machine's results. The reference method scans the whole memory-resident array once per query window. The indexed method uses two vectorized binary searches. Both use the same warmed times. Sorting and writing the single time column are timed separately. The benchmark excludes parsing, identifying sources, calibration, statistical testing and disk latency on a cold machine. It is not a comparison with an optimized database.
4. **Read-only cross-check on PR 49.** checks/pr49.json contains derived metadata only. The optional extra test requires four files from the private [pinned commit](https://github.com/mingulov/impwaf/tree/95c585e133ea0304dd62197a15d33f2df7446e50/research/seti-discovery/results). Their names and hashes are in that JSON. The input tables and any raw radio data are excluded. The code polls no service and makes no changes to the checkout.

```bash
export PR49_RESULTS="/path/to/impwaf/research/seti-discovery/results"
python3 -B audit49.py "$PR49_RESULTS"
python3 -B -m unittest -v
```

The optional audit is scoped to the December 19, 2025 nearest-astrometry table and the 16 stellar header records at the pinned revision. It compares times within nominal visits and reports sky offsets already present in those tables. It does not derive an orbit, estimate beam response, test a flux correlation or validate signal origin.
