# Benchmarks

## Pipeline stages (`reproduce.sh`, warm cache)

16 cores, 57 GB RAM, CPython 3.14.4, NumPy 2.3.5. Timed from the
validated `reproduce.sh` run (artifact mtimes); inputs warm in page
cache. A cold first run adds ~0.5 GB of FITS reads plus downloads.

| stage | time |
| --- | --- |
| TESS process (3 files) | ~1 s |
| Swift v2 + v3 (25 files x 2) | ~15 s |
| joint windows | ~1 s |
| nulls (2000 trials) | 222 s |
| injections Swift (880) + TESS (3061) | ~75 s |
| control (4 x 25 files) | ~25 s |
| plot + compare | ~1 s |
| unit suite (venv, cached) | ~60 s |

The nulls dominate: each trial rebuilds the index inside
`joint_analysis.analyze` (~0.1 s x 2000). That encapsulation is
deliberate (null verdicts must come from the same code as the
observed one); a future `analyze` accepting a prebuilt index
would cut this ~10x. Nothing else is worth optimizing: the
detectors are seconds on warm cache.

## Index core

`checks/benchmark.json` (pinned, another machine): 500k events,
1024 windows, 0.29 ms indexed vs 716 ms scan per query — the
binary-search index, not the detectors. Run
`python3 -B sky_overlap.py bench` to repeat on this machine.
