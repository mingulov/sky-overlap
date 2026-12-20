"""Generate two small input sets for the event index. No web access needed."""
import csv
from decimal import Decimal
from pathlib import Path
from sky_overlap import EVENT, COVER, WINDOW

ROOT = Path(__file__).parent / "examples"
# Tabulated start times for AP Col, Paudel et al. 2024, Tables 9 and 10.
# https://doi.org/10.3847/1538-4357/ad487d . BJD minus 2457000, as published.
# This is a preselected positive control. No observing windows are inferred.
UV = """1473.0841 1473.2044 1482.0536 1482.8307 1482.9663 1484.9602
1485.8273 1485.8874 1485.9476 1486.9588 2190.0381 2190.4401 2190.5027
2190.5099 2190.9098 2191.1105""".split()
OPT = "1473.08486 1482.05429 1484.96121 2190.03796".split()


def us(s):
    return int(Decimal(s) * 86_400_000_000)


def write(name, fields, rows):
    with open(ROOT / name, "w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(fields)
        w.writerows(rows)


def main():
    ROOT.mkdir(exist_ok=True)
    clock = "Paudel2024_BJD-2457000_as_printed"
    uv = ("AP_Col", "Swift_UVOT", clock)
    opt = ("AP_Col", "TESS", clock)
    events = [(*uv, f"uv{i}", us(v)) for i, v in enumerate(UV, 1)]
    events += [(*opt, f"opt{i}", us(v)) for i, v in enumerate(OPT, 1)]
    # The window is a demonstration. It is not a fitted physical delay.
    windows = [(*opt, us(v)-120_000_000, us(v)+120_000_001, f"uv{i}")
               for i, v in enumerate(UV, 1)]
    # Deliberately artificial observations exercise gap handling and many-to-many joins.
    keys = [("toy", x, "simulation_epoch_0") for x in ("optical", "radio")]
    events += [(*keys[0], "o1", 101), (*keys[1], "r1", 102), (*keys[1], "r2", 102)]
    coverage = [(*keys[0], 95, 110), (*keys[1], 95, 104), (*keys[1], 107, 120)]
    windows += [(*k, a, b, q) for k in keys
                for a, b, q in [(100, 103, "both"), (103, 105, "edge"),
                                (104, 107, "gap"), (108, 110, "quiet")]]
    write("joint.csv", WINDOW, [w for w in windows if w[0] == "toy"])
    write("events.csv", EVENT, events)
    write("coverage.csv", COVER, coverage)
    write("windows.csv", WINDOW, windows)


if __name__ == "__main__":
    main()
