"""Sensitivity plot from the pinned injection ledgers (needs matplotlib).

One panel per stream: recovery fraction vs peak significance (k sigma
above quiescent), one curve per decay constant, quiet placement;
near-gap cells as open markers. Error bars are Wilson 68% intervals.
Ambiguous trials stay in the denominator (conservative).

Usage (from work/sky-overlap):
  ../.venv/bin/python -B sensitivity_plot.py recovery_swift.csv \\
      recovery_tess.csv plots/sensitivity.png
"""
import csv
import math
import sys

PANELS = [("Swift_UVOT_um2_onset", "Swift/UVOT UVM2"),
          ("TESS_SPOC_120s", "TESS SPOC 120 s"),
          ("TESS_SPOC_20s", "TESS SPOC 20 s")]


def wilson(n, h, z=1.0):
    """Wilson 68% interval for h hits in n trials."""
    if not n:
        return 0.0, 1.0
    p = h / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    m = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(c - m, 0.0), min(c + m, 1.0)


def load_cells(paths):
    """{(stream, k, tau, placement): (n, hits)} from ledgers."""
    cells = {}
    for path in paths:
        with open(path, newline="") as f:
            for r in csv.DictReader(f):
                key = (r["stream"], float(r["peak_k"]),
                       float(r["tau_s"]), r["placement"])
                n, h = cells.get(key, (0, 0))
                cells[key] = (n + 1, h + (r["status"] == "hit"))
    return cells


def render(cells, out_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
    for ax, (stream, title) in zip(axes, PANELS):
        quiet = sorted({(k, t) for (s, k, t, p) in cells
                        if s == stream and p == "quiet"})
        taus = sorted({t for _, t in quiet})
        for tau in taus:
            ks = sorted(k for k, t in quiet if t == tau)
            frac, lo, hi = [], [], []
            for k in ks:
                n, h = cells[(stream, k, tau, "quiet")]
                f = h / n
                a, b = wilson(n, h)
                frac.append(f)
                lo.append(max(f - a, 0.0))
                hi.append(max(b - f, 0.0))
            ax.errorbar(ks, frac, yerr=[lo, hi], marker="o",
                        label=f"tau={tau:g}s", capsize=3)
        gap = sorted({(k, t) for (s, k, t, p) in cells
                      if s == stream and p == "near-gap"})
        for k, t in gap:
            n, h = cells[(stream, k, t, "near-gap")]
            a, b = wilson(n, h)
            f = h / n
            ax.errorbar([k * 1.08], [f],
                        yerr=[[max(f - a, 0.0)], [max(b - f, 0.0)]],
                        marker="s", mfc="none", color="gray", capsize=3)
        ax.errorbar([], [], marker="s", mfc="none", color="gray",
                    label="near-gap")
        ax.set_xscale("log")
        ax.set_title(title)
        ax.set_xlabel("peak (sigma above quiescent)")
        ax.legend(fontsize=8)
    axes[0].set_ylabel("recovery fraction")
    fig.suptitle("Injection recovery (seed 7; ambiguous in denominator)")
    fig.tight_layout()
    fig.savefig(out_path, dpi=100)
    print(f"wrote {out_path}")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    render(load_cells(argv[:-1]), argv[-1])


if __name__ == "__main__":
    main()
