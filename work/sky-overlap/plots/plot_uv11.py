"""Joint figure: the UV11 flare as seen independently by TESS and Swift.

Top: TESS sector-32 120 s SAP flux (normalized). Middle: TESS 20 s.
Bottom: Swift/UVOT 10 s binned net rate. Derived event spans shaded;
published NUV11 start as a dashed line. Times are BTJD - 2457000.
"""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, "work/sky-overlap")
import swift_apcol as sa
import tess_apcol as ta

CACHE = Path("work/cache")
T0, T1 = 2190.030, 2190.058  # window BTJD-2457000

# Published NUV11 start/end and derived rows.
ref = {r["nuv_id"]: r for r in
       csv.DictReader(open("work/sky-overlap/reference/paudel_apcol_nuv.csv"))}
pub_start, pub_end = float(ref["11"]["tstart"]), float(ref["11"]["tstop"])
side = {r["event_id"]: r for r in
        csv.DictReader(open("work/sky-overlap/events_swift_bjd.csv"))}
sw = side["sw_00095733003_01_onset"]
sw_on, sw_pk, sw_en = (float(sw["onset_bjd"]) - 2457000.0,
                       float(sw["peak_bjd"]) - 2457000.0,
                       float(sw["end_bjd"]) - 2457000.0)
tess_start, tess_end = 2190.04062, 2190.05034  # 120 s derived event

fig, ax = plt.subplots(3, 1, figsize=(9, 7), sharex=True)

# TESS panels.
for i, (fname, label) in enumerate([
        ("tess2020324010417-s0032-0000000160329609-0200-s_lc.fits",
         "TESS 120 s"),
        ("tess2020324010417-s0032-0000000160329609-0200-a_fast-lc.fits",
         "TESS 20 s")]):
    lc = ta.read_lightcurve(CACHE / "tess" / fname)
    good = ta.good_mask(lc["time"], lc["flux"], lc["quality"])
    t, f = lc["time"][good], lc["flux"][good]
    med = float(np.median(f))
    m = (t > T0) & (t < T1)
    ax[i].plot(t[m], f[m] / med, "k.", ms=2)
    ax[i].axvspan(tess_start, tess_end, color="C0", alpha=0.25)
    ax[i].set_ylabel(f"{label}\nflux / median")
    ax[i].text(0.01, 0.88, "derived TESS span (blue)", color="C0",
               transform=ax[i].transAxes, fontsize=9)

# Swift panel: rebuild the 10 s light curve for obs 00095733003.
ev = sa.read_event_file(
    sorted((CACHE / "swift").glob("*00095733003*.evt.gz"))[0])
t, x, y = sa.select_photons(ev["time"], ev["x"], ev["y"], ev["quality"],
                            ev["gti"])
mjd = sa.met_to_mjd_utc(ev["tstart"], ev["utcfinit"])
nx, ny = sa.project_radec(sa.APCOL_RA, sa.APCOL_DEC, ev["wcs"], mjd)
cx, cy = sa.centroid_source(x, y, nx, ny)
lc = sa.bin_lightcurve(t, x, y, cx, cy, ev["gti"], deadc=ev["deadc"])
centers = (lc["edges"][:-1] + lc["edges"][1:]) / 2
bt = np.asarray(sa.met_to_bjd_tdb(centers, ev["utcfinit"])) - 2457000.0
m = (bt > T0) & (bt < T1)
ax[2].step(bt[m], lc["rate"][m], "k-", where="mid")
ax[2].axvspan(sw_on, sw_en, color="C1", alpha=0.25)
ax[2].axhline(lc["quiescent"], color="gray", ls=":")
ax[2].set_ylabel("Swift UVOT um2\nnet c/s (10 s bins)")
ax[2].set_xlabel("BTJD - 2457000")
ax[2].text(0.01, 0.88, "derived Swift span (orange)", color="C1",
           transform=ax[2].transAxes, fontsize=9)

for a in ax:
    a.axvline(pub_start, color="r", ls="--", lw=1)
    a.set_xlim(T0, T1)
ax[0].text(pub_start + 0.0004, ax[0].get_ylim()[1] * 0.999,
           "published NUV start", color="r", fontsize=9, va="top")
ax[0].set_title("AP Col UV11: independent TESS and Swift recoveries")
fig.tight_layout()
fig.savefig("work/cache/uv11_joint.png", dpi=100)
print("wrote work/cache/uv11_joint.png")
