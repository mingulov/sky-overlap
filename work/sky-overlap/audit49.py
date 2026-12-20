"""Read four existing PR 49 result tables offline. This is a metadata check only."""
import csv
import json
from pathlib import Path
from decimal import Decimal
from datetime import datetime, date
import argparse
from sky_overlap import sha


def rows(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f))


def utc_mjd(t):
    # This fixture uses ordinary, non-leap-second UTC dates. Not a general time adapter.
    if not t.startswith("2025-12-19T") or not t.endswith("Z"):
        raise ValueError("this check is scoped to the 2025-12-19 fixture")
    u = datetime.fromisoformat(t.replace("Z", "+00:00"))
    day = (u.date() - date(1858, 11, 17)).days
    sec = Decimal(3600*u.hour + 60*u.minute + u.second) + Decimal(u.microsecond)/10**6
    return Decimal(day) + sec/86400


def audit(base):
    base = Path(base)
    sky = {r["visit"]: r for r in rows(base/"sky_coverage.csv")}
    ephem = {(r["visit"], r["epoch"]): Decimal(r["mjd"]) for r in rows(base/"ephemeris.csv")}
    near = rows(base/"optical_check.csv")
    if len(near) != 7 or len({r["radio_visit"] for r in near}) != 7:
        raise ValueError("expected the seven distinct December radio visits in PR 49")
    temporal = []
    min_deg = []
    for r in near:
        visit = r["radio_visit"]
        a, b, c = [ephem[visit, phase] for phase in ("start", "mid", "end")]
        stamp = utc_mjd(r["optical_utc"])
        delta = (stamp-b)*86400
        if not (a < b < c) or abs(delta - Decimal(r["dt_seconds"])) > Decimal("0.05"):
            raise ValueError(f"time columns disagree for {visit}")
        sep = float(sky[visit]["closest_beam_arcsec"])/3600
        min_deg.append(sep)
        if a <= stamp < c:
            temporal.append({"visit": visit, "dt_s": round(float(delta), 3),
                             "nearest_beam_to_midpoint_ephemeris_deg": round(sep, 5),
                             "beam0_header_to_optical_deg": round(float(r["radio_header_sep_deg"]), 5)})
    objects = json.loads((base/"stellar_headers.json").read_text())
    days = {x["day"] for x in objects}
    if not days:
        raise ValueError("empty stellar sample")
    for day in days:
        pair = [x for x in objects if x["day"] == day]
        if len(pair) != 2 or {x["role"] for x in pair} != {"on", "off"}:
            raise ValueError(f"unpaired ON/OFF observations on {day}")
        for x in pair:
            if (x["target"].upper() == "HIP114622") != (x["role"] == "on"):
                raise ValueError(f"unexpected pointing role on {day}")
    raw = sum(x["object_bytes"] for x in objects)
    sizes = [x["nt"]*x["cut_width"]*x["nifs"]*x["nbits"] for x in objects]
    if any(n % 8 for n in sizes):
        raise ValueError("packed data require a different estimate")
    return {"december_visits": len(near),
            "distinct_optical_ids_in_nearest_rows": len({r["obsid"] for r in near}),
            "optical_timestamps_in_nominal_scan": temporal,
            "minimum_nearest_beam_offset_deg": round(min(min_deg), 5),
            "note": "Optical astrometry and radio visit geometry only. No flux or signal test.",
            "stellar_files": len(objects), "stellar_days": len({x["day"] for x in objects}),
            "source_object_bytes": raw, "packed_cutout_payload_bytes": sum(sizes)//8,
            "warning": "Logical array sizes exclude chunk overread, compression, and network transfers.",
            "inputs_sha256": {p: sha(base/p) for p in
                              ("sky_coverage.csv", "ephemeris.csv", "optical_check.csv", "stellar_headers.json")}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", help="path to research/seti-discovery/results at PR 49")
    print(json.dumps(audit(parser.parse_args().results), indent=2))
