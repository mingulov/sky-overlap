"""Extract published AP Col flare times from the Paudel et al. arXiv source.

Reads the NUV flare table and the TESS-counterpart table in
uv_tess_flare_properties_final.tex (arXiv 2404.12310v1, published as
ApJ 971, 24, Tables 9 and 10) and writes two small reference CSVs.

Times are BJD - 2457000 in days, exactly as printed. The dagger marks
NUV flares with an optical counterpart. This is a validation reference
only: step 2 must derive events independently from TESS and Swift data
and compare against these rows (misses, blends, false matches).

Usage:
  python3 -B extract_paudel_apcol.py <tex-file> <out-dir>
"""
import csv
import re
import sys
from pathlib import Path

NAME = "AP Col"
BS = chr(92)  # backslash; LaTeX table rows end with two of them
ROW = re.compile(r"^(AP Col|&)")


def is_number(s):
    try:
        float(s)
        return True
    except ValueError:
        return False


def block(lines, start_marker, cap, time_cell):
    """Collect AP Col rows until another star's rows or the cap.

    Hline separators and label rows (e.g. the Cycle 3 banner inside the
    NUV table) are skipped: a row is kept only if its time cell parses
    as a number.
    """
    rows, in_block, end = [], False, 0
    for i, line in enumerate(lines):
        s = line.strip()
        if s.startswith(start_marker):
            in_block = True
        if not in_block or not ROW.match(s):
            continue
        c = cells(s)
        if c[0] not in (NAME, ""):
            end = i
            break
        if is_number(c[time_cell]):
            rows.append(s)
        if len(rows) >= cap:
            end = i
            break
    return rows, end


def cells(row):
    s = row.strip()
    assert s.endswith(BS * 2), row
    return [c.strip() for c in s[:-2].split("&")]


def parse_nuv(rows):
    out = []
    for row in rows:
        c = cells(row)
        assert c[0] in (NAME, "") and c[1] in ("", "16"), row
        counterpart = "dag" in c[2]
        nid = c[2].split("$")[0].strip()
        out.append([nid, c[3], c[4], c[5], c[6], c[7], c[8],
                    int(counterpart)])
    return out


def parse_tess(rows):
    out = []
    for row in rows:
        c = cells(row)
        assert c[0] in (NAME, "") and c[1].isdigit(), row
        out.append(c[1:8])
    return out


def write_csv(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def main():
    tex = Path(sys.argv[1])
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    lines = tex.read_text().splitlines()
    # NUV table comes first in the file, TESS-counterpart table second.
    nuv, end = block(lines, NAME + " & 16", 16, 3)
    assert len(nuv) == 16, f"expected 16 NUV rows, got {len(nuv)}"
    tess, _ = block(lines[end:], NAME + " & 1 &", 4, 2)
    assert len(tess) == 4, f"expected 4 TESS rows, got {len(tess)}"
    write_csv(out / "paudel_apcol_nuv.csv",
              ["nuv_id", "tstart", "tstop", "duration_min", "peak_flux",
               "amplitude", "energy", "has_optical_counterpart"],
              parse_nuv(nuv))
    write_csv(out / "paudel_apcol_tess.csv",
              ["nuv_id", "tstart", "tstop", "tpeak", "ed", "logE",
               "amplitude"],
              parse_tess(tess))
    print(f"wrote {out}/paudel_apcol_nuv.csv (16 rows)")
    print(f"wrote {out}/paudel_apcol_tess.csv (4 rows)")


if __name__ == "__main__":
    main()
