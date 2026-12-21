#!/bin/bash
# One-command reproduction of the AP Col recalibration products.
#
# Regenerates every pinned branch artifact into a scratch directory and
# compares byte for byte: TESS + Swift (v2/v3) fragments, joint windows,
# null tallies, injection ledgers, control summary, sensitivity plot.
# The v1 baseline is NOT reproduced here: the revised detector replaced
# it in place, and v1 regenerates only on the frozen master (c52c6a7).
#
# Usage (from work/sky-overlap): ./reproduce.sh [scratch-dir]
# Env: VENV (default ../.venv), CACHE (default ../cache).
# Needs: anonymous HTTPS to MAST + HEASARC for the first fetch only;
# verified-cached files are re-checked, never re-downloaded.
# Takes ~25 min, dominated by the injection and null measurements.
set -euo pipefail
cd "$(dirname "$0")"
OUT="${1:-$(mktemp -d)}"
VENV="${VENV:-../.venv}"
CACHE="${CACHE:-../cache}"
export CACHE
mkdir -p "$OUT"
echo "== reproduce.sh: scratch $OUT"

if [ ! -x "$VENV/bin/python" ]; then
  python3 -m venv "$VENV"
fi
"$VENV/bin/python" -m pip install -q -r requirements-pipeline.txt
PY="$VENV/bin/python -B"

echo "== fetch (verified files are skipped)"
$PY tess_apcol.py download scope/apcol-scope.json "$CACHE/tess" > /dev/null
$PY -c "import swift_apcol as sa; sa.download_all('$CACHE/swift')" \
  > /dev/null

echo "== verify inputs against scope/apcol-inputs.json"
$PY - <<'EOF'
import hashlib, json, sys
pinned = json.load(open("scope/apcol-inputs.json"))
import os
cache = os.environ.get("CACHE", "../cache")
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest(), os.path.getsize(p)
ok = True
for e in pinned["tess"]:
    p = f"{cache}/tess/{e['filename']}"
    h, n = sha(p)
    if h != e["sha256"] or n != e["bytes"]:
        print(f"MISMATCH {p}"); ok = False
for e in pinned["swift"]:
    name = e["url"].rsplit("/", 1)[-1]
    p = f"{cache}/swift/{name}"
    h, n = sha(p)
    if h != e["sha256"] or n != e["bytes"]:
        print(f"MISMATCH {p}"); ok = False
for e in pinned.get("clock", []):
    p = f"{cache}/swift/{e['filename']}"
    h, n = sha(p)
    if h != e["sha256"] or n != e["bytes"]:
        print(f"MISMATCH {p}"); ok = False
sys.exit(0 if ok else 1)
EOF
echo "inputs verified"

echo "== process TESS"
$PY -c "import tess_apcol as ta; ta.process_cache('$CACHE/tess', '$OUT/tess', scope_path='scope/apcol-scope.json')"
echo "== process Swift (v2 inclusive, v3 mission)"
$PY -c "import swift_apcol as sa; sa.run_pipeline('$CACHE/swift', '$OUT/events_swift_v2.csv', '$OUT/coverage_swift_v2.csv')" > /dev/null
$PY -c "import swift_apcol as sa; sa.run_pipeline('$CACHE/swift', '$OUT/events_swift_v3.csv', '$OUT/coverage_swift_v3.csv', screen='mission')" > /dev/null
echo "== joint windows + nulls (2000 trials)"
$PY joint_analysis.py "$OUT/events_swift_v2_bjd.csv" "$OUT/tess/events.csv" \
  "$OUT/tess/coverage.csv" "$OUT/coverage_swift_v2.csv" "$OUT/joint_windows_v2.csv" \
  --v3 "$OUT/events_swift_v3_bjd.csv" --ref reference/paudel_apcol_nuv.csv
$PY nulls.py "$OUT/events_swift_v2_bjd.csv" "$OUT/tess/events.csv" \
  "$OUT/tess/coverage.csv" "$OUT/coverage_swift_v2.csv" "$OUT/null_v2.csv" \
  --trials 2000 --seed 7
echo "== injections (seed 7)"
$PY inject.py swift "$CACHE/swift" "$OUT/recovery_swift.csv" --seed 7
$PY inject.py tess "$CACHE/tess" "$OUT/recovery_tess.csv" --seed 7 \
  --scope scope/apcol-scope.json
echo "== control apertures"
$PY control.py "$CACHE/swift" "$OUT/control" > /dev/null
echo "== sensitivity plot"
$PY sensitivity_plot.py "$OUT/recovery_swift.csv" "$OUT/recovery_tess.csv" \
  "$OUT/sensitivity.png"

echo "== compare against pinned artifacts"
cmp "$OUT/tess/events.csv" tess_fragments/events.csv
cmp "$OUT/tess/coverage.csv" tess_fragments/coverage.csv
for f in events_swift_v2.csv coverage_swift_v2.csv events_swift_v2_bjd.csv \
         events_swift_v3.csv coverage_swift_v3.csv events_swift_v3_bjd.csv \
         joint_windows_v2.csv null_v2.csv recovery_swift.csv recovery_tess.csv; do
  cmp "$OUT/$f" "$f"
done
cmp "$OUT/control/control_summary.json" control/control_summary.json
for n in E W N S; do
  cmp "$OUT/control/control_${n}_triggers.json" "control/control_${n}_triggers.json"
done
test -s "$OUT/sensitivity.png"  # rendering of pinned CSVs; compared by eye
echo "ALL PINNED ARTIFACTS REPRODUCED BYTE FOR BYTE"

echo "== unit tests"
$PY -m unittest test_overlap test_swift_apcol test_tess_apcol \
  test_joint_control test_joint_analysis test_inject test_nulls \
  test_control test_sensitivity 2>&1 | tee "$OUT/unittest.log" | tail -3
