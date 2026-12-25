#!/bin/sh
# Reproduce data/unit_tests.json.gz, data/controls_2d.json.gz, and
# data/fine_history.json.gz directly from unmodified data/solve.cpp.gz.
#
# Usage:
#   FFTW_INC=/path/to/fftw/include FFTW_LIB=/path/to/fftw/lib sh diagnostics/run_all.sh
#
# Notes:
#   - Compiles unit_tests.cpp and run_control.cpp against data/solve.cpp.gz
#     extracted to a temporary directory (no repository source modified).
#   - Runs independent single-threaded processes in parallel (up to 8 cores).
set -eu

REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
WORK_DIR="$(mktemp -d)"
CLEANUP=1
trap 'if [ "$CLEANUP" -eq 1 ]; then rm -rf "$WORK_DIR"; else echo "Kept WORK_DIR=$WORK_DIR"; fi' EXIT
CLEANUP=0

CXX="${CXX:-g++}"
FFTW_INC="${FFTW_INC:-}"
FFTW_LIB="${FFTW_LIB:-}"

INC_FLAG=""
LIB_FLAG=""
if [ -n "$FFTW_INC" ]; then INC_FLAG="-I$FFTW_INC"; fi
if [ -n "$FFTW_LIB" ]; then LIB_FLAG="-L$FFTW_LIB -Wl,-rpath,$FFTW_LIB"; fi

gzip -dc "$REPO_DIR/data/solve.cpp.gz" > "$WORK_DIR/solve.cpp"
cp "$REPO_DIR/diagnostics/unit_tests.cpp" "$WORK_DIR/unit_tests.cpp"
cp "$REPO_DIR/diagnostics/run_control.cpp" "$WORK_DIR/run_control.cpp"

$CXX -O3 -std=c++17 -fopenmp $INC_FLAG "$WORK_DIR/unit_tests.cpp" $LIB_FLAG -lfftw3 -o "$WORK_DIR/unit_tests"
$CXX -O3 -std=c++17 -fopenmp $INC_FLAG "$WORK_DIR/run_control.cpp" $LIB_FLAG -lfftw3 -o "$WORK_DIR/run_control"

OMP_NUM_THREADS=1 "$WORK_DIR/unit_tests" "$WORK_DIR/unit_tests.json"

# Pack runs across at most 8 concurrent single-threaded processes.
OMP_NUM_THREADS=1 "$WORK_DIR/run_control" case4_ppc16_rep0_t100 96 48 8 16 0.12  0.5 100.0 0.12 0 "$WORK_DIR/case4_ppc16_rep0_t100.json" &
OMP_NUM_THREADS=1 "$WORK_DIR/run_control" case4_ppc32_rep1_t36  96 48 8 32 0.12  0.5  36.0 0.12 1 "$WORK_DIR/case4_ppc32_rep1_t36.json" &
OMP_NUM_THREADS=1 "$WORK_DIR/run_control" case0_ppc16_rep0_t65  96 48 8 16 0.024 0.5  65.0 0.12 0 "$WORK_DIR/case0_ppc16_rep0_t65.json" &
OMP_NUM_THREADS=1 "$WORK_DIR/run_control" p012_2d_t300          96 48 1 16 0.12  0.5 300.0 12.5 0 "$WORK_DIR/p012_2d_t300.json" &
OMP_NUM_THREADS=1 "$WORK_DIR/run_control" p0024_2d_t300         96 48 1 16 0.024 0.5 300.0 12.5 1 "$WORK_DIR/p0024_2d_t300.json" &
OMP_NUM_THREADS=1 "$WORK_DIR/run_control" p0024_2d_g0_t300      96 48 1 16 0.024 0.0 300.0 12.5 3 "$WORK_DIR/p0024_2d_g0_t300.json" &
(
  OMP_NUM_THREADS=1 "$WORK_DIR/run_control" p012_2d_t100        96 48 1 16 0.12  0.5 100.0  2.0 0 "$WORK_DIR/p012_2d_t100.json"
  OMP_NUM_THREADS=1 "$WORK_DIR/run_control" p0_2d_t100          96 48 1 16 0.0   0.5 100.0  2.0 0 "$WORK_DIR/p0_2d_t100.json"
) &
OMP_NUM_THREADS=1 "$WORK_DIR/run_control" p0024_2d_t100         96 48 1 16 0.024 0.5 100.0  2.0 0 "$WORK_DIR/p0024_2d_t100.json" &
wait

python3 - "$WORK_DIR" "$REPO_DIR/data" <<'PY'
import gzip, io, json, os, sys
wdir, ddir = sys.argv[1], sys.argv[2]

def dump_gz(path, obj):
    raw = (json.dumps(obj, indent=2, sort_keys=True) + "\n").encode("utf-8")
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", compresslevel=9, mtime=0, fileobj=buf) as gz:
        gz.write(raw)
    with open(path, "wb") as fh:
        fh.write(buf.getvalue())

unit = json.load(open(os.path.join(wdir, "unit_tests.json")))
dump_gz(os.path.join(ddir, "unit_tests.json.gz"), unit)

ctrl_names = [
    "p012_2d_t100",
    "p0024_2d_t100",
    "p0_2d_t100",
    "p012_2d_t300",
    "p0024_2d_t300",
    "p0024_2d_g0_t300",
]
controls = {
    "schema": "pc-8963-controls-2d-v1",
    "solver": "data/solve.cpp.gz",
    "wrapper": "diagnostics/run_control.cpp",
    "note": "With nz=1, z=0 so e(z) = 1 + 0.15*cos(0) = 1.15; initial flux_range is 1.15x the z-averaged 3D F0.",
    "runs": {k: json.load(open(os.path.join(wdir, f"{k}.json"))) for k in ctrl_names},
}
dump_gz(os.path.join(ddir, "controls_2d.json.gz"), controls)

fine_names = [
    "case4_ppc16_rep0_t100",
    "case4_ppc32_rep1_t36",
    "case0_ppc16_rep0_t65",
]
fine = {
    "schema": "pc-8963-fine-history-v1",
    "solver": "data/solve.cpp.gz",
    "wrapper": "diagnostics/run_control.cpp",
    "note": "Finely sampled 3D archive realizations (dt_out = 0.12 = 3 * dt) resolving the ~0.7-period flux_range oscillation aliased by the archive's 3.125 spacing.",
    "runs": {k: json.load(open(os.path.join(wdir, f"{k}.json"))) for k in fine_names},
}
dump_gz(os.path.join(ddir, "fine_history.json.gz"), fine)
print("PACKED OK")
PY
CLEANUP=1
echo "ALL DIAGNOSTICS COMPLETE"
