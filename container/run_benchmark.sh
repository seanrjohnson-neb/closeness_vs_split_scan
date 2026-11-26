#!/usr/bin/env bash
# Container entry point: run the benchmark Makefile into a named output folder.
#
#   apptainer run hornung_benchmark.sif download
#   apptainer run hornung_benchmark.sif OUT_DIR [TARGET ...] [VAR=value ...]
#
# Run it from the repository root, so that the inputs are found at ./data/hdf, or point
# HB_DATA_DIR at the folder holding <FAM>.hdf. "download" fetches them from Zenodo first.
# TARGET defaults to "all"; "smoke" is a few-minute check. VAR=value pairs go to make,
# e.g. WORK=/scratch/hb NETS="GH55 GH68".
set -euo pipefail

CODE=/opt/hornung_benchmark
usage() {
    sed -n '2,10p' "$0" | sed 's/^# \{0,1\}//'
    echo
    echo "Targets:"
    sed -n 's/^#   make \([a-z-]*\) *\(.*\)$/  \1\t\2/p' "$CODE/Makefile" | expand -t 14
    exit "${1:-0}"
}
[[ $# -ge 1 ]] || usage 2
case $1 in -h|--help|help) usage 0 ;; esac

data=${HB_DATA_DIR:-$PWD/data/hdf}
if [[ $1 == download ]]; then
    exec python3 -I "$CODE/scripts/download_data.py" --dest "$data" "${@:2}"
fi

out=$1; shift
if [[ ! -f $data/GH55.hdf ]]; then
    echo "error: no input networks at '$data'." >&2
    echo "Run from the repository root after 'apptainer run hornung_benchmark.sif download'," >&2
    echo "or set HB_DATA_DIR to the folder holding <FAM>.hdf." >&2
    exit 2
fi
mkdir -p "$out/logs"
out=$(cd "$out" && pwd)
data=$(cd "$data" && pwd)

# make cannot handle spaces in target paths, so it runs inside the output folder with OUT=.
args=("$@")
[[ ${#args[@]} -gt 0 ]] || args=(all)
cd "$out"
echo "== $(date -Is)  run-benchmark ${args[*]}  (out: $out, data: $data)" >> logs/make.log
set +e
make -f "$CODE/Makefile" OUT=. DATA="$data" "${args[@]}" 2>&1 | tee -a logs/make.log
status=${PIPESTATUS[0]}
echo "== $(date -Is)  exit $status" >> logs/make.log
exit "$status"
