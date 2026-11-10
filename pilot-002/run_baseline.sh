#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
  echo "Usage: CELLPROFILER=/path/to/cp bash run_baseline.sh TIFF_INPUT_DIR OUTPUT_DIR" >&2
  exit 2
fi
pilot_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
input_dir="$(cd "$1" && pwd)"
mkdir -p "$2"
output_dir="$(cd "$2" && pwd)"
if [[ -n "$(find "$output_dir" -mindepth 1 -maxdepth 1 -print -quit)" ]]; then
  echo "Choose an empty output directory to avoid mixing runs." >&2
  exit 2
fi
scratch_dir="$(mktemp -d)"
trap 'rm -rf -- "$scratch_dir"' EXIT
"${CELLPROFILER:-cellprofiler}" -c -r -p "$pilot_dir/baseline.cppipe" \
  -i "$input_dir" -o "$output_dir" -t "$scratch_dir" -L 20
