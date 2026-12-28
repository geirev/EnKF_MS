#!/usr/bin/env bash
set -euo pipefail
# Plot existing experiment directories; never change or run input files.
shopt -s nullglob
cases=("$@")
if (( ${#cases[@]} == 0 )); then cases=(infile.*); fi
for input in "${cases[@]}"; do
    [[ -f "$input" && "$input" != infile.in ]] || continue
    exp=$(awk 'NR==2 {print $1}' "$input")
    [[ "$exp" =~ ^[[:alnum:]_.-]+$ && "$exp" != "." && "$exp" != ".." && "$exp" != -* ]] || exit 1
    if [[ -d "$exp" ]]; then
        (cd "$exp"; gnuplot ../rms.gnu)
    fi
done
