#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
exe=${MULTISCALE:-multiscale}
shopt -s nullglob
cases=("$@")
if (( ${#cases[@]} == 0 )); then cases=(infile.*); fi
ran=0
for input in "${cases[@]}"; do
    [[ -f "$input" && "$input" != infile.in ]] || continue
    exp=$(awk 'NR==2 {print $1}' "$input")
    [[ "$exp" =~ ^[[:alnum:]_.-]+$ && "$exp" != "." && "$exp" != ".." && "$exp" != -* ]] || exit 1
    cp -- "$input" infile.in
    "$exe" | tee "${exp}.log"
    if command -v gnuplot >/dev/null && [[ -d "$exp" ]]; then
        (cd "$exp"; gnuplot ../cpdf2.gnu; gnuplot ../rms.gnu
         if [[ -f costf.dat ]]; then gnuplot ../costf.gnu; fi)
    fi
    ran=1
done
(( ran == 1 )) || { echo 'No experiment input files found' >&2; exit 1; }
