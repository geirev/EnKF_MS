#!/usr/bin/env bash
set -euo pipefail
exe=$1
fc=$2
read -r -a compile_flags <<< "$3"
read -r -a link_flags <<< "$4"
analysis=$5
sampling=$6
read -r -a libs <<< "$7"
build=$8
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OMP_NUM_THREADS=1
cd "$tmp"
objects=(m_assimilation_old m_ies m_ies_steplength m_enkfprep m_prepY m_pertE m_scaling
         m_readinfile m_model mod_shapiro mod_state mod_dimensions mod_observation)
args=()
for obj in "${objects[@]}"; do args+=("$build/$obj.o"); done
"$fc" "${compile_flags[@]}" -I"$build" -I"$analysis" -I"$sampling" -c "$here/check_analysis.F90" -o analysis_test.o
"$fc" "${link_flags[@]}" -o analysis_test analysis_test.o "${args[@]}" \
    "$analysis/libenkfanalysis.a" "$sampling/libsampling.a" "${libs[@]}"
./analysis_test

# Small coupled-model cases using both assimilation paths and a partial final window.
make_input() {
    local output=$1 old=$2 method=$3 steps=$4 mode=$5 covariance=$6 loc=$7 sim=$8
    cat > infile.in <<INPUT
#1.1 regression
$output
8
6
2
1 1
F
#1
10.0
10.0
0
#2
F
1.0
1.0
0.0
0.0
0.3
0.3
#3
5
3
1
1
1
1
#4
$old
$method
$steps
0.5
$mode
F
$sim
0.99
$covariance
0.05
T
F
0 1.0
#5
$loc
20.0
0.5
T
2.0
#6
32.0
-1.0
-0.5
0.003
0.0
1.0
256.0
-1.0
-1.0
0.003
0.0
1.0
1.0
INPUT
}
run_case() {
    local name=$1
    shift
    make_input "$name" "$@"
    "$exe" > "$name.log" 2>&1 || { cat "$name.log"; exit 1; }
    [[ $(wc -l < "$name/rmse.dat") -eq 7 ]]
    [[ -s "$name/rmset.dat" ]]
    if grep -Eiq 'nan|infinity|\*\*\*\*' "$name/rmse.dat" "$name/rmset.dat"; then
        echo "Nonfinite diagnostics: $name" >&2; exit 1
    fi
}
run_case es10 F MDA 1 10 diagonal 0 F
run_case mda13 F MDA 2 13 diagonal 0 T
run_case ies10 F IES 3 10 diagonal 0 T
run_case ies13 F IES 3 13 gaussian 0 F
run_case local21 T MDA 1 21 gaussian 1 F
run_case adaptive23 T MDA 1 23 diagonal 2 F
OMP_NUM_THREADS=2 run_case es10_omp F MDA 1 10 diagonal 0 F
cmp es10/rmse.dat es10_omp/rmse.dat
make_input invalid F MDA 1 10 diagonal 0 F
sed -i '3s/.*/1/' infile.in
if "$exe" > invalid.log 2>&1; then
    echo 'Invalid input was accepted' >&2; exit 1
fi
echo 'Coupled-model regression tests passed.'
