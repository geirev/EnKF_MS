# EnKF_MS

Multiscale data assimilation with coupled Kuramoto–Sivashinsky equations.

<p align="center">
<img src="doc/avea.png" width="300">
<img src="doc/aveo.png" width="300">
</p>

## Installation

Clone the three repositories into the same parent directory:

```bash
git clone https://github.com/geirev/EnKF_MS.git
git clone https://github.com/geirev/EnKF_analysis.git
git clone https://github.com/geirev/EnKF_sampling.git
cd EnKF_MS
```

On Ubuntu/Debian, install GNU Fortran and the numerical libraries:

```bash
sudo apt install make gfortran libblas-dev liblapack-dev libfftw3-dev perl gnuplot
```

On macOS, install GCC, FFTW, OpenBLAS/LAPACK, and GNU Make using Homebrew.
Use `LIBDIR` and `LIBS` if the libraries are not in your compiler's default search path.

Build the executable and dependencies with one command:

```bash
make -j8
make install              # defaults to $HOME/bin
make help
make DEBUG=1 -j8 check   # checked build and small regression tests
```

Options follow the EnKF_analysis and EnKF_sampling conventions:

- `COMPILER=gnu` (default) or `COMPILER=nvhpc`; alternatively `GFORTRAN=1` or `GFORTRAN=0`.
- `DEBUG=1` enables bounds and floating-point exception checks.
- `OPENMP=0` disables OpenMP; the default is 1.
- `BUILD=/path/to/build`, `BINDIR=/path/to/bin`, `ANALYSIS_DIR`, `SAMPLING_DIR`.
- `FFLAGS`, `F90FLG`, `CPPFLAGS`, `LIBDIR` and `LIBS` override settings.
- `make clean` removes application products, not dependency archives; `make clean-libs` cleans the latter.
- `make new` regenerates source and module-dependency files after adding/removing sources.

Double precision is required. The dependent libraries are built into separate
subdirectories of BUILD, using the same compiler and precision. The reviewed
library interfaces correspond to EnKF_analysis commit `8234f27` and
EnKF_sampling commit `73d1631`; later compatible versions can also be used.

## Run

The [Example](Example/) directory contains a ready-to-run configuration in
[`infile.base`](Example/infile.base). From the repository root, after building:

```bash
cd Example
mkdir -p Run
cp infile.base Run/infile.in
cd Run
vi infile.in
export OMP_NUM_THREADS=8
../../build/multiscale
```

Edit `infile.in` to change the experiment settings. The base case uses the old
analysis with distance-dependent localization. Outputs are stored in the
directory specified on line 2 of the input file. If installed via
`make install`, the executable can also be invoked as `multiscale`, provided
`$HOME/bin` is on your PATH.

For a non-localized ES test, run the following from the repository root:

```bash
cd test
export OMP_NUM_THREADS=8
MULTISCALE=../build/multiscale ./run.sh infile.ES-w05-d2
```

The test batch script copies each selected case to `infile.in`, runs the model
and optionally plots its outputs using gnuplot. It does not edit case files.

## Input file

All supplied input files and templates now use version **1.1**, including
[`Example/infile.base`](Example/infile.base) and
[`test/infile.ES-w05-d2`](test/infile.ES-w05-d2).
The line after the window length contains two integers: the assimilation
spin-up and diagnostic spin-up, respectively.
The model runs exactly the requested number of output timesteps, allowing a
shorter final assimilation window. Observations at the spin-up boundary are
excluded as in the original algorithm (assimilation windows are open on the left).

Both versions require the five-field localization section (#5), followed by
the model parameters (#6), including the ocean timescale multiplier epsilon.
Version 1.0 remains supported with implicit spin-up defaults of 50 and 200.
The migrated Example and MWR2023 inputs explicitly set `50 200`, preserving
these defaults. The MWR2023 cases retain `local=0` and `epsilon=1.0`. Because
these cases run for 200 timesteps, the diagnostic averaging interval is
empty and only time-resolved RMSE/spread is produced, not `rmset.dat`.
To obtain time-averaged diagnostics over timesteps 51 through 200, set
the spin-up line to `50 50` instead, as in the test case.

Supported analysis options:

| Path | Method and modes |
|---|---|
| New (`oldana=F`) | MDA (one step = ES) or IES, mode 10 (exact covariance whitening), mode 13 (sampled errors). |
| Old (`oldana=T`) | MDA, modes 10, 11, 12, 13, 21, 22, 23; optional inflation and localization. |

The new path uses the known covariance for whitening, including Cholesky
whitening for Gaussian-correlated errors. Mode 13 still uses sampled errors in
its low-rank inversion. A non-positive-definite covariance is reported rather
than silently regularized. The Gaussian spectrum uses the periodic sampling
grid and the historical common spacing `Lxa/nx`; different observation times
and model components are independent. For the old path, `Rexact` selects the
known rather than sample covariance when R is used; mode 10 always uses known R.

IES holds perturbations fixed, checks each trial against the accepted cost,
and reduces the step length on rejection. The number of requested steps
is a maximum number of trials. `lsim=F` retains the final regression-based
window update using the accepted coefficients, while `lsim=T` uses the
accepted resimulated trajectory. Thus the accepted cost corresponds to the
resimulated trial, not necessarily the final regression trajectory.

System noise, Shapiro filtering, Levenberg–Marquardt damping, and localization
or inflation in the new algorithm are not implemented; unsupported selections
are rejected instead of being silently ignored.

## Publication reproducibility

The MWR2023 experiments are available on branch `MWR2023`:

```bash
git fetch origin
git switch MWR2023
```

The separate-update experiments use branch `SeparateDA`. Inputs and scripts
are in `mwr2023cases`; the historic seed file assumes GNU Fortran. The
inputs on `main` have been adapted to the current reader; use the original
inputs on the historical branches to reproduce the publications. For the
localization paper, use `git switch --detach vlocal`. These historical versions
have not been modified by the main-branch corrections.

For exact replication, record the matching dependency commits, compiler and
flags, FFTW and BLAS/LAPACK versions, and the seed file. The historical
dependency commit hashes have not been established here.

## Current model and memory configuration

The current-window prior is allocated only for the new analysis and occupies
at most `(nrw+1)*nrens*2*nx*8` bytes rather than an additional full trajectory.
For the example (200 steps, 5-step windows, 1000 members), the two trajectory
buffers together decrease from about 6.13 GiB to 3.16 GiB (excluding other work
arrays). The full trajectory remains available for space-time diagnostics.

The final optional logical input line `ldiff_nyquist` defaults to false,
preserving the historical zero Nyquist diffusion. Set it true to retain
second- and fourth-derivative diffusion while zeroing only the first derivative
at the even-grid Nyquist mode. FFT plans are created/destroyed serially;
new-array execution allows concurrent member simulation. The time-step
calculation uses `dtout/nrsteps`. Coupling coefficients retain their original
per-internal-step interpretation; no factor of dt or dealiasing was added.

The random seed routine now comes from EnKF_sampling. Its seed initialization
can consume a different number of random draws than the former local routine.
The bug fixes also intentionally change some analysis results. Do not expect
bitwise reproduction of older main-branch experiments from the same seed.
