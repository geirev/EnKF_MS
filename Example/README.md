# Data assimilation example

The `Example` directory contains input files and scripts for running data
assimilation experiments and visualising the results.

## Running a single experiment

The file `infile.base` is the only required input file for an experiment.
Create a separate `Run` directory for your experiments and copy the base
configuration into it as `infile.in`.

From the `Example` directory, after building the model:

```bash
mkdir -p Run
cp infile.base Run/infile.in
cd Run
vi infile.in
export OMP_NUM_THREADS=8
../../build/multiscale
```

Adjust the number of OpenMP threads to suit your computer. If the executable
has been installed and is on your PATH, you can simply run `multiscale`.

The first input value in `infile.in`, immediately after the version header,
specifies the experiment name. The model creates a subdirectory with this
name in the `Run` directory and stores the experiment outputs there.

The exception is `seed.dat`, which is stored in the `Run` directory itself
and read by subsequent experiments. Retain this file if you wish to reuse
the random seed.

## Plotting the results

The Gnuplot script `cpdf.gnu` generates PDF plots of:

- The reference solution.
- The estimated ensemble mean.
- The estimated ensemble standard deviation.

From the directory containing the experiment results,
available in that directory, run:

```bash
gnuplot cpdf.gnu
```
or run gnuplot with the path to the `cpdf.gnu` file.

## Running multiple experiments

The shell script `run.sh` automates a series of experiments. It uses the
template `Xinfile.BASE` to generate a new `infile.in` for each case, runs
the model and stores the residual information for each experiment.

Keep the script and its input template together in the working directory.
Edit the experiment settings in `run.sh` as needed, then execute:

```bash
./run.sh
```

## Additional plotting files

- `tecplot/` contains configuration files previously used to visualise
  residual results with Tecplot.
- `gnuplot/` contains additional Gnuplot scripts for plotting experiment results.
