# MWR2023 cases

The inputs on the main branch use version 1.1 with localization disabled
and an ocean timescale multiplier of one. The explicit spin-up settings
`50 200` retain the version 1.0 defaults. For time-averaged RMSE/spread over
timesteps 51–200, change the spin-up line to `50 50`.

To run a single case, after building the model, execute from this directory:

```bash
export OMP_NUM_THREADS=14
cp infile.ES-w05-d2 infile.in
../build/multiscale
```

The historical `run.sh` and plotting scripts are also provided for batch
experiments. The `MWR2023` branch contains the code and original input format
used in the paper; the `SeparateDA` branch contains the separate-assimilation
implementation. Use the matching historical versions for publication
reproduction.
