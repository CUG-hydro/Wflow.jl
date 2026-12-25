# Moselle daily kernel experiments

This standalone experiment pins **Wflow 1.0.4** in its own Julia environment.
It does not load the development package in the parent repository or change its
defaults. The Moselle configuration uses 86,400 s per model step. The reference
runs cover 2000 and three 18-day windows, with no hourly validation.

## Reproduce the short calibration

Use Linux x86-64 with AVX-512F/DQ and FMA, GCC, glibc 2.35+ with libmvec,
Julia 1.11.7 and Python 3. Run from this directory in a fresh process.
The Julia scripts compile shared libraries locally. Do not run two jobs in
the same directory as they overwrite intermediate files.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. download.jl
python3 prepare_obs.py
WFLOW_DRAIN=strict julia --project=. -O2 -t1 run_calibration9.jl
```

The download script checks three official NetCDF files against checksums.txt.
The observation script uses [Hub’Eau Hydrométrie](https://hubeau.eaufrance.fr/)
station A793061001, QmnJ for 2000. It also accepts a local observations.json
response for the query in observations_url.txt. Quality code 20 values are
converted from L/s to m³/s. Other values become NaN. Historical observations
can be revised. Raw data and generated outputs are excluded from Git.

The short run trains a neural parameter map with three SPSA/Adam updates and
replays the fitted weights with V6. Inspect candidate_review_strict.csv for
daily flows. This is a small benchmark and does not establish convergence.
The two ratio files hold fixed parameter multipliers for comparisons.
annual6.csv contains simulated flows for regression checks.

## Further checks

- [V9 benchmarks and training](README_V9.md) covers strict, fast, cache and combined modes. Fast uses the matched drainage formula.
- [Drainage validation](README_validation.md) compares matched and limited with independent integration. The limited correction is tested separately and is not enabled by fast mode. Install NumPy and SciPy for these checks.
- [Reference summaries](reference/) contain selected results from the original runs. Generate the full intermediate CSV files with the corresponding Julia and Python commands before running the verification scripts.
