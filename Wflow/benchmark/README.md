# Moselle SBM land benchmark

Run from the repository root on a quiet machine. The script uses the official
`Wflow/test/sbm_config.toml` and its DVC inputs. Keep the same Julia build,
thread count, machine, forcing, solver, steps and repetitions across revisions.

```sh
pixi run instantiate-julia
pixi run download-test-data
pixi run julia --startup-file=no -t1 --project=Wflow Wflow/benchmark/sbm_land.jl 1,2,3,4,5,6,7,8 11 analytical
```

Pass a comma-separated list of one-based steps, a repetition count and a
solver (`analytical` or `explicit`). With no arguments the script measures
steps 2, 5, 7 and 8 with 11 repeats and analytical drainage. The example
above measures all eight days. The package default remains explicit.

The model advances once per day from the configured initial state. At each
selected step the benchmark copies the land state after loading forcing and
before updating hydrology. The real trajectory advances independently of
the repeated measurements. The log includes the number of grid cells with
positive transpiration so days with little atmospheric demand are visible.

## Compare against the original analytical implementation

The following commands use the same benchmark script and data for both runs.
The older worktree needs no copy of the NetCDF files. Keep both log files to
check the loaded package paths, simulation date and soil fingerprints.

```sh
git worktree add --detach ../wflow-before 5587f9bc13c9073da751346155c0076e62625cd3
pixi run julia --startup-file=no -t1 --project=../wflow-before/Wflow Wflow/benchmark/sbm_land.jl 1,2,3,4,5,6,7,8 11 analytical > ../before.csv 2> ../before.log
pixi run julia --startup-file=no -t1 --project=Wflow Wflow/benchmark/sbm_land.jl 1,2,3,4,5,6,7,8 11 analytical > ../after.csv 2> ../after.log
grep soil_sha256 ../before.log > ../before.sha
grep soil_sha256 ../after.log > ../after.sha
diff -u ../before.sha ../after.sha
awk -F, 'FNR == 1 {next} NR == FNR {a[$2]+=$3; next} {b[$2]+=$3}
    END {for (k in a) print k, a[k], b[k], a[k]/b[k]}' ../before.csv ../after.csv
```

Each stage warms up once, then runs repeatedly on fresh copies of its input.
Copying, spin-up, loading forcing and output are outside the timer. The CSV
reports median and minimum elapsed milliseconds and median allocated bytes.
Check that both runs finished and cover the same steps. The last command
sums the per-step medians by stage and prints baseline ms, candidate ms and
their ratio. Repeat in reversed order to check sensitivity to machine load.

- `land` runs the entire land hydrology update, including interception and
  snow. It excludes routing, water balance accounting and model output.
- `soil` replays soil water flow using updated boundary conditions and the
  soil state before that step. The remaining rows time individual kernels.
  These nested timings overlap and must not be added.
- The script checks replayed layer water, transfer, transpiration and
  capillary flux against the soil update. The SHA-256 diagnostic covers the
  raw bytes of all soil variable vectors after the land update. Compare it
  on the same platform and solver. It does not check the routed hydrograph.

The replay assumes the standard Moselle fixture with water demand and
surface-water reinfiltration disabled. It is a daily CPU benchmark for this
configuration, not a calibration or flood forecast validation.

## Complete 31-day simulation

Use the same data setup as above. Run the following commands from the PR
checkout. The first uses the unmodified source from the PR base.

```sh
git worktree add --detach ../wflow-main 556d70a190715cfc7acd91ea2fba04fdc57617a1
pixi run julia --startup-file=no -t1 --project=../wflow-main/Wflow Wflow/benchmark/sbm_run.jl default 3
pixi run julia --startup-file=no -t1 --project=Wflow Wflow/benchmark/sbm_run.jl default 3
pixi run julia --startup-file=no -t1 --project=Wflow Wflow/benchmark/sbm_run.jl analytical 3
```

The script discards a one-step warm-up. Each measured run reads the Moselle
configuration and initializes a fresh model. The `run_s` column includes
forcing, land processes, routing, configured NetCDF and CSV output, final
state writing and file closure. The `total_s` column also includes initialization.
Package loading, temporary directory cleanup and the output checksum are
outside the timer. Compare medians across runs. The checksum covers only
the configured scalar CSV, which can differ with analytical drainage.

## Verify routing changes

Use the same checkout and DVC data as above. Compare the routing changes with
the PR revision immediately before the first V9 routing port. This check is
separate from timing so that digest computation cannot affect the benchmark.

```sh
git worktree add --detach ../wflow-before-routing 4cf05c2840799504fa87f8599bb64d3196fe3c6e
for mode in default analytical; do
    pixi run julia --startup-file=no -t1 --project=../wflow-before-routing/Wflow Wflow/benchmark/sbm_routing.jl "$mode" > "../before-$mode.csv"
    pixi run julia --startup-file=no -t1 --project=Wflow Wflow/benchmark/sbm_routing.jl "$mode" > "../after-$mode.csv"
    diff -u "../before-$mode.csv" "../after-$mode.csv"
done
```

Check for 31 daily rows plus the header per file. Each column contains a
SHA-256 digest of the raw bytes of the component's numeric variable vectors.
This checks the overland, river, lateral subsurface, reservoir and soil states
on the same platform with the same timestep settings. It excludes boundary
conditions and file output. Use `sbm_run.jl` to compare scalar CSV output
and end-to-end runtime with the same two projects.

## V9 kernel comparisons

Use the current PR checkout. The optional native kernels target Linux x86-64
with AVX-512F/DQ and GCC. Vector drainage also needs glibc 2.35+ with libmvec.
Build locally and use absolute paths to the trusted libraries. The ordinary
Julia package does not compile or load either library by default.

```sh
out=$(mktemp -d)
gcc -O3 -shared -fPIC -ffp-contract=off -funroll-loops Wflow/src/routing/surface/wave_batch.c -o "$out/wave_batch.so"
gcc -O3 -shared -fPIC -ffp-contract=off Wflow/src/soil/drainage_avx512.c -lmvec -lm -Wl,-z,defs -o "$out/drainage.so"
export WFLOW_WAVE_LIB="$out/wave_batch.so"
export WFLOW_DRAINAGE_LIB="$out/drainage.so"
for mode in analytical drain halley batch v9; do
    pixi run julia --startup-file=no -t1 --project=Wflow Wflow/benchmark/sbm_run.jl "$mode" 3 "$out/$mode.csv" > "$out/$mode-times.csv"
done
python3 Wflow/benchmark/compare_gauges.py "$out/analytical.csv" "$out/drain.csv" "$out/halley.csv" "$out/batch.csv" "$out/v9.csv"
```

| Benchmark mode | Soil drainage | Overland wave | River wave |
|---|---|---|---|
| default | Explicit | Newton | Newton |
| analytical | Analytical | Newton | Newton |
| drain | Vector analytical | Newton | Newton |
| halley | Analytical | Halley | Halley |
| batch | Analytical | Batched Halley | Batched Halley |
| v9 | Vector analytical | Batched Halley | Batched Halley |

For regular model runs set `soil_analytical_drainage__flag = true` and/or
`kinematic_wave__halley_flag = true` under `[model]`. The corresponding
environment variables request native execution. Unset them for scalar Julia.
The benchmark isolates the selected libraries, checks eligibility and can
save the last run's configured scalar CSV to a new file (third argument).

Vector drainage requires four layers with an exponential conductivity profile.
Batched routing uses a single thread and groups up to 32 independent cells.
Adaptive routing still recomputes the global step after each substep. With
2–64 equal, integer-second substeps, the native solver can finish a batch
across the whole interval before moving downstream. Rebuild the wave library
after upgrading. Older libraries fall back to single-step batches. Surface
depression storage, linked reservoirs, competing release outlets, negative
river inflows and 1D floodplains disable batching for the affected domain.
Halley can change flows. Check timings and errors for each basin.

### Paired full runs and event replay

Use the libraries above. The paired script warms up both modes, then reverses
their order on alternating repeats. It runs the official 31-day cold-start
case including initialization and output. The fixed variant uses the V9
routing intervals (7200 s land, 3600 s river, 86400 s subsurface). Compare
solvers **within** each timestep policy. Switching policies changes the
numerical solution. Set WFLOW_BENCH_ROUTING=fixed for individual sbm_run.jl runs.

```sh
pixi run julia --startup-file=no -t1 --project=Wflow Wflow/benchmark/sbm_paired.jl "$out" 3 > "$out/paired.csv"
for policy in fixed adaptive; do
    python3 Wflow/benchmark/compare_gauges.py "$out/$policy-analytical.csv" "$out/$policy-v9.csv"
done
pixi run julia --startup-file=no -t1 --project=Wflow Wflow/benchmark/canopy_snow.jl 3
```

The paired runs exclude event replay. For repeated candidates, construct
`cache = Wflow.CanopySnowCache(model)` once per event, then use
`Wflow.run_timestep!(model; update_func = cache, write_model_output = false)`
on each step of each serial candidate. Start every candidate from the same
event state. Only vary downstream parameters such as horizontal conductivity.
The cache checks the incoming state and inputs and requires HBV snow without
glaciers. Budget about 10 MB per cached day for 50,000 cells, plus static
parameters. Discard the cache when the window or upstream inputs change.

### Validate packed drainage and wave chains

Compare the two native libraries with the earlier storage-local routing
revision. Use the same machine and GCC options for both builds. The drainage
test needs Python with NumPy and checks active depths 0 to 4, masked lanes,
block boundaries, daily and hourly inputs, and rejection before mutation.

```sh
ref=c5bc19b5799dcdb23e72a66094b0a3a1974bd64d
git show "$ref:Wflow/src/soil/drainage_avx512.c" > "$out/reference_drain.c"
git show "$ref:Wflow/src/routing/surface/wave_batch.c" > "$out/reference_wave.c"
gcc -O3 -shared -fPIC -ffp-contract=off "$out/reference_drain.c" -lmvec -lm -Wl,-z,defs -o "$out/reference_drain.so"
gcc -O3 -shared -fPIC -ffp-contract=off -funroll-loops "$out/reference_wave.c" -o "$out/reference_wave.so"
python3 Wflow/benchmark/drainage_compare.py "$out/reference_drain.so" "$WFLOW_DRAINAGE_LIB"
julia -t1 --project=Wflow Wflow/benchmark/wave_chain.jl "$out/reference_wave.so" "$WFLOW_WAVE_LIB"
```

### Fixed-step kernel and output regression

Use the native build above and the same Julia environment for both checkouts.
Run from the repository root with a fresh output directory. The current script
uses the same TOML and test data for both projects. Instantiate the older
project first if its dependencies have not been installed.

```sh
git worktree add --detach ../before-wave 696c0c9ab7951a10fb702131786641ceda539f8c
gcc -O3 -shared -fPIC -ffp-contract=off -funroll-loops ../before-wave/Wflow/src/routing/surface/wave_batch.c -o "$out/before.so"
pixi run julia -t1 --project=Wflow Wflow/benchmark/wave_chain.jl "$out/before.so" "$WFLOW_WAVE_LIB"
WFLOW_WAVE_LIB="$out/before.so" pixi run julia -t1 --project=../before-wave/Wflow Wflow/benchmark/sbm_snapshot.jl "$out/before" 4 > "$out/before.csv"
pixi run julia -t1 --project=Wflow Wflow/benchmark/sbm_snapshot.jl "$out/after" 4 > "$out/after.csv"
pixi run julia -t1 --project=Wflow Wflow/benchmark/compare_outputs.jl "$out/before" "$out/after"
```

Each process warms up and saves one untimed 31-day output snapshot. The
subsequent measurements include initialization, forcing, model updates,
output and file closure. The allocation counter also covers temporary
directory cleanup and CSV checks. Compare medians and repeat in reverse
order to check machine load. The comparison checks CSV bytes and all raw
NetCDF variable values, dimensions and element types, including restart
states. File metadata and container layout are excluded.

### Stage timings and repeated calibration windows

Build and export both native libraries as above to time the V9 kernels.
The scripts use the Moselle configuration and fixed routing steps. Unset
the library variables to run scalar kernels. All stage times are seconds.

```sh
pixi run julia -t1 --project=Wflow Wflow/benchmark/sbm_stages.jl "$out/stages"
pixi run julia -t1 --project=Wflow Wflow/benchmark/sbm_event.jl 10 0 false
pixi run julia -t1 --project=Wflow Wflow/benchmark/sbm_event.jl 10 0 true
```

The first stage row includes compilation. The three subsequent rows measure
31 days. Initialization includes loading static inputs. The output column
includes daily CSV and NetCDF writes. Final state writing and file closure
are outside the stage columns. Use sbm_snapshot.jl for complete wall time.

The event arguments are window length, leading spin-up steps and whether to
reuse snow and canopy outputs. The example alternates the original conductivity
and a spatial vector of multipliers between 0.7 and 1.3. Both paths skip daily
file writes and return all river cells. The fresh path rebuilds the model and
repeats any requested spin-up. The replay path pays those costs once and
separately reports forcing preparation and first-pass time. The script checks
all daily mean river discharges and final soil and reservoir storage.

For serial calibration, start at an initialized model or advance it to just
before the event. A candidate may supply a scalar or one multiplier per land
cell in Wflow's internal order. The result matrix is overwritten on every call.

```julia
event = Wflow.SbmEvent(model, 10)
sites = [1, 3, 5]  # internal river indices, not station IDs
flows = zeros(10, length(sites))
Wflow.run_event!(flows, event, sites, 1.0)
Wflow.run_event!(flows, event, sites, fill(1.1, model.land.soil.n))
Wflow.reset_event!(event)
Wflow.close_files(model)
```

Hold the checkpoint fixed within a candidate batch. Rebuild the event after
updating initial states or forcing. The method scales the existing exponential
horizontal conductivity profile, its ratio and the flow limit. It does not
reinitialize discharge from the new parameters. Water demand is unsupported.
Memory grows with the number of time steps and cells. Reuse the same model
serially, and keep a separate model for each concurrent window.

For the throughput test, the first one-candidate run warms up the code.
The second invocation in the same process evaluates 100 distinct spatial
conductivity maps over 10 days. It checks finiteness and verifies the original
hydrograph again after the sweep. The timer includes mapping and collecting
all river outputs. It excludes initial setup, cache priming and final checks.
No optimizer, gradients or neural network are timed.

```sh
pixi run julia -t1 --project=Wflow Wflow/benchmark/sbm_candidates.jl 10 100 true
```

### Calendar year 2000 and hourly output check

Build the native libraries and set both environment variables as above.
Use a new results directory. The two-day warm-ups precede the timed
366-day fixed and adaptive runs. Both use the daily Moselle inputs and
write the standard grid, scalar, CSV and final state files. Allow about
2.5 GB of temporary disk space per run. Only the station CSVs are retained.
The timer includes initialization and file closure but excludes validation
and copying. Check all 96 gauges and all time stamps before reporting times.

```sh
pixi run julia -t1 --project=Wflow Wflow/benchmark/sbm_year.jl "$out/year"
```

The last run checks 24 hourly output records with adaptive internal routing.
It spreads one day's precipitation and potential evaporation evenly over
24 hours and holds temperature constant. It tests output cadence only.
Use real hourly forcing with the correct accumulation units for flood studies.

## Profile the three Moselle calibration windows

After setting the native library paths above, run from the repository root.

```sh
julia -t1 --project=Wflow Wflow/benchmark/sbm_event_stages.jl
```

Optionally append the path to V9's `land_ratio.txt` to use the original
conductivity multipliers. Without a file, every multiplier is one. The
script starts from the official restart, advances continuously to the start
of each window (days 34–51, 55–72 and 146–163), then evaluates 54 cached
daily steps at gauge 9116084. Fixed land and river substeps are 7200 and
3600 seconds. All timings are seconds. The output column covers storage,
balance and gauge extraction, with no disk writes in the timed loop.
Each repeat checks the gauge series against ordinary event replay. Compare
subsurface plus soil_storage to V9's combined subsurface/post-processing
stage. Reset is separate because the V9 stage counters exclude it.

Set `WFLOW_LAND_TIMINGS=1` on the same command to split the land stage.
The benchmark inserts timers in private copies of the land and soil functions
and checks the gauge series on every pass. The canopy column includes snow
and cache replay. The actual infiltration column includes soil storage updates.
Other includes recharge, total evaporation, temperature and timer overhead.
Use the default run for end-to-end timing, since soil timers run once per tile.

For a separate routing breakdown using the same 54 days, run

```sh
WFLOW_ROUTING_TIMINGS=1 julia -t1 --project=Wflow Wflow/benchmark/sbm_event_stages.jl "$V9/land_ratio.txt"
```

This requires the fixed-step native wave library. The slope columns measure
gathering upstream histories, the native solve, scattering results (including
scalar retries), and remaining slope work. The subsurface columns separate
the topological sweep from the diagnostics pass and the remaining work.
Timers run once per batch. Compare overall times using the default run.
For a code comparison, use the same compiler flags and multiplier file at
both revisions and check the `sbm_parallel.jl` fingerprints below.

## Independent flood windows

Use the same native libraries and Moselle DVC inputs as above. The comparison
uses 54 days at GRDC 9116084, with the same three restart dates and fixed
substeps as the stage benchmark. Run from the repository root.

```sh
julia --project=Wflow -t1,2 Wflow/benchmark/sbm_parallel.jl "$V9/land_ratio.txt"
```

The first pool has one thread, which keeps the serial vectorized routing
kernels enabled. The second pool supplies two additional workers. The script
prepares three independent models serially and warms each canopy cache.
The timed loop restores checkpoints, applies a conductivity map, runs the
three windows and extracts gauge flows. It excludes compilation, initial
spin-up, forcing preparation, disk output and neural network training. Omit
the multiplier file for unit multipliers. Do not run overlapping windows
on a shared model. Checkpoints and cache buffers must be rebuilt after
changing the initial trajectory or snow and canopy parameters.

For the historical reference, set V9 to the absolute path of the extracted
Moselle_Kernel_v9 experiment with the three Moselle files in data/input.
It has its own Julia 1.11.7 environment, GCC and AVX-512 requirements.
Run separately so timing runs do not contend for cores.

```sh
script="$PWD/Wflow/benchmark/sbm_v9_reference.jl"
(cd "$V9" && julia --project=. -t1 "$script")
```

The historical script compares Wflow 1.0.4 and Combined9. Both use the same
preloaded forcing, checkpoint reset and parameter assignment. The current
branch uses Wflow 1.1 hydrology. Cross-version times compare computational
cost, not numerical equivalence. Report thread counts with speedups.

The parallel benchmark also prints a SHA-256 digest covering the 54 daily
discharges and the dense arrays saved at the end of each window. For a
revision comparison, run the same benchmark script with each checkout's
`--project` and native libraries. Keep Julia, forcing, the parameter file
and the order of state arrays identical. Only compare digests for revisions
with the same array layout. Use `sbm_event_stages.jl` to inspect the cost of
soil and routing separately. Discharge-only replay computes the infiltration
split, moisture diagnostics and total storage on the last step of each
window. With one fixed subsurface step and recharge as the only boundary,
the serial event kernel also defers groundwater diagnostics until the final
step. Enabling water balance, additional boundaries or adaptive subsurface
stepping retains the full subsurface update. Ordinary time stepping still
computes all diagnostics on every step.

## Single-thread gauge calibration

Use the same native libraries, forcing and V9 map as in the 54-day comparison.
The gauge script runs entirely on one Julia thread. It alternates full-domain
and gauge-only replay, reports six timings per mode and verifies the daily
series for four conductivity maps. It compares the retained soil, overland,
subsurface and river state vectors plus reservoir storage after each window.
The fingerprint always covers the **full** run. Use the same map to compare it
to the fingerprint from the previous revision.

```sh
OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=Wflow -t1 Wflow/benchmark/sbm_gauges.jl "$V9/land_ratio.txt"
```

Append `100` after the map path to time 100 different multipliers over all
three windows. Their amplitudes increase from 0.804 to 1.2 times the supplied
map. The last candidate is checked against full replay outside the timer.

On Moselle the full grid has 50,063 land cells and 5,809 river reaches.
For GRDC 9116084 the upstream selection retains 17,224 cells and 1,917
reaches. It keeps the reservoir system and its downstream release cells,
including tributaries to those cells. A gauge close to the basin outlet may
need almost the full model. Report the two times separately. Only the full
run computes a complete grid of end states.

Prepare a selection once per event, then pass each new candidate as an
ordinary full-grid multiplier. Station indices refer to the original network.
Duplicate stations and overlapping upstream areas are supported.

```julia
source = Wflow.SbmEvent(model, 18; reuse_canopy = true)
sites = [2778]  # Moselle GRDC 9116084 in this grid
gauge = Wflow.prepare_gauge_event!(source, sites)
flows = zeros(18, length(sites))
Wflow.run_gauge_event!(flows, gauge, multiplier)
# After accepting parameters, recompute all cells when a full state is required.
Wflow.run_event!(flows, source, sites, multiplier)
```

Preparation also works with an empty canopy cache. Snow redistribution is
computed on the original domain before copying the necessary trajectories.
The separate setup timer uses an already primed canopy cache. The reported
replay times include checkpoint reset, multiplier selection, model steps and
gauge extraction. They exclude preparation, compilation, disk I/O, neural
network training and state refresh. Keep the source model responsible for
closing its files. Rebuild both windows after changing forcing, the initial
trajectory or other fixed inputs. For adaptive stepping, mass balance,
extra groundwater boundaries or unsupported routing, run the full event.

For the land profiler, the event_surface and event_soil_columns columns
report the fused operations. Per-process timings apply to ordinary steps,
including each window's last day, when full diagnostics are restored.
The optional wave_front symbol in the wave library advances narrow river
sections along space-time diagonals. An unavailable symbol or an unsuccessful
solve uses the existing per-level routing code.

### Example single-thread measurements

Julia 1.11.7, Intel Xeon Platinum 8573C, Linux, AVX-512 libraries as above,
three independent 18-day windows, daily forcing, V9 land ratio file. The
historical process and current process took turns after warm-up. Each
historical round was bracketed by a full and a gauge run on each side.
Times are seconds per 54-day candidate excluding compilation.

| Implementation | Sample times (s) | Median (s) |
| --- | --- | ---: |
| Wflow 1.0.4, full | 22.788, 23.564, 26.570 | 23.564 |
| Combined9, full | 3.108, 2.620, 3.085 | 3.085 |
| Updated SBM, full | 1.990, 2.488, 2.079, 2.416, 2.184, 2.010 | 2.131 |
| Updated SBM, gauge 9116084 | 0.749, 0.663, 0.675, 0.720, 0.675, 0.757 | 0.698 |

A separate six-repeat run of the gauge benchmark gave 1.740 s full and
0.574 s selected. The additional projection of all three windows took
1.025 s with a warm canopy cache. Timing varies with host load. The
historical version has different hydrology. Verify numerical equivalence
within the current version. The full-domain discharge and state fingerprint
matched revision `c12f827` for this configuration and map.

```text
9468984c94ede733e1a4d33f5cce61f6a3671148372b8e5c280f7395e3c4b294
```

The 100-map single-thread sweep took 64.456 s, including rescaling the
map and extracting the hydrographs. It used the same V9 parameter file
(SHA-256 `3ebbaa76e393c65c661a4cb250a8278c51ccf328328e4ce5f487297b085da0f7`).
The sweep measures model evaluation only. It does not train a neural network.

## Six months of daily Moselle I/O

Use the Moselle inputs and the native libraries built above. Run both revisions
on the same filesystem. The arguments are the parent directory for temporary
outputs, the number of days, repetitions, whether to measure calibration replay and
whether to add a level-1 compression trial. Allow at least 1.2 GB of free space
for 182 days. Set the fourth argument to false to skip the larger in-memory
replay caches.

```sh
julia --startup-file=no -t1 --project=Wflow Wflow/benchmark/sbm_io.jl . 182 3 true false
```

The test starts from the supplied state on 1 January 2000, with the original
Moselle conductivity map, analytical soil drainage and fixed 7200/3600/86400 s land,
river and subsurface routing steps. Daily totals use right-hand timestamps
through 1 July. Ignore the two-day warm-ups. The benchmark alternates run order
and checks every daily mean river flow at all reaches using `isequal`.

| Mode | Daily files | Final restart | Dynamic input |
| --- | --- | --- | --- |
| full | Configured grid and scalar NetCDF plus CSV | Yes | NetCDF |
| compressed | Same as full with lossless level-1 grid compression | Yes | NetCDF |
| csv_state | Original CSV including 96 gauges | Yes | NetCDF |
| memory | None | No | NetCDF |
| full_replay | None | No | Preloaded |
| gauge_replay | None | No | Preloaded for GRDC 9116084 |

The file-input modes time initialization, dynamic input (including decoding,
unit conversion and cyclic input), hydrology with flow extraction, each writer,
the final restart and file closure. They exclude compilation after warm-up,
log and configuration archiving, validation and removal of temporary files.
The host filesystem can cache reads and buffer writes. No forced disk flush
is added. `step_alloc_bytes` measures cumulative Julia allocations during the
time loop and restart write. It does not measure live memory or file size.

For repeated evaluations, replay setup and canopy priming are reported once
along with the sizes of the forcing and canopy caches. Each subsequent replay
includes restoring the initial state. The gauge run checks its hydrograph
against the full simulation. Replay also reuses canopy and snow calculations
and omits intermediate diagnostics. Gauge selection further reduces the domain.
Rebuild caches if the forcing, initial state or upstream parameters change.

For input-only timings use the same script with each checkout's project.
This rewinds the clock between trials without advancing the hydrological model.

```sh
julia -t1 --project=Wflow -e 'include("Wflow/benchmark/sbm_io.jl"); io_input_benchmark(pwd(), 182, 4)'
```

To compare the files across revisions, run the following command once per
checkout with different, empty output directories. Use this same benchmark
script with each project's Wflow package. Then run `compare_outputs.jl` on
the two directories to verify CSV bytes and every raw NetCDF variable.

```sh
julia -t1 --project=Wflow -e 'include("Wflow/benchmark/sbm_io.jl"); io_case(mkpath(abspath(only(ARGS))), :full, 182)' after
julia -t1 --project=Wflow Wflow/benchmark/compare_outputs.jl before after
```

For a fresh forward simulation that retains the configured CSV and final
restart, set the output section before creating the model.

```julia
config.output = Wflow.OutputSection(; csv = config.output.csv)
```

To evaluate calibration candidates, use the event replay API described above
and keep the source model open until the last candidate has finished. When
daily grid fields are needed, run the accepted map on the complete domain
with the original output configuration.

### Six-month example on one CPU thread

Julia 1.11.7, NCDatasets 0.14.16, Intel Xeon Platinum 8573C, Linux,
AVX-512 kernels. The three-run series retained the Moselle inputs used in
the earlier experiments. Forcing and static map MD5 identifiers were
`5ade037809f99af7bf1c0a9aff769dd6` and `c4b1e16066ae4d3b4a9f1b2c86ac7755`.
The current DVC files have different coordinate names and storage layouts.
All times use the same workspace filesystem. This host is shared, so check the individual times
as well as their median. The first three rows include initialization.

| Mode | Times (s) | Median (s) | Output (MB) |
| --- | --- | ---: | ---: |
| full | 22.32, 25.94, 25.12 | 25.12 | 1139.10 |
| csv_state | 14.88, 17.29, 15.45 | 15.45 | 11.36 |
| memory | 15.84, 17.05, 15.16 | 15.84 | 0 |
| full_replay | 7.15, 7.94, 6.92 | 7.15 | 0 |
| gauge_replay | 2.46, 2.69, 2.33 | 2.46 | 0 |

The replay example used 292 MB of forcing and 1829 MB of canopy/snow cache
(decimal units, excluding the model and additional gauge buffers). A single
setup took 0.42 s for model initialization, 3.23 s for preloading and 18.18 s
for a first full simulation that populated the canopy cache. Projection to
the selected gauge took another 2.49 s. Timings exclude parameter mapping,
loss calculation and training.

A separate input-only comparison alternated the original reader from
`6f78261` with the buffered reader in the same Julia process. It includes
clock advance, dynamic forcing and cyclic input. The median dropped from
1.419 s (2.034, 1.556, 1.282, 1.026) to 0.564 s (0.697, 0.514, 0.614, 0.504).
Allocations dropped from 1207 MB to 50 MB over 182 steps. This measures a
warm filesystem and excludes computation and output.

In a separate validation run, level-1 compression reduced total output to
257.26 MB and took 24.51 s including file closure. File size and speed are
separate trade-offs. Against the unmodified writer, the CSV matched byte
for byte and all 45 NetCDF variables across the three files matched using
`isequal` with compression on or off. The CSV and restart in `csv_state`
also matched the corresponding files from the full run.

A separate comparison switched the original and updated reader and writer
methods in the same process in the order A B B A A B. Each switch included a
warm-up. With identical full output and the earlier inputs, original totals
were 19.32, 23.00 and 19.84 s. Updated totals were 18.23, 19.43 and 25.25 s.
The total median difference of about 2% was smaller than run-to-run variation.
Median combined input, writers and closure time went from 9.10 s to 8.06 s.
Cumulative allocations in the step loop and restart write fell from 2340 MB to
873 MB. Use the output-mode series above to estimate the effect of omitting
daily grids. Comparing wall times between separate series can be misleading.

A separate 182-day check used the inputs pinned by the repository's DVC
manifest `8b115aa3caf1de56c890d1aec6719789.dir`. One warm full run took
18.27 s and the CSV plus restart run took 12.39 s. All 5,809 daily reach
series matched between modes. The full run also matched the previous input
set for all CSV bytes and all raw NetCDF values.
