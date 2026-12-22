# V4 FSCK radiation in FDS

The FSCK path contains the V4 database reader, quadrature, interpolation, and
stretching routines in `Source/fsck.f90`. Select 2, 4, 8, 16, or 32 spectral
transport equations independently of the angular discretization. RADCAL remains
the default. Select `FSCK_BACKEND='TABLE'` (default) or `'NN'`. Both use the
same domain-average reference temperature and spectral transport equations.

## Build

TABLE support is compiled by default with CMake and the legacy makefile.
Rebuild FDS to replace older executables that disabled FSCK. From the FDS root:

```sh
cmake -S . -B /tmp/fds-fsck-build \
  -DUSE_HYPRE=OFF -DUSE_SUNDIALS=OFF -DUSE_OPENMP=OFF
cmake --build /tmp/fds-fsck-build -j 6
```

MPI and a Fortran compiler are required. The disabled libraries above are local
build choices, not FSCK requirements. Each MPI process loads its own database
region. Interpolation scratch variables are local to each call.

No separate Fortran source directory or `FSCK_SOURCE_DIR` option is required.
The binary V4 database remains an external runtime input selected by `FSCK_PATH`.
The ported SRCS routines retain their original copyright and license notices
in `Source/fsck.f90`.

## Input

```fortran
&RADI FSCK_MODEL=.TRUE., FSCK_NQUAD=16,
      FSCK_PATH='/Volumes/home/cnp10/CODES/radiationDatabase/FSKTableV4',
      FSCK_PRESSURE_LIMITS=1.,2.,
      FSCK_GAS_MAX=0.25,0.25,0.1,
      FSCK_SOOT_MAX=1.E-5 /
```

The reference temperature is the gas-volume-weighted domain average,
`sum(Tgas*Vgas)/sum(Vgas)`, reduced across all meshes and MPI ranks. Solid and
ghost cells are excluded, and cut cells use their gas-volume fraction. It is
updated before initial radiation iterations and before each time step's
radiation iterations; all meshes share that value. Averages below 300 K use
300 K, the lower limit of the V4 table. `FSCK_TREF` is no longer an input setting.
FSCK refreshes intensities on every radiation call because the reference can
change, overriding radiation time-step skipping. `FSCK_PRESSURE_LIMITS` is in **bar**.
The three gas limits are CO2, H2O, and CO mole fractions, in that order; the soot
limit is volume fraction. These defaults load a composition prefix and the
bracketing pressures once at startup. Reduce the limits to save memory, but
ensure they cover the full simulation. Missing or unreadable database files produce an FSCK error naming the file.
Keep the root path under 150 characters, the length of the input path field.

The adapter rejects states outside the requested pressure/composition bounds,
and temperatures above 3000 K. Temperatures below 300 K use the 300 K optical
properties, following the V4 wrapper's lower gas-temperature limit. Planck
emission still uses the actual FDS temperature. It does not extrapolate above
80 bar. Hydrocarbon absorption is not included in this CO2/H2O/CO/soot database.

This initial implementation supports gas/soot, solid walls, open boundaries,
and mesh interfaces. Particle classes are rejected. FSCK cannot be combined
with WSGG, wavelength bands, prescribed KAPPA0, or OPTICALLY_THIN. The empirical
RTE source correction is disabled so database emission is retained.

## Numerical convention

The backend uses `quadgen2(.false.,...,2)` on both the 32-point database grid
and the requested solver grid. It computes the original V4 stretching factor
on the database grid before `k_interp`/`a_interp` map to 8 or 16 points; selecting
alternate entries from the 32-point result would be incorrect.

`FSCK_PROPERTIES` accepts `[P_Pa,xCO2,xH2O,xCO,fv,Tgas_K]` and returns absorption
in m^-1 and emission fractions `w*a`. FDS stores the quadrature weight in each
spectral intensity, so absorption is `sum(k*UIID)` and emission is
`sum(w*a*k)*4*sigma*Tgas**4`. No second quadrature weight is applied to absorption.
The original wrapper's k floor of 1e-9 cm^-1 is applied before converting to m^-1.
No extra normalization of the original stretching factors is introduced.

Wall/open-source fractions use the adjacent gas spectrum at the common
reference temperature and at the source temperature, followed by the original
`afun` and `a_interp`. Gas spectra are evaluated once per cell per radiation
call; boundary evaluations currently repeat for each quadrature equation.

## Checks

`check_properties.f90` compares the adapter with the ported V4 API at an
off-grid state and verifies units, positive normalized quadrature weights,
boundary/gas stretching agreement at equal source temperature, and range errors.
After the CMake build:

```sh
mkdir -p /tmp/fsck-properties
cd /tmp/fsck-properties
gfortran -cpp -fcheck=all \
  /Volumes/home/cnp10/firemodels/fds/Source/fsck.f90 \
  /Volumes/home/cnp10/firemodels/fds/Utilities/FSCK/check_properties.f90 \
  -o check_properties
for n in 8 16 32; do
  ./check_properties /Volumes/home/cnp10/CODES/radiationDatabase/FSKTableV4 "$n"
done
```

Copy `fsck_smoke.fds` to a scratch directory and run the built FDS executable
there. Change `FSCK_NQUAD` for the other quadrature counts. The supplied case
is an isothermal gas box, so the radiation loss should approach zero.

Validated locally with GNU Fortran 15.2/Open MPI: full builds with and without
ONNX support; original-V4 agreement at 8/16/32 points; FDS isothermal
smoke runs at all three counts; a hot-wall/open-boundary run; a two-mesh, single-rank run; and a default
RADCAL smoke run. These checks establish implementation behavior, not general
validation of FSCK for nonuniform fire simulations. OpenMP execution and
multiple MPI ranks have not been validated.

The self-contained port was also compared against the pre-port executable:
TABLE and both supplied NN models produced byte-identical property CSVs at
8, 16, and 32 points (three gas temperatures plus wall stretching). The TABLE
property checks passed with GNU runtime bounds checks enabled. A fresh full
build without either external V4 sources or ONNX completed the short TABLE
FDS smoke case. Missing database paths return a controlled FSCK input error.

## FSCK neural network

FSCK follows the `radcal_NN` build pattern: `ONNXRUNTIME_HOME` enables
`WITH_ONNX_RUNTIME`, and the three supplied models are embedded in the executable.
The build generates `fsck_embedded_models.h` in the build directory from
`Utilities/NN_Models/fsck/fsck_model_v1.onnx`, `fsck_model_v2.onnx`, `fsck_model_v3.onnx`, and `fsck_model_v4.onnx`.
Changing any model file regenerates the header and relinks the executable.
Python 3 and a C++17 compiler are required for ONNX builds.

For the usual Linux Intel build, use your installed SDK and rebuild cleanly:

```sh
export ONNXRUNTIME_HOME=/path/to/onnxruntime-linux-x64-1.20.1
cd Build/impi_intel_linux
./make_fds.sh --clean-fds
```

The same option works for Linux/macOS makefile targets, including debug and
OpenMP variants. Clean the FDS objects when enabling/disabling ONNX or changing
the SDK, because make does not track compiler flag changes. ONNX Runtime remains
a shared-library dependency; its SDK library directory is added to the runtime
search path. TABLE-only builds do not need the SDK or model embedding.

For CMake, set `ONNXRUNTIME_HOME` in the environment or pass it explicitly.
The earlier `FSCK_ONNXRUNTIME_ROOT` option remains a compatibility alias:


```sh
cmake -S . -B /tmp/fds-fsck-build \
  -DONNXRUNTIME_HOME=/Volumes/home/cnp10/CODES/OF7/FSCK_NN/test/vendor/onnxruntime-osx-arm64-1.20.1 \
  -DUSE_HYPRE=OFF -DUSE_SUNDIALS=OFF -DUSE_OPENMP=OFF
cmake --build /tmp/fds-fsck-build -j 6
```

The additional C++ bridge `Source/fsck_onnx.cpp` opens the selected embedded model (or an explicit file) once per
MPI process, validates float32 [batch,7] -> [batch,32] tensors, and discovers the
tensor names from the model. Inference uses one CPU thread per session. The
quadrature/interpolation/stretching routines are built into `Source/fsck.f90`;
**NN mode does not load or query the spectral database**.

For an NN radiation run:

```fortran
&RADI FSCK_MODEL=.TRUE., FSCK_BACKEND='NN', FSCK_NQUAD=32,
      FSCK_NN_MODEL_NAME='fsck/fsck_model_v1',
      FSCK_NN_PRESSURE_UNIT='BAR',
      FSCK_PRESSURE_LIMITS=0.7,2.,
      FSCK_GAS_MAX=0.25,0.25,0.1, FSCK_SOOT_MAX=1.E-5 /
```

Available embedded names are `fsck/fsck_model_v1` (default),
`fsck/fsck_model_v2`, `fsck/fsck_model_v3`, and `fsck/fsck_model_v4`. These runs need no `.onnx` files at runtime. To load a
replacement model without rebuilding, set `FSCK_NN_MODEL_FILE='/path/model.onnx'`;
a nonempty file setting overrides the embedded name. Existing file-based
namelists continue to work.

For the single-pressure NN1, NN2, NN3, and NN4 models, set `FSCK_NN_FIXED_PRESSURE=1.` in `&RADI`.
This supplies 1 bar to every NN gas/reference/source-temperature evaluation,
including wall emission fractions, while retaining the actual flow pressure.
The override is always specified in **bar**; `FSCK_NN_PRESSURE_UNIT` subsequently
converts it to the model's input units. Zero (the default) uses actual pressure.
The physical state still must satisfy `FSCK_PRESSURE_LIMITS`.

The burner NN1/NN2/NN3/NN4 Q8/Q32 inputs enable this constant-pressure approximation.
TABLE supports actual or fixed pressure. The current four NNs have near-zero
training pressure variance, which
causes extreme extrapolation at the burner's approximately 1.013 bar pressure;
fixing its input avoids that extrapolation, but does not validate its accuracy
over composition and temperature. Rebuild and start fresh runs to compare this
configuration with previous results; do not continue the old NN1 solution.

For a direct comparison, use the same physical case and change only
`FSCK_BACKEND='TABLE'`, adding `FSCK_PATH` as shown above. Give the two runs
different CHIDs or separate output directories. The standalone NN example is
`fsck_nn_smoke.fds`. The pressure/composition limits remain runtime guards in
NN mode; they do not certify the model's training coverage.

This adapter specifically expects the supplied v1 contract: seven raw inputs
`[P,xCO2,xH2O,xCO,fv,Tgas,Tplanck]`, with output `ln(kappa in cm^-1)`. Its embedded
preprocessing is not repeated outside the graph. FDS exponentiates predictions,
computes distributions at reference and source temperatures, and applies the
same `afun`, `k_interp`, and `a_interp` as TABLE mode. The final common k floor
and conversion to m^-1 are unchanged. NN1 uses equal-weight PAVA on kappa
(after exponentiation, before quadrature interpolation), using the routine in
`Utilities/NN_Models/fsck/pava.f90` ported into `Source/fsck.f90`. It projects onto
the nearest nondecreasing sequence in the least-squares sense. This is not a
projection in log-kappa and does not use quadrature weights. Each batch column
is corrected independently. Scalar, gas/boundary batch, and diagnostic paths
use the same correction. Raw diagnostic columns remain before correction.

The NN2, NN3, and NN4 ONNX graphs use Softplus increments and CumSum to enforce
monotonic log-kappa natively. The legacy running-maximum safeguard remains for
these models; it leaves already monotone output unchanged. PAVA applies to the
embedded identifier `fsck/fsck_model_v1` or external basename `fsck_model_v1.onnx`. Other filenames use the legacy safeguard, even if the
embedded-name namelist still has its default value. Model selection follows
the actual session, including each independent comparison session.

Pressure units remain a training-provenance question: V4Table.C uses bar,
whereas the JSON metadata labels pressure atm. `FSCK_NN_PRESSURE_UNIT='BAR'`
(default) feeds P/100000, matching numerical V4 pressure-folder values;
`'ATM'` feeds P/101325. Confirm the training convention before interpreting
comparisons away from pressure input 1. The graph's pressure normalization std
is approximately 0.00031623, unlike the JSON's recorded ~1e-10. The graph is
used as exported. Fixed-pressure training does not establish pressure
generalization; the comparisons below use pressure input 1 (1 bar).

## Reproduce the property comparison

```sh
cmake --build /tmp/fds-fsck-build --target fsck_compare -j 6
python3 Utilities/FSCK/compare_backends.py \
  --executable /tmp/fds-fsck-build/fsck_compare \
  --database /Volumes/home/cnp10/CODES/radiationDatabase/FSKTableV4 \
  --model Utilities/NN_Models/fsck/fsck_model_v1.onnx \
  --output Utilities/FSCK/results/fsck_model_v1
```

The comparison executable does not start MPI. It emits matching TABLE and NN
CSVs with k, quadrature weights, gas emission fractions, and wall fractions for
8/16/32 points. The Python driver records mean/max relative k errors and
relative errors of integrated emission in `summary.json`. It tests three gas
temperatures (950, 1450, 1100 K), Tref=1100 K, Twall=1200 K, xCO2=0.015,
xH2O=0.035, xCO=0.005, fv=5e-8, and pressure=1 bar. These property tests use a
prescribed reference to compare identical inputs; FDS runs calculate the
reference from the domain.

Initial mean absolute relative k errors were 5.40%, 5.61%, and 5.79% for 8, 16,
and 32 points; maximum pointwise error was 18.85%. This is a small smoke
comparison, not validation over the training domain or a fire simulation.

NN verification also included an independent ONNX reference evaluator check of
all 32 outputs at the three property states, an 8-point isothermal FDS run,
16/32-point hot-wall/open-boundary FDS runs, and a paired 32-point TABLE run.
The latter center-cell radiation-loss values at t=0.02 s were 0.99705 kW/m3
(TABLE) and 1.02086 kW/m3 (NN), a 2.39% difference. Inputs and sampled output
are retained under `results/fsck_model_v1/radiation_smoke`. These two-step
single-rank runs are smoke tests, not converged radiation benchmarks.

## Compare NN1 and NN2 during a TABLE simulation

Enable diagnostic inference in the same `&RADI` block as the table model:

```fortran
&RADI FSCK_MODEL=.TRUE., FSCK_BACKEND='TABLE', FSCK_NQUAD=32,
      FSCK_PATH='/Volumes/home/cnp10/CODES/radiationDatabase/FSKTableV4',
      FSCK_COMPARE_NN=.TRUE., FSCK_COMPARE_FIXED_PRESSURES=1.,1.,
      FSCK_COMPARE_MODEL_NAMES(1)='fsck/fsck_model_v1',
      FSCK_COMPARE_MODEL_NAMES(2)='fsck/fsck_model_v2',
      FSCK_NN_PRESSURE_UNIT='BAR',
      FSCK_COMPARE_INTERVAL=0.5, FSCK_COMPARE_STRIDE=1000 /
```

The flag defaults to false. The two embedded names shown above are the default
comparison models. Optional `FSCK_COMPARE_MODEL_FILES(1:2)` override the
corresponding names individually, allowing embedded and file models to be mixed.
Both comparison models are loaded once per MPI
process when enabled. Their composition and temperatures use the same cell state and reference as
the table. `FSCK_COMPARE_FIXED_PRESSURES(1:2)` optionally override the pressure
for each comparison model in bar (zero means actual pressure). The burner case
and comparison smoke input use `1.,1.`: both current NN1 and NN2 receive 1 bar. The primary-backend override does not affect these comparison models.
The 300 K lookup limit is the same as for the selected NN backend. Diagnostics run
immediately after obtaining the table spectrum. The table kappa and emission
arrays remain the ones used by the radiation solver. No NN source terms feed
back into the solution. This mode requires the ONNX-enabled build and rejects
`FSCK_BACKEND='NN'` or disabled FSCK.

`FSCK_COMPARE_INTERVAL` is a minimum time between diagnostic sweeps (seconds,
default 0: every radiation time). `FSCK_COMPARE_STRIDE` selects every Nth gas
cell evaluation across local meshes (default 1: all cells). Sampling starts at
the first gas cell on each rank and only records radiation iteration 1, avoiding
repeated samples from iterative sweeps at the same time. These settings affect
only diagnostic inference/output, not radiation calculations. The 96-mesh
burner example uses interval 0.5 and stride 1000 to reduce output volume.

Each process writes `CHID_fsck_compare_rank<RANK>.csv` and a `.csv.meta` sidecar
with the two selected model names or filenames, pressure unit, fixed pressures, quadrature count, and sampling
settings. The CSV contains:

- Candidate sample counter, time, mesh, cell I/J/K, radiation iteration, q, g, w.
- Cell pressure in Pa and `P_NN` (actual pressure converted to NN units); CO2/H2O/CO mole fractions,
  soot volume fraction, physical/lookup gas temperatures, and reference temperature.
- Table, NN1, and NN2 kappa in m^-1 on the **same solver quadrature grid**.
- NN1/NN2 kappa before monotonicity repair (`*_raw_*` columns), after exponentiation,
  quadrature interpolation, the common kappa floor, and unit conversion.
- Appended `P_NN1` and `P_NN2`: effective pressure inputs for each model, before float32 casting.
- Absolute relative errors for repaired and unrepaired predictions, using
  `abs(kNN-kTable)/max(abs(kTable),1e-7 m^-1)`.

The ordinary `k_nn1`/`k_nn2` columns use the same monotonicity repair as actual
NN radiation runs. Retaining unrepaired values makes the repair visible.
No database-grid points are discarded to produce 8/16-point comparisons.
Files are flushed after each sampled cell. Restarts append to existing CSVs
with a matching header; older CSV schemas require a new CHID/output directory.
Do not append a changed pressure configuration to an existing comparison run;
the candidate counter restarts, so use time/mesh/cell as the physical identifiers.

The burner case is
`Validation/FM_Burner/FDS_Input_Files/FSCK_Table_Compare_Q32.fds`. It retains the
original 96 meshes, 20 s duration, HYPRE pressure solver, and geometry of
`FSCK_Table_Q32.fds`. It therefore needs a production FDS build with HYPRE as well
as FSCK and ONNX support.

For a short test, copy `Utilities/FSCK/fsck_table_compare_smoke.fds` to an empty
run directory and run the ONNX-enabled FDS executable. It uses one 4x4x4 mesh,
8 quadrature points, and every-cell logging for 0.02 s. This exercises the
comparison without launching the full burner case.

`check_runtime_comparison.py RUN_ROOT` verifies the short case using three
subdirectories named `on`, `off`, and `sampled`. Use the supplied smoke input
in each; disable `FSCK_COMPARE_NN` in `off`, and set interval 0.015/stride 17 in
`sampled`. The checker compares device/HRR CSVs byte-for-byte, checks logged
relative errors and sampling, and evaluates both ONNX models independently
from logged physical inputs (cast to the model's float32 input precision).
It requires Python numpy and onnx. The single-rank test passed: 1,536 rows
with all-cell logging and 64 rows with sampling, with unchanged TABLE results.
Multi-rank runtime verification of this diagnostic is still pending.

## Check embedded model selection

```sh
python3 Utilities/FSCK/check_embedded_models.py /tmp/fds-fsck-build/fsck_compare
```

This compares embedded and file-loaded NN1/NN2 spectra at 8/16/32 points from an
empty working directory, and checks that an unknown name or missing explicit
file fails instead of silently selecting another model.

Verified locally with GNU Fortran and ONNX Runtime 1.20.1: full CMake builds
with and without ONNX, makefile generation/compilation of the C++ bridge,
embedded/file equality for both models at all three quadrature counts, and
FDS smoke runs for NN1, NN2, and TABLE with embedded comparisons. The diagnostic
CSV matched the previous file-loaded run byte-for-byte. Linux Intel commands
were checked with a make dry run; an Intel build and multi-rank run remain
unverified on this macOS host. The reference implementation was the local
`origin/radcal_NN` branch at `fc5699806d`.

Fixed-pressure regression checks (ONNX build):

```sh
cmake --build /tmp/fds-fsck-build --target fsck_check_fixed_pressure
for q in 8 16 32; do /tmp/fds-fsck-build/fsck_check_fixed_pressure "$q"; done
```

These check that fixed-pressure gas and wall spectra exactly match a physical
1-bar evaluation, including BAR/ATM conversion; zero restores actual-pressure
inputs and the original physical pressure range checks remain active.

## GEOM startup radiation regression

`Source/radi.f90` resets incoming cut-face irradiation (`INRAD_F`) for each
spectral band before reconstructing it from that band's intensities. Without
this reset, previous bands' incoming flux was counted again and entered the
reflected intensity. This affected FSCK TABLE and NN runs using GEOM, including
initial radiation iterations at time zero.

`fsck_cface_startup.fds` is a uniform 300 K, no-fire GEOM box (NN1, Q32).
`fsck_cface_startup_gray.fds` is the corresponding gray-gas reference. Run these
in **separate empty directories**; both use CHID `fsck_cface_startup`. A build
with HYPRE and ONNX Runtime is required for the FSCK case. Compare them with:

```sh
python3 Utilities/FSCK/check_cface_startup.py /path/to/fsck/run /path/to/gray/run
```

The original code produced 15.106 kW/m2 peak absolute geometry flux. With the
reset, it produced 0.126285 kW/m2, matching the coarse-geometry gray reference
(0.126269 kW/m2). NN1 Q8/Q16 and TABLE Q32 gave the same agreement. Gray-gas
boundary, device, and HRR outputs were unchanged. These are single-rank startup
checks; the full 96-rank burner requires a fresh rerun after rebuilding.

## Local NN gas and boundary batching

Set the maximum number of local cells per inference call in `&RADI`:

```fortran
&RADI FSCK_MODEL=.TRUE., FSCK_BACKEND='NN', FSCK_NQUAD=32,
      FSCK_NN_MODEL_NAME='fsck/fsck_model_v1', FSCK_NN_FIXED_PRESSURE=1.,
      FSCK_NN_BATCH_SIZE=128 /
```

`FSCK_NN_BATCH_SIZE` defaults to 128; valid values are 1 through 65536.
Use 1 for scalar inference (boundary spectra are still cached once per update). Both embedded models support
variable batch sizes; replacement models must support a dynamic batch dimension
when this setting exceeds 1. Each MPI process evaluates only cells in its own
current mesh. Solid cells are excluded, empty batches are skipped, and partial
batches are supported. No cells or spectra are exchanged between ranks for
inference. Changing the batch size does not average gas states or change the
quadrature count. Roundoff may differ between scalar and batched matrix kernels.

The batched path preserves pressure overrides, temperature clamps, monotonicity
repair, stretching factors, and unit conversion. It evaluates reference and gas
source distributions and supplies all quadrature points to the transport solver.
Memory for gas-state packing is bounded by the batch size and mesh size.
Boundary emission fractions for solid walls, open boundaries, and solid immersed
faces are also evaluated in local batches and cached before the quadrature loop.
Each face retains its own adjacent gas state and source temperature. Exterior
temperature ramps are evaluated at the current radiation time. The cache is local
to the radiation update and refreshed on the next call; all bands reuse it.
Cache storage is `FSCK_NQUAD * (number of wall faces + number of immersed faces)`
real values, plus one source temperature per face. Packing storage is bounded by
the batch size. TABLE boundary calculations are scalar but also cached once per
face, avoiding repeated lookups within the band loop. Live TABLE-versus-NN
diagnostic evaluations retain their scalar path.

### Batch correctness and timing benchmark

With ONNX Runtime enabled, build and run:

```sh
cmake --build BUILD_DIR --target fsck_check_batch_inference
BUILD_DIR/fsck_check_batch_inference fsck/fsck_model_v1 32
BUILD_DIR/fsck_check_batch_inference fsck/fsck_model_v2 32
```

The executable compares batch sizes 1, 8, 32, 128, 512, and 2048 on the same 2051
heterogeneous gas states (including partial batches, the 300 K clamp, and
source/reference temperature equality). It checks both absorption and emission
fractions against scalar inference, preserves input states, checks pressure
validation, and reports seconds per sweep and speedup. The maximum permitted
relative difference is 0.01%, using a denominator floor of 1e-7. Arguments are
model name or `.onnx` path, quadrature count (2/4/8/16/32), and optional BAR/ATM.
The benchmark uses a fixed 1 bar inference pressure to accommodate NN1.
For an explicit path, use the filename in `FSCK_NN_MODEL_FILE` in FDS; the
benchmark passes its first argument through the same model identifier resolver.

These timings measure gas-property evaluation, not the full radiation solver.
Benchmark on the target Intel machine and use short, otherwise identical FDS
runs to assess whole-simulation speedup. Large batches need not be faster.

The two-rank integration regression includes different mesh temperatures and
solid cells, and compares radiation-loss device histories to batch size 1:

```sh
python3 Utilities/FSCK/check_batch_runtime.py BUILD_DIR/fds --output-dir /tmp/fsck-batch-runtime
```

The output directory must be new. This runs all three models at Q8 and Q32 with
batch sizes 1, 8, 32, 128, and 512; use `--quadratures 8 16 32` to include Q16.
It requires an MPI-enabled FDS executable and `mpiexec`, but no HYPRE or database.

Local macOS/ARM64 measurements are saved in
`results/batch_inference/macos.csv`, with environment details in `macos.json`.
For Q32/BAR, batch sizes 8/32/128/512 gave NN1 speedups of
3.14/3.35/3.43/3.45 and NN2 speedups of 3.15/3.33/3.37/3.46 relative to scalar
inference. All 60 tested model/quadrature/unit/batch combinations matched scalar
kappa and emission fractions exactly on this machine. The default 128 lies near
the measured performance plateau. This is not an Intel or full-FDS speedup.
The full FDS executable compiled successfully, but the local two-rank runtime
regression could not run because sandbox socket restrictions prevented MPI
startup and the approval service was unavailable. Run the supplied integration
regression on the target machine before production use of the batched path.

## Per-process inference and lookup timers

FSCK runs write `<CHID>_fsck_cpu.csv` alongside `<CHID>_cpu.csv`, at the same
CPU-output cadence (including normal completion). The new file has one row per
MPI rank and is replaced with a cumulative snapshot on each dump:

| Column | Meaning |
| --- | --- |
| `Rank` | Zero-based MPI process index |
| `NN_call_s` | Elapsed seconds inside scalar/batched ONNX wrapper calls |
| `TABLE_lookup_s` | Elapsed seconds inside V4 `get_k` database interpolation |
| `NN_calls` | Number of ONNX calls, each batch counted as one call |
| `NN_states` | Number of input rows evaluated by ONNX, summed over calls |
| `TABLE_calls` | Number of `get_k` interpolation calls |
| `TABLE_states` | Number of states interpolated (equal to TABLE_calls) |

Timers use a high-resolution `SYSTEM_CLOCK` and measure elapsed wall time, not
processor-utilization time. Values are seconds; divide by 3600 for hours, and
average rank rows for a per-process mean. They accumulate from process startup;
restarting the executable starts new counters. Snapshots do not reset counters.
No namelist switch is needed, and non-FSCK runs do not create this extra file.

NN timing includes wrapper tensor setup, ONNX execution (including preprocessing
embedded in the model), and result copying. It excludes Fortran feature packing,
exponentiation, monotonicity repair, stretching, quadrature interpolation, model
loading, and MPI exchange. TABLE timing includes interpolation-grid selection,
weights and the in-memory database interpolation in `get_k`; it excludes initial
database loading, stretching and quadrature interpolation. It is intentionally
not a timer for the entire `FSK_V4_TABLE` routine.

Gas, reference/source and boundary calls are all included. On a TABLE comparison
run, NN1 and NN2 diagnostic calls contribute together to `NN_call_s`; ordinary
TABLE runs have zero NN time. Counts are distribution evaluations, not unique
cells: a gas property evaluation normally needs reference and source spectra,
and boundary source/reference distributions are now cached across quadrature points.
The new counters are nested within radiation work: the existing RADI time is
unchanged and still includes the full radiation calculation. Do not add the new
times to RADI. MPI gathering and CSV output occur outside these new timers.

Build the standalone counter/scope regression and run it for each backend:

```sh
cmake --build BUILD_DIR --target fsck_check_timers
BUILD_DIR/fsck_check_timers NN fsck/fsck_model_v1
BUILD_DIR/fsck_check_timers NN fsck/fsck_model_v2
BUILD_DIR/fsck_check_timers TABLE /path/to/FSKTableV4
```

The existing two-rank `check_batch_runtime.py` regression also checks that the
new timing CSV has one valid row for each rank.

### Boundary batching regression

```sh
cmake --build BUILD_DIR --target fsck_check_boundary_batches
BUILD_DIR/fsck_check_boundary_batches NN fsck/fsck_model_v1 32 BAR
BUILD_DIR/fsck_check_boundary_batches NN fsck/fsck_model_v2 32 BAR
BUILD_DIR/fsck_check_boundary_batches TABLE /path/to/FSKTableV4 32
```

The test checks batch sizes 1, 8, 32, 128, and 512 for 129 heterogeneous boundary
states and independent source temperatures, including partial batches, clamping,
equal source/reference temperatures, and invalid source-temperature rejection.
It compares all fractions against the scalar API and verifies that ONNX calls
scale with batches. It accepts quadrature counts 2/4/8/16/32 and optional BAR/ATM.
For Q32, 129 nonuniform-temperature NN1 faces required 240 calls with scalar
inference versus 4 calls at batch size 128 in the local regression (independent
of the further saving from eliminating repeats across 32 quadrature points).
The two-rank `check_batch_runtime.py` case now includes a heated wall and an open
boundary with an exterior-temperature ramp. The existing `fsck_cface_startup.fds`
case exercises immersed boundaries and requires HYPRE; compare its batch size 1
and 128 runs and use `check_cface_startup.py` against the gray reference.

## Current NN1–NN4 model set (October 28, 2026)

The former v3 model is archived as `fsck_model_v5.*`; it is not embedded.
The new v3 and v4 exports accept raw `[batch,7]` inputs and emit `[batch,32]`
ln(kappa). Their log transforms and normalization are inside the ONNX graphs.
Both use SiLU hidden layers and a Softplus/CumSum monotone output head, as
verified from the actual ONNX graphs. They use NN2's postprocessing, with no PAVA.
The JSON architecture lists a linear output but omits this monotone head.
The v3 and v4 soot preprocessing differs; no external normalization is applied.

Select `FSCK_NN_MODEL_NAME='fsck/fsck_model_v3'` or `'fsck/fsck_model_v4'`.
Use `FSCK_NN_PRESSURE_UNIT='BAR', FSCK_NN_FIXED_PRESSURE=1.` to feed the
training pressure value 1. Their metadata labels pressure atm, whereas V4 tables
use bar; this setting deliberately preserves the table's numerical pressure 1.
Rebuild to embed all four current models. Earlier NN3 results refer to the
archived model, not these new exports.

FM Burner cases `FSCK_NN3_Q8`, `FSCK_NN3_Q32`, `FSCK_NN4_Q8`, and
`FSCK_NN4_Q32` use 96 MPI processes, T_END=20 s, and default batch size 128.
They are listed in `Validation/FM_Burner/Run_NN.sh`. No jobs are submitted by
creating these files. The two diagnostic slots can also select any of v1–v4
through `FSCK_COMPARE_MODEL_NAMES` and fixed pressure values `1.,1.`.

Native validation commands:

```sh
cmake --build BUILD_DIR --target fsck_probe_models fsck_compare fsck_check_boundary_batches
python3 Utilities/FSCK/check_model_postprocessing.py BUILD_DIR/fsck_probe_models
python3 Utilities/FSCK/check_embedded_models.py BUILD_DIR/fsck_compare
BUILD_DIR/fsck_check_boundary_batches NN fsck/fsck_model_v3 32 BAR
```

The independent checker uses the ONNX reference evaluator and a min-max
isotonic-regression oracle (not a second copy of PAVA). It checks finite output,
NN2/NN3/NN4 native monotonicity, NN1 least-squares correction, and scalar/batch agreement
at Q8/Q16/Q32 and batch sizes 1/8/128/2048. Timing of `NN_call_s` still covers
only the ONNX wrapper call; PAVA is part of RADI but excluded from NN_call_s.

### Fixed TABLE pressure

To use exactly the 1 bar TABLE data, set these `&RADI` parameters:

```fortran
FSCK_TABLE_FIXED_PRESSURE=1., FSCK_PRESSURE_LIMITS=1.,1.,
```

`FSCK_TABLE_FIXED_PRESSURE` is in bar; its default `0.` uses actual pressure.
A positive value overrides pressure for all TABLE gas and boundary properties;
it must lie within `FSCK_PRESSURE_LIMITS`. Equal limits at the 1 bar grid node
load only that pressure table. Temperature and composition interpolation remain active.
The fluid pressure is unchanged. Comparison CSV `P_Pa` continues to record actual
pressure; `TABLE_FIXED_PRESSURE_BAR` in the metadata records the lookup override.
NN pressure is configured separately: NN1 and NN2 burner cases and diagnostic calls
use fixed 1 bar. Rebuild FDS and rerun cases to apply these settings to results.

`check_fixed_table_pressure.f90` checks that overridden gas and boundary properties
match actual 1 bar inputs exactly and that default pressure validation is retained.


The October 28 native checks passed for the current four models: independent
ONNX reference comparison at Q8/Q16/Q32 and batch sizes 1/8/128/2048, and identical
embedded/file spectra. New v3/v4 gas tests also exercise full 2048-cell batches
plus a tail. Boundary tests use mixed tolerances (absolute 1e-5 plus relative
1e-4 for dimensionless emission fractions), since float32 scalar/batch rounding
can be amplified by the inverse-distribution calculation. The largest observed
v3 absolute boundary-fraction difference was 1.64e-6; v4 matched exactly in the
Q8/Q32 test states. These checks do not replace full FM Burner simulations.


### Q2 and Q4 burner cases

`FSCK_NQUAD` accepts 2, 4, 8, 16, or 32. The NN still emits its native
32-point distribution; the existing quadrature generator and linear interpolation
resample kappa and stretching factors onto the requested nodes, with newly generated
weights. Low quadrature counts are an accuracy experiment, not smaller NN models.
`FSCK_NN3_Q2.fds` and `FSCK_NN3_Q4.fds` retain the Q8 case's 96 meshes,
20-second duration, fixed 1 bar inference input, and default batch size 128.
Rebuild FDS to enable the new quadrature counts before running these cases.
