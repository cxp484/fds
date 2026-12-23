# FSCK radiation in FDS

FSCK supports a direct V4 database backend and an ONNX neural-network backend.
Both use the same reference coordinate, stretching function, quadrature mapping,
and radiation transport equations. RADCAL remains the default unless
`FSCK_MODEL=.TRUE.` is selected. FSCK is a beta feature.

## Three NN variants

| Selection | Network | Runtime correction |
|---|---|---|
| `fsck/fsck_model_v1` (NN1) | Unconstrained 32-output network | None |
| `fsck/fsck_model_v2` (NN2) | Softplus/CumSum monotonic output head | None |
| `fsck/fsck_model_v3` (NN3) | Identical network and weights to NN1 | Equal-weight PAVA on physical kappa |

NN2 uses the former v3 graph, including its soot transform `log10(fv+1e-12)`.
NN1 and NN3 use `log10(fv+1e-8)`. All preprocessing is already in the ONNX
models. Each graph accepts raw `[P,xCO2,xH2O,xCO,fv,Tgas,Tplanck]` float32
inputs and returns 32 values of ln(kappa in cm^-1).

FDS exponentiates the graph output. NN1 is unconstrained by default. Set
`FSCK_NN_RUNNING_MAX=.TRUE.` on `&RADI` to replace each native kappa value
with the maximum of itself and all preceding values before AFUN and quadrature
interpolation. This applies to gas, boundary, scalar, and batched spectra.
NN2's output is monotonic by
construction. NN3 applies PAVA independently to each reference/source spectrum,
after exponentiation and before AFUN or quadrature interpolation. PAVA finds
the nearest nondecreasing physical-kappa sequence in equal-weight least squares;
it neither operates in log space nor uses quadrature weights.

NN1 and NN3 ONNX files have identical bytes. The distinction is the session's
postprocessing policy. For external files, only the exact basename
`fsck_model_v3.onnx` activates PAVA; other filenames use no correction. Embedded
names avoid ambiguity. The default model name remains NN1.

AFUN assumes monotone kappa curves. Unconstrained NN1 can produce invalid
stretching factors or emission fractions. Negative/nonfinite fractions still
trigger the existing FDS error checks; finite positive results alone do not
prove physical validity. NN1 permits controlled comparison of the raw network
with NN3's PAVA correction. Use NN2 or NN3 when monotonicity is required.

The model directory contains three ONNX files and their JSON metadata. Original
model files and training artifacts are backed up in the ignored archive
`Utilities/NN_Models/FSCK_models_before_three_variants_20261222.tar.gz`.
Old result folders refer to the previous model numbering and must be regenerated.

## Build

TABLE support is built by default. NN support requires the ONNX Runtime C/C++
SDK, a C++17 compiler, and Python 3 for generating the embedded-model header.
From the FDS root:

```sh
cmake -S . -B /tmp/fds-fsck-build \
  -DONNXRUNTIME_HOME=/path/to/onnxruntime-sdk \
  -DUSE_HYPRE=OFF -DUSE_SUNDIALS=OFF -DUSE_OPENMP=OFF
cmake --build /tmp/fds-fsck-build -j 6
```

MPI and a Fortran compiler are required. Disabling HYPRE, SUNDIALS, and OpenMP
above is a local build choice. TABLE-only builds omit `ONNXRUNTIME_HOME`.
The legacy Unix makefile also supports `ONNXRUNTIME_HOME`. Models are embedded
by `Utilities/FSCK/embed_models.py`; changes regenerate `fsck_embedded_models.h`.
Do not commit that generated header or downloaded SDK libraries.

## Radiation inputs

Example NN2 run:

```fortran
&RADI FSCK_MODEL=.TRUE., FSCK_BACKEND='NN', FSCK_NQUAD=8,
      FSCK_NN_MODEL_NAME='fsck/fsck_model_v2',
      FSCK_NN_PRESSURE_UNIT='BAR', FSCK_NN_FIXED_PRESSURE=1.,
      FSCK_PRESSURE_LIMITS=0.7,2.,
      FSCK_GAS_MAX=0.25,0.25,0.1, FSCK_SOOT_MAX=1.E-5 /
```

Change the model name to select NN1 or NN3. A nonempty `FSCK_NN_MODEL_FILE`
overrides the embedded name. NN mode does not read the database.

For direct database interpolation:

```fortran
&RADI FSCK_MODEL=.TRUE., FSCK_BACKEND='TABLE', FSCK_NQUAD=8,
      FSCK_PATH='/path/to/FSKTableV4', FSCK_PRESSURE_LIMITS=1.,2.,
      FSCK_GAS_MAX=0.25,0.25,0.1, FSCK_SOOT_MAX=1.E-5 /
```

The database is an external runtime input. Each MPI rank loads its own required
pressure/composition region; interpolation scratch is local to each call.
The ported SRCS routines retain their original license notices in `Source/fsck.f90`.

The physical FDS state has pressure in Pa. Table pressure limits and fixed-pressure
settings are in bar. `FSCK_NN_PRESSURE_UNIT='BAR'` sends P/100000 to the model;
`'ATM'` sends P/101325. Metadata labels pressure atm, but training pressure
coverage is effectively fixed at input 1. Confirm the intended convention before
using other pressures. `FSCK_NN_FIXED_PRESSURE=1.` fixes inference pressure only;
the actual gas state remains unchanged and must satisfy the pressure limits.
`FSCK_TABLE_FIXED_PRESSURE=1.` similarly fixes the TABLE lookup pressure.

The reference temperature is the gas-volume-weighted domain average, reduced
across meshes and MPI ranks. Solid and ghost cells are excluded; cut cells use
their gas-volume fraction. It is updated before initial radiation iterations and
before each time step's radiation solves, with a 300 K minimum. FSCK uses
the same per-band radiation averaging as the wide-band model when
`RADIATION_AVERAGE=.TRUE.`. This assumes the reference temperature and spectral
mapping change little over the averaging period. Kappa, a-functions, and emission
remain instantaneous; absorption uses the averaged band intensity and walls use
averaged incident fluxes. Set `RADIATION_AVERAGE=.FALSE.` for an unaveraged
comparison. The existing smoothing factor/time settings apply; averages are not
automatically reset when the reference temperature changes. Per-mesh caches
retain gas and boundary spectra during KBA sweeps.

Supported `FSCK_NQUAD` values are 2, 4, 8, 16, and 32. NN outputs remain 32-point
curves. The original `k_interp` and `a_interp` map them to the requested nodes;
the solver uses the newly generated target weights. More accurate kappa alone
does not guarantee accurate a-functions, heat fluxes, or radiative source terms.

FSCK rejects incompatible wavelength-band, WSGG, KAPPA0, and optically-thin
settings. The current implementation supports gas/soot radiation without
Lagrangian particles. Check the configured pressure, composition, soot, and
temperature bounds before a simulation.

## Batching and diagnostics

`FSCK_NN_BATCH_SIZE` defaults to 128. Scalar and batch paths use identical
model-specific postprocessing. Gas batches are local to each mesh and rank;
boundary batches include the adjacent gas state and source temperature.

FDS writes `CHID_fsck_cpu.csv` with NN call and TABLE lookup timing and counts.
`NN_call_s` measures the ONNX call; PAVA and interpolation are outside that timer.

Live comparison is available with TABLE transport:

```fortran
FSCK_COMPARE_NN=.TRUE.,
FSCK_COMPARE_MODEL_NAMES(1)='fsck/fsck_model_v1',
FSCK_COMPARE_MODEL_NAMES(2)='fsck/fsck_model_v3'
```

The two slots can select any current model. They independently evaluate kappa
without changing the TABLE transport solution. `FSCK_COMPARE_STRIDE` and
`FSCK_COMPARE_INTERVAL` control sampling. Comparison CSVs include kappa before
and after model-specific correction; raw NN1 and raw NN3 should agree at the
same state and pressure. NN3 corrected columns include PAVA.

## Verification

Check the optional NN1 running maximum against an independent NumPy calculation:

```sh
cmake --build /tmp/fds-fsck-build --target fsck_probe_models
python3 Utilities/FSCK/check_running_max.py /tmp/fds-fsck-build/fsck_probe_models
```

FSCK runtime property errors report the failing MPI rank, mesh, simulation time,
and calculation stage. Multi-rank runs abort immediately after the diagnostic
so other ranks cannot wait indefinitely for a missing KBA message. Invalid
fractions are reported even when the optional running-maximum correction is used.

Check an invalid gas state on rank 1 with:

```sh
python3 Utilities/FSCK/check_runtime_error.py /tmp/fds-fsck-build/fds \
  --output-dir /tmp/fsck-runtime-error
```

Build the property probes:

```sh
cmake --build /tmp/fds-fsck-build --target fsck_probe_models fsck_compare \
  fsck_check_boundary_batches fsck_check_batch_inference -j 6
python3 Utilities/FSCK/check_model_postprocessing.py /tmp/fds-fsck-build/fsck_probe_models
python3 Utilities/FSCK/check_embedded_models.py /tmp/fds-fsck-build/fsck_probe_models
```

The independent checker evaluates the actual graphs, verifies NN1 is unchanged,
NN2 is natively monotonic, and NN3 matches a min-max isotonic-regression oracle.
It verifies scalar/batch distribution agreement for all three models without
requiring AFUN for raw NN1. It also checks NN2/NN3 radiation fractions at every
supported quadrature count. The embedded-model checker compares named and
file-loaded distributions.

Check the FSCK radiation-averaging path with short two-mesh runs:

```sh
python3 Utilities/FSCK/check_radiation_average.py /tmp/fds-fsck-build/fds \
  --output-dir /tmp/fsck-average-nn
python3 Utilities/FSCK/check_radiation_average.py /tmp/fds-fsck-build/fds \
  --backend TABLE --database /path/to/FSKTableV4 --output-dir /tmp/fsck-average-table
```

The check compares averaging on/off, verifies that zero-memory averaging
matches the unaveraged limit, and checks a slowly varying domain-temperature
history. It verifies implementation behavior, not production radiation accuracy.

For a direct kappa-only probe, without invoking AFUN:

```sh
/tmp/fds-fsck-build/fsck_probe_models fsck/fsck_model_v1 32 128 1 DISTRIBUTION
```

The columns are `cell,q,k_native`; values are in cm^-1. Omit `DISTRIBUTION` to
probe full optical properties, which can fail for unconstrained NN1.

Runtime smoke tests cover NN2 and NN3:

```sh
python3 Utilities/FSCK/check_batch_runtime.py /tmp/fds-fsck-build/fds \
  --output-dir /tmp/fsck-batch-results
```

`fsck_multimesh_smoke.fds` covers multiple meshes on one process. The simple
TABLE/NN cases and cut-face fixtures are under this directory. They verify the
workflow and do not establish production model accuracy. Runtime outputs and
plots are generated locally and should be excluded from a source commit.
