# Kynema-SGF: TUM branch for SuperMUC-NG

This branch is Kynema-SGF (formerly AMR-Wind) with the actuator-disk (ADM),
FLLC, OpenFAST-coupling and restart fixes developed at TUM, built and tested on
LRZ SuperMUC-NG Phase 1 (Skylake CPU) and Phase 2 (Intel Data Center GPU Max 1550).

It is upstream [kynema/kynema-sgf](https://github.com/kynema/kynema-sgf)
`v4.2.0` + 14 upstream commits (main at `733cea20`, 2026-10-06) with the
changes below on top. Several of them were later fixed the same way upstream, as noted in the table. Every change is a separate commit, so
`git log 733cea20..HEAD` shows each one with its rationale.

Coupled turbine solver: OpenFAST **v5.0.0** (tag `v5.0.0`, commit `2895884d`), unmodified.

This source was used for all ALM and ADM simulations of the paper
*Actuator disk LES recommendations for fatigue loads of wind turbines in
complex wake conditions* (WAKES conference paper), tag
`adm-les-fatigue-wakes-v1.0`.

## Changes against upstream

| Area | Change | Default / input |
|---|---|---|
| ADM (`TurbineFastDisk`) | PR #2053 (incl. #2052): device copy of the disk data (GPU fix for issue #1977), radial spacing, tower/hub multiplicity | always |
| ADM | FLLC allowed with `TurbineFastDisk` (safeguard from #1567 removed, discussion #1981) | always |
| ADM | Tangential force correction: the tangential part of each blade-node force is rotated to the receiving cell's azimuthal direction before deposition | `Actuator.<T>.tangential_correction`, **on** for disk turbines, off for line turbines |
| ADM | Radial force correction: the radial in-plane part is moved to the cell's radial direction (needed with blade prebend) | `Actuator.<T>.radial_correction`, **on** for disk turbines, off for line turbines |
| ADM | Projection kernel skips blade nodes outside the radial support before evaluating the expensive terms. Output bit-identical; ADM 8 m case on 4 CPU ranks 4.46 → 1.78 s/step (Pre+Solve) | always |
| FLLC | `expm1` in the induced-velocity kernels (precision, upstream issue #2064; upstream later did the same in PR #2113) | always |
| FLLC | OpenFAST blade velocity slice skips the hub node (OpenFAST lists the hub first), so each FLLC correction lands on its own node. Same fix as upstream PR #2108 | always |
| FLLC | Abort with a clear message when `num_points_blade` differs from the AeroDyn blade nodes | always |
| FLLC | FLLC state, fluid velocity buffer and blade forces written to checkpoints, so restarts continue exactly like an uninterrupted run (issue #2065; upstream later added its own version in PR #2115) | always |
| OpenFAST coupling | Sub-step count guarded against `dt_cfd/dt_ext` rounding | always |
| OpenFAST coupling | `FAST_End` called for every turbine on shutdown, so OpenFAST closes its output files | always |
| Time stepping | Stop ahead of `time.max_wall_time` with a restartable checkpoint (CFD and OpenFAST), for batch-job time limits | `time.max_wall_time` (h), `time.max_wall_time_safety` (default 1.5) |
| Inflow | Constant factor on the velocity read from boundary-plane files (as in AMR-Wind PR #1808) | `ABL.inflow_scaling_factor` / `BoundaryPlane.inflow_scaling_factor`, default 1 |
| Unit tests | ADM correction tests; duplicate anonymous-namespace helpers renamed (SYCL kernel-name collisions made 17 tests fail on PVC) | – |

With `tangential_correction = false` and `radial_correction = false` the ADM
reproduces upstream behaviour. The init log prints
`ADM tangential correction = ..., radial correction = ...`.

## Solver tolerances

Input parameters, not code changes. Since AMR-Wind PR #1506 the MLMG default
`bottom_atol` is ~2.2e-12. With it, and an rtol tighter than ~1e-9, the MAC
projection on multi-level meshes stalls near 1e-10 relative and silently hits
its iteration cap every step. `-1` restores the pre-2025 behaviour:

```
mac_proj.bottom_atol   = -1
nodal_proj.bottom_atol = -1
diffusion.bottom_atol  = -1
```

The runs of that paper use `mg_rtol = 1e-7`, `mg_atol = 1e-9` for `mac_proj`,
`nodal_proj` and `diffusion`; the G1 wind-tunnel runs additionally set the
`bottom_atol = -1` lines above and `ABL.inflow_scaling_factor = 0.981`.

## Build on SuperMUC-NG

Both builds are double precision. Do not mix systems: the Phase 1 build does
not start on Phase 2 nodes (`GLIBC_2.3x not found`).

```bash
git clone --recursive -b <branch> <this repo> kynema-sgf
git clone -b v5.0.0 https://github.com/OpenFAST/openfast.git
```

### Phase 1 (Skylake CPU, `micro`/`general`/`test`, from login01..03)

GCC rather than icpx: the icpx 2025.2 CPU build fails 4 particle-container unit tests.

```bash
module sw stack/26.0.0
module load gcc/14.3.0 intel-mpi/2021.16.2 cmake/4.3.3 ninja/1.13.2 \
            netcdf-c/4.9.3-gcc14-impi openblas/0.3.33-gcc14
export CC=gcc CXX=g++ FC=gfortran I_MPI_CC=gcc I_MPI_CXX=g++ I_MPI_F90=gfortran I_MPI_FC=gfortran
FLAGS="-march=skylake-avx512 -mtune=skylake-avx512"

# OpenFAST v5.0.0: double, OpenMP, shared
cmake -S openfast -B openfast/build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_Fortran_FLAGS_RELEASE="-O2 $FLAGS" \
  -DOPENMP=ON -DDOUBLE_PRECISION=ON -DBUILD_SHARED_LIBS=ON \
  -DBUILD_OPENFAST_CPP_API=OFF -DBUILD_TESTING=OFF -DBLA_VENDOR=OpenBLAS \
  -DCMAKE_INSTALL_PREFIX=$PWD/openfast/install
cmake --build openfast/build && cmake --install openfast/build
OF=$PWD/openfast/install

# Kynema-SGF: pure MPI, NetCDF, OpenFAST 5.0
export LDFLAGS="-Wl,-rpath,$OF/lib"
cmake -S kynema-sgf -B kynema-sgf/build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DMPI_C_COMPILER=mpicc -DMPI_CXX_COMPILER=mpicxx \
  -DCMAKE_C_FLAGS="$FLAGS" -DCMAKE_CXX_FLAGS="$FLAGS" \
  -DKYNEMA_SGF_ENABLE_MPI=ON -DKYNEMA_SGF_ENABLE_OPENMP=OFF \
  -DKYNEMA_SGF_ENABLE_NETCDF=ON -DNETCDF_DIR=$(nc-config --prefix) \
  -DKYNEMA_SGF_ENABLE_OPENFAST=ON -DKYNEMA_SGF_OPENFAST_VERSION=5.0 \
  -DOpenFAST_DIR=$OF/lib/cmake/OpenFAST \
  -DKYNEMA_SGF_ENABLE_UNIT_TESTS=ON -DKYNEMA_SGF_PRECISION=DOUBLE
cmake --build kynema-sgf/build
```

Run with 48 MPI ranks per node, `OMP_NUM_THREADS=1`.

### Phase 2 (Intel GPU Max 1550, from login22/23)

```bash
module sw stack/26.0.0
module load intel-toolkit/2025.2.0 cmake/4.3.3 ninja/1.13.2 netcdf-c/4.9.3-intel25-impi
export CC=icx CXX=icpx FC=ifx

cmake -S openfast -B openfast/build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DOPENMP=ON -DDOUBLE_PRECISION=ON -DBUILD_SHARED_LIBS=ON \
  -DBUILD_OPENFAST_CPP_API=OFF -DBUILD_TESTING=OFF -DBLA_VENDOR=Intel10_64lp \
  -DCMAKE_INSTALL_PREFIX=$PWD/openfast/install
cmake --build openfast/build && cmake --install openfast/build
OF=$PWD/openfast/install

export LDFLAGS="-Wl,-rpath,$OF/lib"
cmake -S kynema-sgf -B kynema-sgf/build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DMPI_C_COMPILER=mpiicx -DMPI_CXX_COMPILER=mpiicpx \
  -DKYNEMA_SGF_ENABLE_SYCL=ON -DAMReX_SYCL_AOT=ON -DAMReX_INTEL_ARCH=pvc \
  -DKYNEMA_SGF_ENABLE_MPI=ON \
  -DKYNEMA_SGF_ENABLE_NETCDF=ON -DNETCDF_DIR=$(nc-config --prefix) \
  -DKYNEMA_SGF_ENABLE_OPENFAST=ON -DKYNEMA_SGF_OPENFAST_VERSION=5.0 \
  -DOpenFAST_DIR=$OF/lib/cmake/OpenFAST \
  -DKYNEMA_SGF_ENABLE_UNIT_TESTS=ON -DKYNEMA_SGF_PRECISION=DOUBLE
cmake --build kynema-sgf/build      # SYCL AOT compile is slow
```

Run one MPI rank per GPU tile (8 per node) and, for more than one tile,
`export I_MPI_OFFLOAD_IPC=0` plus `amrex.use_gpu_aware_mpi=0` on the command
line (Intel MPI GPU-IPC crashes otherwise). Rough capacity: ~55 M cells per
tile before running out of memory; a tile saturates above ~30 M cells.

## Validation (2026-11-10)

Run on this source before `inflow_scaling_factor` was added (2026-11-12); that change only acts when the factor is set.

| | Phase 1 CPU (GCC) | Phase 2 GPU (SYCL) |
|---|---|---|
| unit tests | 379 passed, 0 failed, 7 skipped | 380 passed, 0 failed, 6 skipped |
| ADM case (2 levels, synthetic turbulence, FLLC, OpenFAST), 20 steps | 1.71 s/step, 1 node | 0.38 s/step, 8 tiles |
| ALM case (4 levels, ~40 M cells, OpenFAST), 20 steps | 1.25 s/step, 16 nodes | 1.40 s/step, 8 tiles |

Skipped tests are the OpenFAST unit tests disabled upstream (and the GPU-only
test on CPU). CPU and GPU give identical OpenFAST rotor outputs (power, thrust,
Cp, Ct, tower base moment) to all printed digits; max relative deviation over
all channels ≤ 2e-5.

Submodules as pinned in this branch: AMReX `26.10-31-g6c37da5d0`,
AMReX-Hydro `a153304a`.
