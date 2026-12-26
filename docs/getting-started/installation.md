# Installation

This page describes how to build Hydra in this repository.

Hydra uses a unified command entrypoint (`figaro`) to build both
the solvers and Hydra executables.

## Prerequisites

- Git
- CMake version 3.23 or higher
- Fortran compiler (GNU or Intel toolchain)
- Python 3
- conda
- OpenMP and MPI for parallel execution (optional)
- C and C++ compilers for building solver dependencies (optional)

## Clone

```bash
git clone --recurse-submodules https://github.com/open-hydra/hydra.git
cd hydra
```

## Environment bootstrap

Run the project bootstrap script once in your shell:

```bash
source ./bootstrap.sh
```

This runs the sanity checks, requirements installation, and sets up the environment for the current shell session. If it completes successfully, you can proceed to the next step.

## Build a Hydra executable

Example for the coupled executable `hydra-MF`:

```bash
figaro build hydra-MF --compilers=gnu --use-openmp
```

For the multiphase executable `hydra-MI2` (MOSE + ICE + IGLOO), OpenMP only:

```bash
figaro build hydra-MI2 --compilers=intel --use-openmp
```

ICE is a private repository, cloned over SSH: this build needs access to it.

!!! note
    Build options are forwarded to the underlying CMake/install scripts.
    Use `figaro` with no arguments to print the command help.

## Components and their releases

The solvers (MOSE, FUSS, ARES, ICE, IGLOO, GROOT), ATLAS and the libraries ORION, OSLO and FLINT are not part of the
clone: each lives in its own repository, and hydra requires a range of its releases (`cmake/Releases.cmake`). A range
`1.1` accepts 1.1.0 and every later 1.x, not 2.0.0; a range `0.2` accepts 0.2.x only. The build checks each component
it needs out in its folder (`src/lib/<NAME>`, `utils/ATLAS`, `lib/<NAME>`): the first build of a clone takes the
newest release in each range on its remote and records it in `deps.lock` (local, not tracked); the next builds take the
release recorded there, without the network, until `--update` selects the newest again. FiNeR is the
one submodule.

```bash
figaro deps                     # every component but ICE at its release of deps.lock
figaro deps --update MOSE       # MOSE at the newest release in its range, written to deps.lock
figaro build hydra-MF --update-deps   # the same for every component of the build
```

A component folder is used as it is when it is at the release; at another release it is moved, unless it is on a
branch or has changes: the configure then stops. To build a checkout of your own (a branch under development), give
it to the configure: `-DFETCHCONTENT_SOURCE_DIR_<NAME>=<folder>`, e.g. `-DFETCHCONTENT_SOURCE_DIR_MOSE=src/lib/MOSE`.

hydra-MF's coupled ablating wall (FUSS boundary `307`, `[HYDRA-Ablation]`) and the boundary tables hydra-MF and
hydra-AF read from FUSS are in no release of FUSS or MOSE yet: the ranges of `cmake/Releases.cmake` select FUSS 1.2.0
and MOSE 1.2.0, which lack them, and the configure cannot select a branch by name. Build those two executables against
checkouts of FUSS's branch `worktree-porous-pyrolysis` and MOSE's branch `feat/coupled-ablating-wall`, in the folders
the releases would take (the coupled wall's tests, `test/coupled-307*`, read FUSS's tables in `src/lib/FUSS`):

```bash
git clone -b worktree-porous-pyrolysis https://github.com/open-hydra/FUSS.git src/lib/FUSS
git clone -b feat/coupled-ablating-wall https://github.com/open-hydra/MOSE.git src/lib/MOSE
git submodule update --init src/lib/MORPH lib/third_party/FiNeR   # MORPH (FUSS's mesh motion) and FiNeR
bash scripts/utils/finer_deps.sh                                   # FiNeR's five libraries (figaro build runs it)
OPTS="-DCMAKE_BUILD_TYPE=Release -DUSE_OPENMP=ON -DUSE_TECIO=OFF -DUSE_SUNDIALS=OFF -DUSE_CANTERA=OFF"
cmake -S . -B build/MF -DEXE_NAME=MF $OPTS -DUSE_MPI=OFF \
      -DFETCHCONTENT_SOURCE_DIR_FUSS=src/lib/FUSS -DFETCHCONTENT_SOURCE_DIR_MOSE=src/lib/MOSE
cmake --build build/MF                                             # bin/hydra_MF
cmake -S . -B build/AF -DEXE_NAME=AF $OPTS -DUSE_MPI=OFF -DFETCHCONTENT_SOURCE_DIR_FUSS=src/lib/FUSS
cmake --build build/AF                                             # bin/hydra_AF
cmake -S . -B build/MF-mpi -DEXE_NAME=MF $OPTS -DUSE_MPI=ON -DHYDRA_EXE_SUFFIX=-mpi \
      -DFETCHCONTENT_SOURCE_DIR_FUSS=src/lib/FUSS -DFETCHCONTENT_SOURCE_DIR_MOSE=src/lib/MOSE
cmake --build build/MF-mpi                                         # bin/hydra_MF-mpi, for test/mf-mpi
```

Give every option of `OPTS` and `USE_MPI`, as `figaro build` does: hydra declares only `USE_OPENMP` and the build
type, and an option left out takes the default of the component that declares it (OSLO's `USE_MPI` is `ON`). The
compilers are CMake's own choice (`FC`, `CC`, `CXX`); the MPI build finds MPI through CMake's FindMPI, from the
compiler wrapper on `PATH`. Where that wrapper hands the modules of another compiler (Intel MPI with gfortran: the
build stops reading Intel's `mpi.mod`), skip it and name the parts: `-DMPI_SKIP_COMPILER_WRAPPER=TRUE`,
`"-DMPI_Fortran_LIB_NAMES=mpifort;mpi"`, `-DMPI_mpifort_LIBRARY=<path>`, `-DMPI_mpi_LIBRARY=<path>`,
`-DMPI_Fortran_MODULE_DIR=<the MPI's gfortran module folder>` and, to run the executable without the MPI's environment
script, `"-DCMAKE_BUILD_RPATH=<its library folders>"`. A folder that already holds a release: check the branch out
there instead of cloning. The configure of another executable then stops at a folder on a branch (above) unless it is
given the same option. ATLAS writes the `307` faces' records from its branch `feat/fuss-ablating-walls`.

## Build an individual solver (optional)

You can also build solver repositories directly from Hydra:

```bash
figaro build MOSE --use-openmp
figaro build FUSS --use-mpi
```

## Next step

Proceed to [Quick Start](quick-start.md) to run a first Hydra case.
