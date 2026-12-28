<p align="center">
  <h1 align="center">Hydra</h1>
  <p align="center"><b>A highly modular CFD framework for coupled multi-physics simulations</b></p>
</p>

<p align="center">
  <a href="https://open-hydra.github.io/hydra/"><img src="https://img.shields.io/badge/docs-online-brightgreen.svg" alt="Documentation"></a>
  <img src="https://img.shields.io/badge/language-Fortran%20%7C%20C%2B%2B-734f96.svg" alt="Language: Fortran | C++">
  <a href="https://github.com/open-hydra/hydra/blob/main/LICENSE"><img src="https://img.shields.io/badge/license-GPLv3-blue.svg" alt="License: GPLv3"></a>
  <img src="https://img.shields.io/badge/build-CMake-064F8C.svg" alt="Build: CMake">
  <img src="https://img.shields.io/badge/parallelism-OpenMP%20%7C%20MPI-E84393.svg" alt="OpenMP | MPI (target-dependent)">
</p>

---

**Hydra** is an open-source multi-physics computational framework that brings specialized CFD solvers together into coupled simulation workflows. Rather than being a monolithic solver, Hydra provides the integration layer: it assembles solver libraries, builds coupled executables, and coordinates their execution through a unified build system and the `figaro` command-line interface.

The framework is intended for research and engineering applications involving compressible and real-fluid flows, conjugate heat transfer, reacting flows, radiation, and dispersed phases.

> **What lives here?** This repository contains the Hydra framework, its build/run tooling, and the definitions of its coupled applications. Each physics solver has its own repository, documentation, and verification suite. For the wider Open Hydra project portfolio, see the [Open Hydra organisation](https://github.com/open-hydra).

---

## Solver ecosystem

Hydra requires a range of releases of each solver library (`cmake/Releases.cmake`), and a build checks out the release it needs. Each library remains independently maintained in its own repository.

| Solver | Physics | Hydra integration |
|--------|---------|-------------------|
| [**MOSE**](https://github.com/open-hydra/MOSE) | Compressible Euler and Navier–Stokes flows, RANS turbulence, finite-rate chemistry, and soot | `hydra-MF`, `hydra-MI2`; standalone runs |
| [**FUSS**](https://github.com/open-hydra/FUSS) | Solid heat conduction, steady and transient | `hydra-MF`, `hydra-AF`; standalone runs |
| [**ARES**](https://github.com/open-hydra/ARES) | Real-fluid flow | `hydra-AF`; standalone runs |
| [**GROOT**](https://github.com/open-hydra/GROOT) | Radiative heat transfer | Standalone runs |
| [**ICE**](https://github.com/open-hydra/ICE) | Eulerian dispersed condensed phases | `hydra-MI2` |
| [**IGLOO**](https://github.com/open-hydra/IGLOO) | Lagrangian particle tracking | `hydra-MI2` |

This table lists the solver libraries wired into this repository; it is not the full Open Hydra project catalogue. See the [organisation page](https://github.com/open-hydra) for the wider ecosystem.

### Pre-processing: ATLAS

[**ATLAS**](https://github.com/open-hydra/ATLAS) is the companion pre-processing toolbox. It prepares solver-ready case data, including phase-property tables, boundary conditions, initial conditions, and source terms. Hydra provides `figaro` helpers for running ATLAS workflows from a case directory.

### Support libraries

| Library | Role | How it is included |
|---------|------|--------------------|
| [ORION](https://github.com/MarcoGrossi92/ORION) | Field I/O and structured-grid utilities | Version selected by CMake and recorded in `deps.lock` |
| [FLINT](https://github.com/MarcoGrossi92/FLINT) | Thermodynamics and chemical kinetics | Version selected by CMake and recorded in `deps.lock` |
| [OSLO](https://github.com/MarcoGrossi92/OSLO) | ODE integration library | Version selected by CMake and recorded in `deps.lock` |
| [FiNeR](https://github.com/szaghi/FiNeR) | INI-style input-file parser | Git submodule |

---

## Coupled applications

Hydra defines coupled executables in which two or more solver libraries exchange data during a simulation.

| Executable | Coupled solvers | Application |
|------------|----------------|-------------|
| `hydra-MF` | MOSE + FUSS | Conjugate heat transfer: compressible ideal-gas flow coupled with solid heat conduction |
| `hydra-AF` | ARES + FUSS | Conjugate heat transfer: real-fluid flow coupled with solid heat conduction |
| `hydra-MI2` | MOSE + ICE + IGLOO | Multiphase flow: compressible gas coupled with Eulerian and/or Lagrangian dispersed phases |

**Parallelism note:** OpenMP is available for the coupled applications. MPI is target-dependent: in `hydra-MI2` MOSE and ICE run on MPI ranks, IGLOO on **one rank only** (a case with IGLOO is refused on more ranks). Do not assume that every Hydra executable supports MPI in the same way.

The `hydra-MI2` multiphase workflow is under development. Consult its [dedicated guide](https://open-hydra.github.io/hydra/user/mi2/) for current limitations and usage details.

---

## Key capabilities

- **Modular solver architecture** — focused physics libraries with independent repositories, documentation, and tests.
- **Coupled multi-physics** — fluid–solid conjugate heat transfer and a developing gas/dispersed-phase coupling workflow.
- **Compressible and real-fluid flow** — ideal-gas and real-fluid solvers, with turbulence and reacting-flow models available in the relevant solvers.
- **Thermal physics** — solid heat conduction and radiative heat transfer.
- **Parallel execution** — OpenMP and, for supported targets, MPI.
- **Unified workflow** — `figaro` provides common commands for environment checks, builds, compilation, pre-processing, and simulation runs.
- **Modern toolchain** — CMake-based builds with modern Fortran and C/C++ dependencies.

---

## Quick start

### Prerequisites

| Requirement | Details |
|-------------|---------|
| Git | 2.x, with submodule support |
| CMake | 3.23 or newer |
| Fortran compiler | GNU `gfortran` or Intel `ifx` / `ifort` |
| C and C++ compilers | GNU `gcc` / `g++` or Intel `icx` / `icpx` |
| Python | Python 3 |
| Conda | Required by the bootstrap/environment setup |
| MPI | Optional; only for targets that support it |

OpenMP support depends on the selected compiler toolchain. Check the [installation guide](https://open-hydra.github.io/hydra/getting-started/installation/) for platform-specific setup and optional dependencies.

### 1. Clone the repository

```bash
git clone --recurse-submodules https://github.com/open-hydra/hydra.git
cd hydra
```

### 2. Bootstrap the environment

```bash
./bootstrap.sh
```

At the end, the script tells you which shell configuration file it updated. Restart your shell, or source that file, so the `figaro` function and Hydra environment are available.

### 3. Build a coupled executable

For example, build the ideal-gas conjugate heat-transfer application with GNU Fortran and OpenMP:

```bash
figaro doctor
figaro build hydra-MF --compilers=gnu --use-openmp
```

The executable is written to `bin/`.

### 4. Run a verification case

```bash
cd test/MF/flatplate-Tw/ks_kf_40
figaro hydra-MF solve
```

To prepare a new case, use ATLAS from the case directory after configuring its input sections; see the [ATLAS documentation](https://open-hydra.github.io/ATLAS/) and the [Hydra user guide](https://open-hydra.github.io/hydra/user/).

For the full walkthrough, see the [Quick Start guide](https://open-hydra.github.io/hydra/getting-started/quick-start/).

---

## The `figaro` CLI

`figaro` is Hydra's unified command-line interface:

```bash
figaro <command> [options]
```

| Command | Description |
|---------|-------------|
| `doctor` | Check the environment and toolchain |
| `deps` | Check the solvers and libraries out at their releases (`deps.lock`) |
| `build <target>` | Configure and build a Hydra executable or supported solver/tool target |
| `compile <target>` | Recompile an existing configured build |
| `ATLAS <steps>` | Run ATLAS pre-processing steps |
| `<solver> solve` | Run a supported solver or coupled executable |
| `clean` | Clean local run outputs and generated files |
| `kill` | Stop a background Hydra run |

Examples:

```bash
figaro build hydra-AF --compilers=intel --use-openmp
figaro compile hydra-MF
figaro hydra-MF -p 8 solve
```

For all options and target-specific behaviour, see the [Figaro CLI reference](https://open-hydra.github.io/hydra/user/figaro/).

---

## Documentation

Full documentation is available at **[open-hydra.github.io/hydra](https://open-hydra.github.io/hydra/)**.

| Section | Content |
|---------|---------|
| [Getting Started](https://open-hydra.github.io/hydra/getting-started/) | Installation, bootstrap, and first run |
| [User Guide](https://open-hydra.github.io/hydra/user/) | Figaro CLI, input format, and running cases |
| [Theory Guide](https://open-hydra.github.io/hydra/theory/) | Physics split and solver-coupling overview |
| [Verification & Validation](https://open-hydra.github.io/hydra/vv/) | Test cases and benchmark results |
| [Developer Guide](https://open-hydra.github.io/hydra/development/) | Repository structure, contributing, and testing |

Hydra documentation covers framework-level integration and workflows. For solver-specific theory, numerical methods, and input options, use the documentation linked in the [Solver ecosystem](#solver-ecosystem).

---

## Authors & contributors

See [AUTHORS.md](AUTHORS.md) for the full list of contributors.

**Original authors:** Marco Grossi · Vincenzo Barbato · Alessandro Montanari · Alessio Sereno · Giacomo Passarani · Andrea Giacomi · Alex Falco · Gianluca Cocirla · Marco Fabiani · Matteo Fiore

---

## License

Hydra is distributed under the **GNU General Public License v3.0**. See [LICENSE](LICENSE) for the full text.