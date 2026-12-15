# Testing

This page documents framework-level validation in the Hydra repository.

Because Hydra is an orchestration layer over solver libraries, testing
has two complementary scopes:

- framework checks (build, runtime orchestration, coupling behavior)
- solver checks (done in solver repositories)

## Current Test Assets in This Repository

```text
test/
├── make-vv-figures.py          # regenerates the figures in docs/vv/
├── MF/flatplate-Tw/            # hydra-MF: MOSE + FUSS, ideal gas
│   ├── common/                 #   gas and plate files shared by the cases (links from INPUT/)
│   ├── validate.py             #   Lindstedt correlation + comparison plot
│   ├── ks_kf_40/ 400/ 4000/    #   three solid conductivities
│   └── reference/              #   frozen wall solutions
├── AF/flatplate-Tw/            # hydra-AF: ARES + FUSS, real fluid
│   ├── validate.py             #   three-panel comparison for the whole suite
│   ├── ks_kf_40/ 400/ 4000/    #   three solid conductivities
│   ├── common/                 #   real-fluid table and phase files, shared by the three cases
│   └── reference/              #   frozen wall solutions
└── MI2/                        # hydra-MI2 (see test/MI2/README.md)
    ├── run.sh                  #   runs and judges cases/
    ├── cases/                  #   one closed box per exchange path, each with its check
    └── validation/             #   JPL nozzles, evap-box reference, vortex-cloud
```

Each `ks_kf_*` case is ready to run, in both suites:

- `input.ini` — the Hydra, solver and ATLAS sections in one file
- `MESH/mesh.tec` — the mesh, one and the same file in the six cases of the two suites
- `INPUT/` — the solver input, versioned; in the real-fluid suite the table comes through links into `common/`

The real-fluid suite additionally carries `set_constant_cp.py` and
`set_constant_transport.py`, which flatten the generated CoolProp table to
constant properties so the analytical comparison is meaningful. The versioned
table in `common/` is already flattened: they are needed only when `INPUT/` is
rebuilt with ATLAS.

See [Verification & Validation](../vv/index.md) for what each suite checks and
the expected error margins.

## Recommended Regression Workflow

### 1. Environment sanity

```bash
figaro doctor
```

This verifies compilers, CMake version, and expected repository layout.

### 2. Build and compile target executable

```bash
figaro build hydra-MF --compilers=gnu --use-openmp
figaro compile hydra-MF
```

### 3. Run representative benchmark case

Both suites ship their `INPUT/`, so a case runs directly:

```bash
(cd test/MF/flatplate-Tw/ks_kf_40 && figaro hydra-MF solve -p 8)   # hydra-MF
(cd test/AF/flatplate-Tw/ks_kf_40 && figaro hydra-AF solve -p 8)   # hydra-AF
```

Repeat for `ks_kf_400` and `ks_kf_4000` when validating full coverage. To
rebuild the real-fluid `INPUT/` with ATLAS, see the
[V&V page](../vv/conjugate-flat-plate.md#running-the-cases).

### 4. Post-run analytical check

```bash
python3 test/MF/flatplate-Tw/validate.py             # hydra-MF, from reference/
python3 test/MF/flatplate-Tw/validate.py --runs      # hydra-MF, from the cases' own OUTPUT/
python3 test/AF/flatplate-Tw/validate.py             # hydra-AF, from reference/
python3 test/AF/flatplate-Tw/validate.py --runs      # hydra-AF, from the cases' own OUTPUT/
```

These scripts compare the wall temperature against the Lindstedt correlation
and write a comparison plot. They read the frozen solutions in `reference/`;
`validate.py --runs` reads the cases' own runs instead.

To re-derive every number and figure in the V&V section from the frozen
solutions, without running a solver:

```bash
python3 test/make-vv-figures.py
```

## What to Verify in a Framework Change

When modifying hydra-level code (`src/app/common`, `src/app/MF`, or
`scripts/`), check at least:

- build succeeds from a clean build directory
- executable starts and parses `HYDRA-*` sections correctly
- coupling loop progresses and writes expected outputs
- benchmark trend remains consistent after the change

## Framework Test Matrix

| Change type | Minimum checks |
|-------------|----------------|
| CLI/scripts (`scripts/*`) | `figaro doctor`, build, one benchmark run |
| Input/config (`src/app/common/config/*`) | parse/launch check + one benchmark run |
| Coupling internals (`src/app/MF/*`) | all three `ks_kf_*` runs + `validate.py` |
| Coupling internals (`src/app/AF/*`) | all three `AF/flatplate-Tw/ks_kf_*` runs + `validate.py` |
| Coupling internals (`src/app/MI2/*`) | `test/MI2/run.sh`; the validation scripts of the changed physics |
| Shared coupling code (`src/app/common/*`) | both suites, plus the cross-solver check |
| Build/CMake changes | clean build + run benchmark |

## hydra-MI2

`hydra-MI2` (MOSE + ICE + IGLOO, see [Multiphase Coupling](../user/mi2.md)) has its own cases in `test/MI2/`.
`test/MI2/README.md` lists every case with what it checks.

### Cases

`test/MI2/cases/` holds one small case per path along which mass, momentum or energy moves between the gas and the
condensed phases, and one per feature of the run (routing, restarts, multigrid, refusals). Each case is judged by its
`check.py` or `check.sh`, which lists its claims in its header and prints one `PASS`/`FAIL` line per claim. A case
that varies another one (`twins`, `burnout`, `gas-fraction`, ...) copies its decks and edits them, so each deck is
stored once.

```bash
test/MI2/run.sh [-x exe] [-s scratch] [-t threads] [case ...]   # all of cases/ but fpe
test/MI2/run.sh fpe                                              # builds a binary that traps floating-point exceptions
```

The executable defaults to `bin/hydra_MI2`, the scratch directory to `/tmp/mi2-tests-$USER` (outside `test/`). Each
case's lines are left in `<scratch>/<case>.check`. Every case is also a `ctest` test (`MI2.<case>`), with its tier in
`test/tiers.txt`.

### Validation

| Script | Against | Time |
|---|---|---|
| `validation/check_jpl.sh` | the JPL nozzle, three solver set-ups, against Chang, Hourng & Chien (1996) | about 10 min |
| `validation/evap-box/check.sh` | four evaporating boxes against an independent integration of the drop equations | about 10 min |
| `validation/JPL-3solver-hot-2micron/check.sh` | alumina freezing in the hot nozzle, ICE against IGLOO | about 45 min |
| `validation/vortex-cloud/compare.py --check` | ICE and IGLOO against the exact solution of a cloud in a vortex | about 3 min |

The results are reported in [Verification & Validation](../vv/index.md); `test/MI2/make-vv-figures.py` redraws its
figures.

### Inputs

ATLAS writes every case's `INPUT/` from its `input.ini`. `test/MI2/regen_case.sh <case> <scratch> <GPB|BCB|ICB ...>
[--install]` regenerates it and diffs it against the stored one; `test/MI2/run_case.sh <case> <scratch> <threads>
<log> [exe]` runs one case in a scratch copy.

## Relationship to Solver-Level Tests

Hydra does not replace solver regression suites.

- Use solver repositories for detailed physics/numerics validation.
- Use Hydra tests to validate framework integration and coupling.

For solver-specific test campaigns, see the proper solver repositories.