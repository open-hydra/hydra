# Input Parameters

## HYDRA-Parameter

Core coupling-loop controls.

| Parameter | Default | Meaning |
|----------|---------|---------|
| `N-coupling` | `1000000000` | Number of coupling iterations (array supported) |
| `FUSS-iter` | `1` | Number of FUSS iterations per coupling step (array supported) |
| `MOSE-iter` | `1` | Number of MOSE iterations per coupling step (array supported) |
| `ARES-iter` | `1` | Number of ARES iterations per coupling step (array supported, `hydra-AF`) |
| `time-accurate` | `false` | Enables synchronized time-accurate mode |
| `time-threshold` | `1e30` | Maximum simulation time |
| `iter-threshold` | `1000000000` | Maximum total iteration threshold |
| `ICE-iter` | `0` | Number of ICE iterations per coupling iteration (array supported; absent: ICE disabled, `hydra-MI2`) |
| `IGLOO-coupling` | `none` | IGLOO coupling per cycle: none, sources (source coupling) or euler (Eulerian coupling) (one word per cycle; absent: IGLOO disabled, `hydra-MI2`) |
| `relaxation` | `false` | Under-relax the IGLOO → MOSE source term (`hydra-MI2`) |
| `relaxation-coeff` | `0.5` | Under-relaxation coefficient: one value, or one per coupling cycle (`hydra-MI2`) |

## HYDRA-IO

Coupling-output and runtime reload settings.

| Parameter | Default | Meaning |
|----------|---------|---------|
| `coupling-format` | `tecplot ascii` | Coupling-output file format |
| `coupling-diter` | `1000000000` | Coupling output frequency by iteration |
| `coupling-dtime` | `1e30` | Coupling output frequency by physical time |
| `coupling-overwrite` | `true` | Overwrite or append coupling wall output |
| `coupling-wall` | `false` | Enables coupled wall exchange/output |
| `atomic-output` | `true` | `true`, `nosync` or `false`: how a whole output file replaces the previous one (the coupler's files, and the default of each solver whose own key is absent: MOSE and FUSS in `hydra-MF`, ARES and FUSS in `hydra-AF`, MOSE, ICE and IGLOO in `hydra-MI2`) ([Input](input.md#hydra-io)) |
| `ini-diter` | `1000` | Coupling steps between re-reads of `input.ini` at runtime (> 0; a value beyond the run's steps: none); `hydra-MI2`: IGLOO's sweep before each re-read writes its files |
| `sol-dcoupling` | `1000000000` | `hydra-MI2`: coupling steps of the run between the outputs MOSE, IGLOO and ICE write together (cycles that do not share their steps) |
| `sol-diter` | `1000000000` | `hydra-MI2`: MOSE iterations between the outputs MOSE and ICE write together (shared steps) |
| `sol-dtime` | `1e30` | `hydra-MI2`: MOSE physical time between them (shared steps) |

## HYDRA-Multigrid

Grid levels of the coupled solvers and, in `hydra-AF` and `hydra-MF`, their FAS cycle together ([Input](input.md#hydra-multigrid)).

| Parameter | Default | Meaning |
|----------|---------|---------|
| `levels` | `1` | Number of grid levels |
| `level1-iter`, `level2-iter`, ... | `0` | Coupling steps on each level |
| `cycle` | `none` | FAS cycle of the gas solver and FUSS together (`hydra-AF`, `hydra-MF`): `none`, `v`, `w` |
| `pre-iter` | `2` | Coupled smoothing steps on a coarse level before its coarse-grid visit |
| `post-iter` | `0` | Coupled smoothing steps on a coarse level after the correction |
| `coarse-iter` | `1` | Coupled smoothing steps on the coarsest level |
| `cycle-start` | `0` | Step of the running level from which the cycle acts |
| `prolongated-diter` | `0` | Read by each solver: least steps of a coarse level between two prolongated outputs |

## MI2-Coupling

Read by `hydra-MI2` only, outside the registry.

| Parameter | Default | Meaning |
|----------|---------|---------|
| `report` | `false` | Print the coupling totals (`[MI2-report]` lines) at every coupling step |
| `datum-correction` | `true` | Apply the enthalpy-datum offsets; `false` computes and prints them without applying them |
