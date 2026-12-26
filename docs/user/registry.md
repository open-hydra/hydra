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
| `ini-diter` | `1000` | Coupling steps between re-reads of `input.ini` at runtime (> 0; a value beyond the run's steps: none); `hydra-MI2`: IGLOO's sweep before each re-read writes its files |
| `sol-dcoupling` | `1000000000` | `hydra-MI2`: coupling steps of the run between the outputs MOSE, IGLOO and ICE write together (cycles that do not share their steps) |
| `sol-diter` | `1000000000` | `hydra-MI2`: MOSE iterations between the outputs MOSE and ICE write together (shared steps) |
| `sol-dtime` | `1e30` | `hydra-MI2`: MOSE physical time between them (shared steps) |

## HYDRA-Ablation

The coupled ablating wall, hydra-MF: a FUSS face of type `307` coupled to a MOSE `103` face that blows the solid's
pyrolysis gas (`src/app/MF/MF_Lib_Ablation.f90`). Unused without a `307` face.

| Parameter | Default | Meaning |
|----------|---------|---------|
| `wall-file` | `none` | `INPUT/<file>`: one row `b i j k f h_r q_rad` per FUSS `307` face (FUSS face indices; `//` or `#` comment lines): the recovery enthalpy [J/kg, in the datum of the FUSS B' tables] and the radiative flux [W/m2]. Required with a `307` face |
| `edge-gas` | `none` | Mass fractions of the boundary-layer edge gas, one per MOSE species in `phase.txt` order: its enthalpy at the wall temperature is `h_ew`. `none` = the only species of a one-species gas |
| `enthalpy-datum` | `0.0` | `h(FUSS B' tables) - h(MOSE thermo.dat)` of the edge gas [J/kg], added to MOSE's `h_ew` so that `h_r - h_ew` is taken in one datum |
| `report-diter` | `1` | Every that many coupling steps, print the largest relative change over the step of `T_w` and of `rho_e u_e C_H` on the `307` faces, and last that of MOSE's coefficient before `coefficient-relaxation` (`max dC_raw/C`) (0 = off) |
| `energy-mismatch-max` | `none` | Setup prints, per material under a `307` face, the largest `h_g(FUSS gas table, p_w, T) - h_MOSE(T, y_pg(T)) - enthalpy-datum` over the temperatures both tables cover [J/kg]: the enthalpy the pyrolysis gas leaves the solid with against the one MOSE blows it in with. A value refuses a larger mismatch; `none` = report only |
| `env-dump` | `none` | `OUTPUT/<file>`: the values hydra hands FUSS at every FUSS step, per `307` face (rows `t p_w rhoeUeCH h_r q_rad`): a `[FUSS-Ablation] coupled-env-file` for a standalone FUSS replay; when MOSE and FUSS advance stage by stage, the rows `n k dt p_w rhoeUeCH h_r q_rad` of every step (`k = 0`: handed before the step; `k >= 1`: the last handed for each stage), for FUSS's `test/unit/shared_step_check replay`; `none` = not written |
| `handover-dump` | `none` | `OUTPUT/<file>`: when MOSE and FUSS advance stage by stage, at every stage of every step and per `307` face, the `T_w` and `mdot` FUSS's stage gave (rows `F n k i T_w mdot`) and those MOSE's stage blows with (rows `G n k i T_w mdot`), 17 significant digits; refused without a `307` face; `none` = not written |
| `wall-pressure-file` | `none` | `INPUT/<file>`: one row `b i j k f p_w` per FUSS `307` face (FUSS face indices; `//` or `#` comment lines): the wall pressure [Pa] hydra hands FUSS on that face instead of MOSE's, fixed in time (`tools/hr_producer.py produce --pw-file`). Read at setup. `none` = MOSE's `p_w` |
| `coefficient-relaxation` | `1.0` | One number `0 < omega <= 1` (else refused): from the second coupling step on, hydra hands FUSS `C = C_last + omega (C_MOSE - C_last)` on every face whose `C_MOSE` is not held; a restart's first coupling step is raw (`C_last` is in no restart file). Read at setup. `1` = MOSE's coefficient as it is; below `1` only when `[HYDRA-Parameters] time-accurate = false`, refused in a time-accurate run; where it is accepted, the first exchange prints one line, `[WARNING] hydra 307: [HYDRA-Ablation] coefficient-relaxation = <omega> while FUSS advances in physical time (...)`: the coefficient FUSS is handed lags MOSE's while it changes, so the wall history of the transient is not the physical one; a steady state is not affected |
| `stage-iterations` | `30` | When MOSE and FUSS advance stage by stage: at most that many re-solves per stage of the `307` balances, a secant per face to `[FUSS-Ablation] seb-tol`; `0` = one exchange per stage (on a stiff coupling it can oscillate, undamped). Read at setup; not one integer `>= 0` is refused |

At every coupling step hydra hands FUSS `p_w`, `rho_e u_e C_H = q_w / (h_r - h_ew(T_w))`, `h_r` and `q_rad` from the MOSE
state (`q_w`: the heat MOSE's gas puts into the wall at `T_w`; the coefficient keeps its last value where `h_r - h_ew`
vanishes or the signs disagree), and hands MOSE the wall temperature and the gas mass flux FUSS computed. It needs
`[HYDRA-Parameters] time-accurate = true` (FUSS refuses pyrolysis otherwise), `[HYDRA-IO] coupling-wall = true` and
`[MOSE-Coupled-Wall] pyrolysis-gas` or `pyrolysis-gas-file` (the composition against the wall temperature, which must
cover the temperatures of the solid's gas table; `tools/pyrolysis_gas_table.py`); under MPI each half runs on the rank
that holds its block (any number of ranks on FUSS's side). With a `307` face, `hydra-wall*.tec` gains an 8th column, `mdot` (what each
FUSS face emits and what its MOSE partner blew; the MOSE zones give `qw` and `mdot` into the gas, as MOSE's own
`wall.tec` does; the FUSS zones give `qw` into the solid on every face, 103, 104 and 307 alike); a partner's `y+` and `tauX tauY tauZ` are those of the wall flux it lays down (MOSE's blowing wall: the
velocity relative to the blowing velocity, the wall gas's viscosity at `T_w`; while nothing crosses the face, the
impermeable wall at `T_w`), the stress written as MOSE writes every wall row, the traction of the gas on the wall with
the normal into the gas. Test: `test/coupled-307/run_check.sh`.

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
