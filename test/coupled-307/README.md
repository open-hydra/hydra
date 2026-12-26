# coupled-307: the coupled ablating wall on the conjugate flat plate

A FUSS face of type `307` (coupled ablating wall) coupled to a MOSE `103`
face that blows the solid's pyrolysis gas, through hydra-MF (`src/app/MF/MF_Lib_Ablation.f90`; MOSE
`Lib_BC_Fluxes_GSI_Coupled.f90`; FUSS `Lib_BC_Fluxes_Wall_Ablating.f90`). Hydra adds the per-face `h_r`
of an adiabatic-wall MOSE run (`tools/hr_producer.py`) and the interface energy line.

**Gates named below**, each defined where its own script prints it: `P1` (`hr_producer_check.py`, below) that
`tools/hr_producer.py` maps and converts exactly; `P2` (gate (d), below) the h_r round trip between
`plate-seb.txt` and the wall-file; `P3` (`recovery.py`, below) the adiabatic run's recovery factor.

```
test/coupled-307/run_check.sh [scratch-root] [hydra_MF]              # generate, run (1 thread), gates (a)-(g), (i)
COUPLED307_TYPE1=1 test/coupled-307/run_check.sh [scratch-root] [hydra_MF]   # the type-1 deck: the same gates and (h)
python3 test/coupled-307/check_selftest.py                           # gates (g), (h), (i) on made-up files, no run
test/coupled-307/refusals.sh [scratch-root] [hydra_MF] [hydra_AF]    # the setup refusals
test/coupled-307/switch_time_accurate.sh [scratch-root] [hydra_MF]   # time-accurate written into input.ini during a run
test/coupled-307/switch_mid_run.sh [scratch-root] [hydra_MF]         # the same with env-dump set: one form of rows
python3 test/coupled-307/hr_producer_check.py                        # P1: the producer on a synthetic run
test/coupled-307/regen_hr.sh [scratch-root] [MOSE] [threads] [--install]   # rebuild ref/ and compare; P3
python3 test/coupled-307/recovery.py ADIABATIC_DIR [--band LO HI] [--Pr1]   # P3 alone
python3 test/coupled-307-n2stag/replay.py RUN --stages --check SHARED_STEP_CHECK  # the per-stage replay (below)
```

`generate.py` builds the case from `test/MF/flatplate-Tw/ks_kf_4000`:

| item | value |
|---|---|
| mesh | the plate case's: gas 150 x 90 cells, plate 150 x 30, 150 + 150 coupled faces |
| plate | TACOT, type-2 gas closure, initially at 900 K (it pyrolyses at once); top faces `307` (T_inf 300 K, `bprime_tacot_earth.dat`), bottom adiabatic (`301`), sides symmetry |
| gas | air at 293 K, Mach 0.2 (one species); the partners stay `103` and blow air (`[MOSE-Coupled-Wall] pyrolysis-gas = 1.0`) |
| h_r, q_rad | `INPUT/plate-ablation-wall.dat` = `ref/plate-ablation-wall.adiabatic.dat` (below): per face `h_r = cp T_aw + enthalpy-datum`, `T_aw` 294.317 - 295.013 K, `h_r` -3850.3 .. -3151.5 J/kg, the face's edge gas (one column, 1), `q_rad = 0`; `enthalpy-datum = -cp 298.15` moves MOSE's `h = cp T` into the B' tables' datum. `--uniform-hr`: every face the laminar recovery enthalpy of the edge, `T_r = 294.96 K`, `h_r = -3203.22 J/kg` (the `--uniform-hr` deck) |
| run | time-accurate, RK3 in both codes: hydra-MF's stage-by-stage path (`src/app/MF/MF_Mod_Stages.f90`), MOSE and FUSS advanced together stage by stage, the 307 exchange at every stage (FUSS's stage takes the coefficient of the gas's stage, MOSE's stage blows at the wall temperature and mass flux of FUSS's), iterated within the stage until the coefficient is taken at the wall temperature FUSS computes with it (`[HYDRA-Ablation] stage-iterations`, left at its default: at most 30 retries, to `[FUSS-Ablation] seb-tol`); 600 coupling steps of the step both take (the smaller of the two codes' steps; 1.493e-7 - 2.640e-7 s), wall output every 100 steps, hydra's 307 report every step |

## The `h_r` file

`ref/plate-ablation-wall.adiabatic.dat` comes from `tools/hr_producer.py` on a steady adiabatic-wall MOSE run of this deck.
- **How it was made** (an earlier version of MOSE; `regen_hr.sh` repeats the chain).
  - `prepare`: the partners typed `301`, `q = 0`; `--iter 400000 --res 1.8322e-4`.
  - Run: standalone MOSE (gnu, 16 threads; the build recipe is in `regen_hr.sh`), 179160 iterations to a density
    residual of 1e-8 absolute (2.5 h). MOSE's `res-threshold` is relative to the first iteration's residual
    (5.4579e-5 here), hence 1.8322e-4.
  - `produce`: the boundary cell's composition, `q_rad = 0`.
- **Reproduced with a later version of MOSE; the committed file is kept.**
  - Run: `regen_hr.sh`, gnu 12.2.1, ORION v2.2.0, 2 threads: 179160 iterations, as above, to a density residual of
    9.999e-9 (1.8 h); the first iteration's residual (`MOSE_RES_REFERENCE`) 5.4579e-5 again, so the stop is the same
    absolute 1e-8.
  - Every row within 1e-12 relative of the committed file: h_r at most 3.2e-9 J/kg off (9.99e-13 relative), q_rad and
    the composition equal; P3 r 0.8371–0.8419.
  - No row moved beyond round-off (another thread count, host and version of MOSE), so the committed file stays.
- **`regen_hr.sh` repeats the whole chain** and compares every row with the committed file to 1e-12 relative. On
  `h_r = cp T_aw - cp 298.15` that is ~1e-14 of `T_aw`. The same MOSE binary and thread count reproduced a file it made
  (150 of 150 rows identical); another thread count may not.

**P3, the recovery factor** (`recovery.py`): `r = (T_aw - T_e)/(T0 - T_e)` per partner, `T0 = 295.34 K` (the inlet),
`T_e = 292.996 K` (Mach 0.2). On the adiabatic run that made the committed file (above), on 0.2 <= x <= 0.8 m (90
faces): `r` 0.8370 - 0.8419 against the laminar constant-property `Pr^1/2 = 0.8367` (Pr 0.700); the leading edge is lower (0.564 at x = 3.3 mm). Gated: every face of that
range in [0.83, 0.85] (it catches a producer or a run that hands over the edge temperature, `r = 0`, or the total one,
`r = 1`). `Pr = 1` (the transport table with `k = cp mu`, the same run): `r` 1.0016 - 1.0058, Crocco-Busemann 1 (the largest
departure 0.58 % of `T0 - T_e`, 14 mK): reported, not gated.

**P1** (`hr_producer_check.py`): a synthetic adiabatic run (`Tw(i) = 300 + 0.37 i + 1e-3 i^2`) on this deck and on a copy
with the records reversed: every row exact to 1e-12, in FUSS bc order, plus eight refusals (no `Tw` column, a partner that is
not a wall of the run, a `Tw` that is not the boundary cell's `T`, `T_aw` above the table, a run on other inputs, an edge gas
not summing to 1, a conjugate `103` face beside the `307` ones, a `307` face naming no MOSE face): 10 of 10. Red under
`HR_PRODUCER_SELFTEST=1`, three ways: faces paired by position (the reversed deck: 150 of 150 rows wrong), the datum dropped
(150 of 150), `qw` read for `Tw` (`produce` refuses `T_aw = 0`).

## The gates (`check.py CASE [HR_FILE]`)

- (a) wiring: in every `hydra-wall*.tec`, each FUSS face's `Tw` and `mdot` equal, as printed, what its MOSE partner
  reports (the wall temperature MOSE was handed, the mass flux its blowing kernel applied);
- (b) mass: `sum(mdot A)` over the `307` faces equals the sum over the partners to 1e-12 relative, in every wall
  file (each code's face areas) and at every coupling step (hydra's report, `[HYDRA-Ablation] report-diter = 1`: the
  mass the faces emit against what MOSE passed, on MOSE's face areas);
- (c) the surface energy balance closes on every row of `plate-seb.txt` (`|F|/max|term| <= 1e-7`) and the `B'_pg`
  identity holds to 1e-14;
- (d) the `h_r` round trip (P2): every face's `h_r` in `plate-seb.txt` equals, as a double, its row of `HR_FILE` (default
  `ref/plate-ablation-wall.adiabatic.dat`), matched by face indices. Red: `COUPLED307_SELFTEST=1 run_check.sh` exchanges the
  face indices of two neighbouring rows, and (d) must fail on exactly those two faces;
- (e) the coefficient is never held (`held 0` on every report line);
- (f) the energy line: MOSE's side, `sum(mdot_blown h_M A)`, recomputed from each wall file
  (`h_M = cp T_w + enthalpy-datum`) to 1e-12 relative at the steps the files sample; FUSS's side against it (`rel`) is
  printed, not bounded;
- (g) the hand-over at every stage (`OUTPUT/handover.txt`, `[HYDRA-Ablation] handover-dump`): at every stage of every
  coupling step, the `T_w` and `mdot` each MOSE partner blows with (read right before MOSE's stage) equal, bit for bit,
  what FUSS's same stage gave its face (read right after FUSS's stage), on all 150 faces, every (step, stage, face)
  once on each side; FUSS's `T_w` must move between two stages of one step somewhere (else a hand-over one stage late
  would pass; the mass flux is set once per step by the pressure solve). (a) reads the wall files, written after the
  step's last hand-over: a gas stage taken before the solid's passes (a)-(f) and fails (g) at the first stage of the
  first step, where MOSE still holds the setup's hand-over (the plate's 900 K, no mass flux);
- (h) the type-1 deck only (`generate.py --type1`, `COUPLED307_TYPE1=1`), where the mass flux a face hands is the line
  integral of FUSS's last stage: at the end of the run, every face's `mdot` in `hydra-wall.tec` equals, as a double,
  the `mdot_pg` of the face's cell in FUSS's last field file; FUSS's own last wall file (the face's copy of the
  integral, the stage before's) must differ from the cell's value at some face, else a hand-over of that copy would
  pass;
- (i) the exchange iterated within each stage (`[HYDRA-Ablation] stage-iterations`, 30 without the key): every report
  line ends with the iteration's counts (`iter max <n> mean <x> capped <n> res <r> m min <m>`), and on every line no
  face-stage is left at the cap, the largest `|T_FUSS - T_w|/T_w` left is within `[FUSS-Ablation] seb-tol` (1e-8
  without the key) and the most retries of a face are within `stage-iterations`; some stage must have been retried,
  else a run that never iterates would pass; and the trial must reach the coefficient: on some line a face-stage took
  more than two retries or `m min` is below -1e-12. A retry whose trial wall temperature never reaches the gas's
  coefficient leaves FUSS's input as it was, FUSS answers with the same `T_w` bit for bit, `f = T_FUSS - T_w` is
  linear with slope -1: the secant lands on the root at its second retry and the slope of its last pair is 0 up to
  rounding, on every line. With `stage-iterations = 0` in the deck no line may carry the counts;
- not vacuous: in the last file every face emits gas and every partner blows.

**What pins which order of the stage-by-stage step** (each shown red below): MOSE's stage taken before FUSS's: (g); the
hand-over one stage off (made before FUSS's stage, or at the first stage only): (a) and (g); the exchange to FUSS out of
step (made after FUSS's stage, or the next stage's made before MOSE's stage) or labelled with another stage: the order
guard of `src/app/MF/MF_Mod_Stages.f90` (`Gas_To_Solid`: k-1 of FUSS's stages done before the exchange for stage k, and
as many of MOSE's), which stops the run in its first step; the exchange to FUSS missing (made at the first stage only)
or consumed out of place: the per-stage replay below. Nothing in `check.py` pins the gas-to-solid direction.

**What (g) does not test:** a stale value inside `Handed_Wall`, the function both sides read (gate (a) tests the
expression, at the last stage of the wall-file steps); the partner map (side G reads the partner the hand-over writes;
(a) pairs faces by position, not by the map); the stage of the mass flux (on this deck the pressure solve sets it once
per step, so it carries no stage information: its count is printed, not required; on the type-1 deck it moves at
every stage, and (h) reads the one handed last); a run that changes path while
running (the file's step counter counts stage-by-stage steps only, so (g) would fail on such a run; no gate makes one);
the gas-to-solid direction (above).

Measured on this tree (gnu, 1 thread), on the stage-by-stage path with the exchange iterated: mass
1.523872873e-4 kg/s at step 600; `--uniform-hr` passes the same gates, with (c) 9.9e-9 and (f) 4.2e-16:

| gate | value |
|---|---|
| (a) | 7 files x 150 faces: `Tw` and `mdot` identical on all 1050 |
| (b), files | worst 4.6e-14 (the two codes' face areas) |
| (b), every step | 600 steps, 0 (the same areas on both sides); suction on 15 steps, up to all 150 faces |
| (c) | 1350 rows: `|F|/max|term|` 9.9e-9, `B'_pg` identity exact |
| (d) | 150 faces, 0 differ |
| (e) | 0 of 600 steps hold a face |
| (f) | 7 files: 4.9e-16; FUSS/MOSE gap 1.40 - 1.87 |
| (g) | 270000 entries, 0 differ; `T_w` moves within a step at 180000 of 180000 stage pairs, `mdot` at 0; `handover.txt` 540000 rows, 32994302 bytes |
| (i) | 600 of 600 report lines end with the counts; at most 4 retries of a face-stage (the cap is 30), none left at the cap; `|T_FUSS - T_w|/T_w` left 9.99e-9 at most (`seb-tol` 1e-8); mean retries per face-stage of a step up to 3.29; most negative `m` -5.58e-4; the trial reaches the coefficient on 482 lines (more than two retries, or `m min` below -1e-12) |
| blowing | 150 of 150 faces, `mdot` 0.139 - 0.187 kg/(m^2 s) at step 600 |
| step-to-step change | `T_w` 7.9e-2 at step 2 (the start from 900 K), 2.7e-2 at step 3, 2.4e-3 at most after step 10; `rho_e u_e C_H` 5.5e-3 at most (step 136); the thesis's loop allows 10 % and 4-5 % |

The type-1 deck (`COUPLED307_TYPE1=1`, the same build) passes (a)-(i): mass 1.441266035e-3 kg/s at step 600,
no suction; (b) 7.5e-16 over the files, (c) 8.2e-9, (f) 4.4e-16; (g) `T_w` and `mdot` both move within a step at
180000 of 180000 stage pairs; (h) 150 of 150 faces hand their cell's `mdot_pg`, and the face's own copy differs from
it on all 150; (i) at most 4 retries, `|T_FUSS - T_w|/T_w` left 9.82e-9 at most, mean retries up to 2.67, most
negative `m` -1.17e-1, the trial reaching the coefficient on 136 lines. Its report's `energy FUSS` is 0 on all 600 lines and (f)'s gap is 1.00: FUSS records the gas
enthalpy flux of a face in its pressure solve, which the type-1 closure does not run, so the energy line compares
nothing on that deck.

**The energy line.** Setup prints `h_g(FUSS) - h_MOSE(pyrolysis-gas) - datum: largest 3.2556E+07 J/kg at 3974 K` (TACOT's
gas table against MOSE's air; `[HYDRA-Ablation] energy-mismatch-max` would refuse a bound below it). At every step:
step 1 FUSS -864.4 W, MOSE +565.2 W; step 600 -289.3 W, +116.1 W: the gas leaves the plate at `h_g` -1.90e6 J/kg (step
600's energy over its mass; TACOT's table near that `T_w`) and enters MOSE as air at `cp (T_w - 298.15)` +7.62e5 J/kg
(`T_w` 1057 K, mass-weighted). The gap is this deck's (air blown for TACOT's
gas), now measured; `test/coupled-307-n2stag` is the case where it is small. Red of (f): a build that drops
`enthalpy-datum` from `h_M` fails it, 3.9e-1.

**Suction.** In the start-up pressure transient MOSE's wall pressure exceeds the gas pressure inside the plate, and on
steps 3 - 11 and 18 - 23 FUSS faces draw gas in, every face on steps 3 - 10 (`mdot_pg` down to -0.256 kg/(m^2 s) at
step 5, read in `OUTPUT/handover.txt`). The MOSE face then sucks that
mass flux, the gas leaving being the boundary cell's at `T_w`. The wall files, every 100 steps, never see it: only the
per-step check does.

## The per-stage replay

`python3 test/coupled-307-n2stag/replay.py RUN --stages --check SHARED_STEP_CHECK` on a run of this deck with
`[HYDRA-Ablation] env-dump` set. On this path the dump is the stage-by-stage form (`docs/user/input.md`): per face
and step, a row `k = 0` with the values handed before FUSS's step begins, then a row per stage with the last values
handed for it, each with the step's dt. FUSS's test program `shared_step_check` (the one `replay.py --build-fuss`
builds from the FUSS the hydra build compiled) replays it on the solid deck alone, and every FUSS output is compared
with the coupled run's as `replay.py`'s G1 compares them (byte for byte; hydra's extra outputs at the end of coupling
steps set aside). A stage the iteration evaluated again is replayed as one stage with its last values: the identity
then also says that FUSS keeps nothing of the evaluations before the last.

Measured on this tree (gnu, 1 thread) on runs of 3 and of 30 coupling steps with the exchange iterated (up to 3 retries
of a face-stage in them) and on one of 3 steps with `stage-iterations = 0`: the field and wall files, `seb.txt`,
`energy-budget.txt`, `darcy.txt`, `residual-history.dat` and `bc306-state.dat` identical; on the type-1 deck (3 and 30
iterated steps) the same but `darcy.txt`, which that deck does not write. In the iterated runs the coefficient of
row `k = 0` differs from the first stage's row on every face and step (by up to 1.1e-3 relative; 1.4e-3 on the type-1
deck) and the other three values on none; with one exchange per stage the two rows are equal.

Reds, on the 3-step iterated run of this deck:

- `--freeze-stages` (every stage given the values of the step's first): the seven compared outputs differ
  (`residual-history.dat` from step 1);
- `--begin-from-stage` (FUSS's step begun with the first stage's row in place of row `k = 0`): the same seven differ,
  on the 30-step run too. FUSS's begin takes all four values, and the first step of a new type-2 run runs a
  provisional pass of its stages with them. The replay passes with it where the two rows are equal (one exchange per
  stage) and on the type-1 deck, which makes no such pass;
- `FUSS_GATE_SELFTEST=1` (the first face's `rho_e u_e C_H` at the first step's first stage 1e-12 relative off):
  `energy-budget.txt` differs, every other file identical;
- (on builds with one deliberate change each, with an earlier version of the coupler; not repeated on this tree) a
  hydra-MF that writes row `k = 0` at every exchange of the first stage, so that it ends as that stage's last
  values: the replay fails as under `--begin-from-stage`; one that never writes it: the program stops at its dump
  check, `every row of the dump has p_w > 0`. Either run's outputs other than the dump are the correct run's;
- a hydra-MF on a FUSS that, before a stage is evaluated again, does not put back the wall temperature kept when the
  stage opened: the replay differs in five of the seven outputs (the field and wall files, `bc306-state.dat`,
  `energy-budget.txt`, `seb.txt`);
- a dump without the rows `k = 0`: `replay.py` refuses it (exit 2, no deck made), and the program refuses it too.

The program checks the dump before its first step: every row `n k dt p_w rhoeUeCH h_r q_rad`, the rows of a face in
the order of its steps, each step with `k = 0 .. S`, one dt per step, `p_w > 0`. Shown on altered copies of the 3-step
dump, each stopped before a step: a dt 1e-12 relative off (on a row in the middle, on a step's first row, on the
second face's first row, on the last row of the last face), a stage index above `S`, two rows exchanged, a step
skipped, a `p_w` of -1, the last row missing.

## Refusals (`refusals.sh`)

Each deck is built from this case and must stop at setup, exit 1, with its text: (1) a `wall-file` row with `h_r` NaN
(without the refusal it started and FUSS's surface balance failed at the first step, exit 3, with an earlier version of the coupler, not repeated on this tree); the edge-gas columns:
(3) mass fractions not summing to 1, (4) the columns on some rows only, (5) the columns together with `edge-gas`,
(6) a row of another length; the interface energy: (7) `energy-mismatch-max` below the mismatch, (8) a
negative bound, and the control (9) a bound above it runs (exit 0, the check line printed); (2) hydra-AF on this plate under
the ARES fluid of `test/AF/flatplate-Tw/ks_kf_4000` (AF pairs 103 faces only; before, FUSS stopped at its first step with
"no exchange values"). On the builds before their refusals (an earlier version of the coupler, not repeated on this tree), (3)-(8) ran to the end, exit 0. (20) `[HYDRA-Ablation] coefficient-relaxation = 0.8` on this deck (MOSE and FUSS stage by stage) and (21) the
same with FUSS `time-scheme = RK2` (each solver its own stages, still `[HYDRA-Parameters] time-accurate = true`): no
under-relaxation in a time-accurate run; `test/coupled-307-n2stag` is the loose mode, where it is accepted.
`switch_time_accurate.sh` starts both decks loose (`[HYDRA-Parameters] time-accurate = false`, the factor 0.8
accepted, the solid's `vnn = 2.5e-7`: at the deck's 0.25 the solid's own first step takes the plate's leading-edge
cell out of its energy table), reads `input.ini` at every coupling step (`ini-diter = 1`) and writes
`time-accurate = true` into it during the run: each run stops at the first exchange after the reading that finds
the change, exit 1, with the text of (20) or (21) and a clause naming the change; before it, the first exchange
prints the warning of the factor (below), MOSE in physical time on its own step.
(32)-(36) the factor in the loose mode, where it is accepted: this deck with `[HYDRA-Parameters] time-accurate =
false`, the solid's `vnn = 2.5e-7`, three coupling steps; it runs to the end (exit 0) and prints one line
`[WARNING] hydra 307: [HYDRA-Ablation] coefficient-relaxation = 0.25000 while FUSS advances in physical time (...)`,
before the first report line, with (32) `[MOSE-Numerics] time-accurate = false` ("MOSE steady between the
exchanges") and (33) the deck's MOSE ("MOSE in physical time on its own step"), and none with (34) the factor 1 and
(35) no key; (36) with `[FUSS-Numerics] time-accurate = false` FUSS refuses its pyrolysis ("pyrolysis requires a
time-accurate run"): wherever the factor acts, a 307 face needs pyrolysis and so a solid in physical time.
(22)-(25) and (31) set one key of the coupled ablating wall each (`env-dump`, `wall-pressure-file`,
`coefficient-relaxation`, `handover-dump`; `stage-iterations = 5`, a valid count other than the default 30) in a copy
of the plate of `test/MF/flatplate-Tw/ks_kf_4000`, which has no 307 face: each is refused at setup with its text; the
control (26), the same copy without them, runs one coupling step.
(27), (28) `[HYDRA-Ablation] stage-iterations = -1` and `= 2.5` on this deck, one coupling step: refused at setup (one
integer `>= 0`); the controls: (29) `stage-iterations = 0` runs the step with one exchange per stage, its report line
without the iteration's counts, and (30) the deck as it is iterates the exchange, its report line ending with them.
`switch_mid_run.sh` is `switch_time_accurate.sh`'s twin for `env-dump`, which keeps one form of rows (a row per FUSS
step, or the rows of every stage): two runs of this deck with `env-dump` set (`ini-diter = 1`, the solid's `vnn =
2.5e-7`), one started with `time-accurate = false` and set to `true` during the run, one the other way; each stops at
the first exchange of the other kind, exit 1, with a text that names the two steps in the order of the change.
Its third run, without `env-dump`, ten coupling steps, sets `[HYDRA-IO] coupling-wall = false` at the same point: the
steps after the change make no exchange, and their report lines must end without the iteration's counts and count
no held face, both being those of the step that ends; its wall file raises the recovery enthalpy of three faces
above the wall's enthalpy, so that their coefficient is held at every exchange. Its fourth, in the loose mode (the
solid's `vnn = 2.5e-7`), ten coupling steps, sets `coefficient-relaxation` from 1 to 0.25 at the same point: hydra
reads the factor at setup only, so the run must go on with 1: exit 0, no warning of the factor, and on every report
line `max d(rhoeUeCH)/rhoeUeCH` equal to `max dC_raw/C` as printed.
Measured on this tree: the two runs of `switch_time_accurate.sh` and the first two of `switch_mid_run.sh` stop after
step 6 (`input.ini` is replaced once the report of step 5 has been read); the 36 legs of `refusals.sh`
pass, the third run of `switch_mid_run.sh` has the counts and `held 9` (3 faces at each of the 3 stages) on
steps 1-6 of 10, no counts and `held 0` on steps 7-10, and its fourth run the two changes equal on all 10 report
lines and no warning; each run of `switch_time_accurate.sh` prints the warning once, before its refusal.

## Shown red

Each item is a build or a deck with the defect it names, run on the version of the coupler where its gate was
added (this tree's coupler with one change, or an earlier version); the list is not repeated on this tree.

Builds with one line removed:

- without the hand-over to MOSE (`Ablation_To_MOSE` not called): (a) 1050 of 1050 differ, (b) 1.0 in the files and
  at every step, no partner blows; (c) still passes, as it must (FUSS's balance does not depend on MOSE);
- without the hand-over to FUSS (`Ablation_To_FUSS` not called): FUSS stops at the first step,
  `[ERROR] coupled ablating wall (307), bc.txt record 211: no exchange values (p_w = 0) at this step.`;
- without suction (MOSE's face closing instead when the solid draws gas in, as first built): every file-sampled gate
  passes, and the per-step mass check fails, 1.83 at worst, on the 35 steps with suction.

Gate (d) under `COUPLED307_SELFTEST=1` (2 faces, `(1 10 30 1 4) (1 11 30 1 4)`); (f) without the datum (3.9e-1);
P1 three ways (above).

On the stage-by-stage path with one exchange per stage (measured before the iteration was added;
`stage-iterations = 0` runs that step: this deck's 35 output files and 600 report lines are identical):

- FUSS without the stage-by-stage step's pyrolysis and ablating walls (its version before them): it stops in the first
  step, `the stage-by-stage coupled step (Shared_Step) does not take pyrolysis, ablating walls or mesh motion`;
- hydra-MF without the 307 exchange on this path (its version before): FUSS stops in the first step,
  `[ERROR] coupled ablating wall (307), bc.txt record 211: no exchange values (p_w = 0) at this step.`;
- without the hand-over to MOSE at every stage (only the one before the step): (a) 1050 of 1050 differ, (b) 1.0 in the
  files and at every step, no partner blows; (c)-(f) pass;
- MOSE's stage taken before FUSS's (its routine called first): (a)-(f) pass; (g) fails, 269872 of 270000 entries differ,
  150 at step 1 stage 1, where MOSE still holds the setup's hand-over (900 K, no mass flux);
- the hand-over made before FUSS's stage: (a) 1050 of 1050 differ on `T_w`, (g) 270000; at the first stage only: (a)
  1050, (g) 180000, the first at step 1 stage 2;
- the exchange to FUSS made after FUSS's stage, or the next stage's made before MOSE's stage: without the guard every
  item of `check.py` passes (the second also the per-stage replay); with it the run stops in its first step,
  `Gas_To_Solid: the exchange of the coupled ablating walls (307) for FUSS's stage 2 was called after 2 of FUSS's stages
  of the step and 1 of MOSE's` (after 1 and 0 for the second);
- the exchange to FUSS at the first stage only: every item of `check.py` passes; the per-stage replay fails (its dump
  check `every row of the dump has p_w > 0`: the later stages' rows are never written);
- the exchange to FUSS at its place but for the next stage: with a guard on the counts alone every item of `check.py`
  passes and the 35 output files equal the correct run's (the label picks only the dump's row, which `env-dump` would
  write past its last stage); with the stage index the run stops in its first step (`... for FUSS's stage 3 was called
  after 1 of FUSS's stages of the step and 1 of MOSE's`).

With the exchange iterated (the reds of the dump's row `k = 0` are in "The per-stage replay"):

- `stage-iterations = 1` in the deck: the run ends, exit 0, with one warning; 269998 of its 270000 face-stages are left
  at the cap and `|T_FUSS - T_w|/T_w` is left up to 0.138; (i) fails on 600 of 600 lines, (a)-(g) pass;
- a build whose test takes every face as converged at once: no face-stage at the cap, at most one retry of a
  face-stage, `|T_FUSS - T_w|/T_w` left up to 0.138; (i) fails (the residual above `seb-tol` on 600 of 600 lines),
  (a)-(g) pass;
- under MPI, a build in which each rank decides alone whether a stage is retried: the two four-rank runs of
  `test/mf-mpi/c307_1vN.sh` print no report line before the time limit stops them (120 s in that test; the correct
  runs print 600), its one-rank runs are the correct build's (35 output files, 0 differ);
- `refusals.sh` on builds with one deliberate change each: without one of the four refusals of (22)-(25), its leg fails and
  no other; without the refusal of (27)-(28), both fail; without its digits-only test, (27) fails ((28) is still
  refused: gfortran's read of `2.5` into an integer fails); the iteration forced on, (29) fails; forced off, (30)
  fails; no other leg fails in any of these four.

Later items:

- `refusals.sh` on the build before the refusal of (31) (`stage-iterations` without a 307 face accepted): (31)
  fails, exit 0, and no other leg.
- `switch_mid_run.sh` on the build before the counts were taken by the step's report: its third run (then without
  held faces) fails, the lines of steps 7-10 (no exchange) repeating the counts of step 6, and its first two pass.
- `switch_mid_run.sh` on the build before the held count was taken by the step's report: its third run fails on
  that count alone, steps 7-10 saying `held 9` as step 6, and its first two pass.
- `refusals.sh` on the build before the warning of the factor: (32) and (33) fail ("0 warning lines"), and no other
  leg. Builds each with one deliberate change of the warning, through `refusals.sh` and `switch_mid_run.sh`: printed
  whatever the factor, (34), (35) and the fourth run fail; printed at every exchange (3 lines), or with the two
  texts of the gas swapped, (32) and (33) fail; the factor read again at every exchange, the fourth run fails (4
  report lines with the changes apart, and the warning); nothing else fails in any of them.
- a build whose retries do not hand the trial wall temperature to the MOSE partners (each retry's coefficient taken
  again at the stage's wall temperature): FUSS answers every retry with the same wall temperature, at most 2 retries
  and `m min` 0 on all 600 lines; (i) fails on the trial reaching the coefficient alone (0 lines), here and on the
  type-1 deck, and every other gate passes; its 35 output files are those of `stage-iterations = 0`.

The same deck with ATLAS's `bc.txt` (the plate faces written as 307, the
bottom kept a 393 K wall), 50 steps (an earlier version of the coupler, not repeated on this tree): FUSS reads 150 records of 307 and every gate passes (suction on 15
steps).

**This case verifies the coupling, not the physics.** Below about 1500 K the equilibrium B' table's wall gas is
char-oxidation products (`h_w` about -3.5e6 J/kg), while a static wall consumes no char (`law = static`, so
`mdot_ch = 0`, and `h_w` is still read from the table, PATO's static-mesh rule): `h_r - h_w` is then large and positive
and the cold air "heats" the wall (`T_w` 1049 - 1235 K at the run's outputs, from 900 K). The adiabatic `h_r` moves `T_w`
by 2.7e-4 and `mdot` by 2.9e-5 at most at step 600: it differs from the uniform value by 2.6 J/kg at the median over
the faces and 647 J/kg at the leading edge, against `h_r - h_w` ~ 3.5e6 J/kg. The single-species MOSE air also has
no composition of its own to blow. And it must not run for long in either coupling mode: its 0.89 mm surface cells under `mdot_pg` ~ 0.15 - 1.7
kg/(m^2 s) put a gas Peclet number of 3 - 24 on the plate's top cells (estimated with an earlier version of the
coupler), where FUSS's open-face enthalpy at `T_w` cools the
leading-edge cell below its neighbours. The physical case is
`test/coupled-307-n2stag`.

Nor is the exchange stiff on these decks: the most negative slope `m = dT_FUSS/dT` of the iteration's last pair of
trials in a face-stage is -5.6e-4 here and -0.12 on the type-1 deck, far from the -1 below which one exchange per stage
would not settle
(`docs/user/input.md`). The gates show that the iteration converges (at most 4 retries to `seb-tol`), not what it does
to a stiff exchange.

**The iteration's bracket assumes `m < 1`.** Each face keeps the trials evaluated so far on either side of its root,
read from the sign of `f = T_FUSS - T_w`: `f > 0` puts the root above the trial, `f < 0` below, which holds while
FUSS's wall temperature rises more slowly than the trial (`m < 1`). Where `m > 1` the signs mean the other side: the
bracket closes away from the root, and its midpoint, taken when the secant leaves the bracket or stalls, keeps the
trials there, so a face-stage can stop at the cap far from the root. In an emulation of the update rules (kept outside
this tree; a curved
`T_FUSS` of slope 2 or 1.5 at the root, started 20 K below it, `seb-tol` 1e-8, cap 30) both stopped at the cap, 14.1
and 21.4 K from the root, where the secant without the bracket converges in 5 and 10 retries; started 20 K above, both
converge. No deck here reaches it, and no check here can make it happen. A run that did would show face-stages at the
cap (`capped`, and the cap's warning), which (i) fails; the report cannot show the slope itself (`m min` holds
negative slopes only), and one exchange per stage would not settle there either (a fixed-point step of slope above
1). On both decks no face-stage reaches the cap.
