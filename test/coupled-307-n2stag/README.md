# test/coupled-307-n2stag: hot nitrogen on a static TACOT plate

This case exercises hydra-MF's coupled ablating wall (FUSS 307 ↔ a blowing MOSE 103) on a physical stagnation flow.
hydra runs it in the loose coupling mode: FUSS is time-accurate on its own step, and MOSE runs pseudo-time iterations
between couplings. The case is planar and keeps half the domain, with x along the wall from the symmetry line.

**Gates named below**, each defined where its own script prints it:
- `P3` (`regen_refs.sh`): the adiabatic reference run's recovery enthalpy h(T_1 mean) against the inflow's total
  enthalpy h_0, reported with a 1e-3 bound.
- `G1` (`replay.py`): a standalone FUSS fed the coupled run's env-dump reproduces every FUSS output byte for byte.
- `G2`, `G2-net`, `G2-L1` (`check.py`, `g2l1.py`): the interface's mass and energy-conservation/enthalpy-consistency
  identities of a coupled run.
- `G5` (`replay.py`): FUSS alone at the last-step environment (the `CS1` run) against the coupled run's own
  stagnation-face history; reported, not gated.
- `CS1` (`replay.py`): the solid deck with every 307 face retyped 306, held at the coupled run's last exchange
  values, that `G5` compares against.
- `G6` (`g6.py`): the coupling-convergence comparison of runs that differ only in (FUSS-iter, MOSE-iter).
- `G7` (`check.py`): the plate's surface energy balance and B'_pg identity.
- `P2` (`check.py`): the h_r round trip between `plate-seb.txt` and the wall-file.

## The case

- **Gas** (MOSE block 1). The block is 0.05 × 0.05 m with 40 × 100 cells, uniform in x and geometric in y from
  Δy₁ = 1e-5 m (ratio 1.058456).
  - The inflow (404) is pure N₂ at static 4000 K with the mass flux ρ_E V = 8.535 kg/(m² s) downwards (ρ_E at
    101325 Pa, V = 100 m/s). The speed is then a result: 98.4–99.7 m/s in the inlet row of cells of the steady
    field (`ref/gas-ic.steady.tec.gz`), at 101.4–102.2 kPa. Not 408: see the design choices below.
  - The outlet (406) is at 101325 Pa, the symmetry line (300) is at x = 0, and the coupled wall 103 is at y = 0.
  - The gas is N₂ CO C₂H₂ H₂ CH₄ H₂O CO₂ C₂H₄ C₆H₆ H C₁₀H₈: frozen, laminar, with transport and mixture-averaged
    diffusion from the tables (`gas/README.md`). The ten species beside N₂ are those the equilibrium of the blown gas
    needs to follow FUSS's TACOT gas.
- **Plate** (FUSS block 2). The block is 0.05 × 0.02 m with 40 × 60 cells, graded to 5e-5 m at the surface.
  - It is TACOT under the type-2 gas closure (the tables of FUSS's `ATC2-chemistryOff-type2`), at 300 K at the start.
  - Its pore pressure starts at the largest p_w FUSS is handed (`p-init = p-wall`), so the plate does not breathe in
    at start-up.
  - It still draws gas in near the stagnation point until pyrolysis takes over. That is the physical through-flow of
    a permeable plate under the 1.06-kPa fall along the wall of the p_w it is handed (below), reported, not a
    defect.
  - The top face is 307, with T_inf 300 K and the N₂ B′ table (`bprime/README.md`). The other faces are 301 (q = 0) and
    300 (symmetry).
- **Coupling.** The 307 faces blow TACOT's pyrolysis elements in equilibrium at their own wall temperature
  (`[MOSE-Coupled-Wall] pyrolysis-gas-file`, `gas/pyrolysis-gas.dat`; `gas/README.md`). `generate.py --fixed-ypg` gives
  the deck that blows the 2000-K composition at every T_w instead (`gas/pyrolysis_gas.py`).
  - `h_r` comes per face from the adiabatic run (`ref/plate-ablation-wall.adiabatic.dat`), with each face's edge
    composition in its y columns.
  - `enthalpy-datum` is 0: the thermo is NASA-7, in the formation datum of the B′ table.
  - **The p_w FUSS is handed is fixed in time.**
    - It is the adiabatic run's wall pressure per face, `ref/plate-wall-pressure.adiabatic.dat` (`[HYDRA-Ablation]
      wall-pressure-file`), 101502–102564 Pa from the outlet end to the stagnation face (one snapshot of an
      oscillating field, below).
    - This stops the plate from breathing with MOSE's p_w. At a stagnation point the wall pressure is physically
      nearly constant: the mean wall p of the standalone MOSE runs (below) moves by 1.7e-4 between the 300-K wall
      and the adiabatic one (3.1e-4 between the two snapshots of `ref/`).
  - **The coefficient handed FUSS is under-relaxed:** C = C_last + 0.25 (C_MOSE − C_last) from the second
    coupling on (`coefficient-relaxation = 0.25`). hydra's report line prints the raw jump as `max dC_raw/C`, which
    `g6.py` gates.
    - hydra warns of it in one line at the first exchange: FUSS advances in physical time, the relaxed coefficient
      lags MOSE's while it changes, so the wall history of the transient is not the physical one; a steady state is
      not affected. Here that history is measured against its limit: T_w(2 s) converges in k/N (below), at 0.25 in
      every run. `check.py` requires the line once, before the first report line (shown on a run of 3 couplings: once;
      the check fails on copies of that run without the line, with it twice, and with the deck's factor at 1).
  - `generate.py --live-pw` and `--omega 1` give the deck without the remedies above: that is the red case below.
- **Initial gas.** The steady run with the wall at 300 K (`ref/gas-ic.steady.tec.gz`), started from the similarity
  solution (below).

The design, a planar stagnation correlation printed by `generate.py` (sizing only), at β = 3200 1/s (below):
- edge state: ρ_e 0.08535 kg/m³, μ_e 1.0175e-4 Pa s, Pr_e 0.6995, β 3200 1/s;
- boundary layer: δ 6.104e-4 m, ρ_e u_e C_H0 0.1177 kg/(m² s);
- enthalpy and flux: h_0 4.646581e6 J/kg, cold-wall flux 5.4688e5 W/m²;
- radiative-equilibrium T_w 1636.7 K (ε 0.9).

## The gas alone

From standalone MOSE runs of this deck (`generate.py --mose`), with an earlier version of MOSE; not repeated on this
tree:
- **β.** At the boundary-layer edge β = u/x = −dv/dy, and V/(L/2) and V/H are both off.
  - With the 404 inlet it is 3124–3160 1/s (u/x at x 3.125 mm, y 3.02 mm; 3124 on the 300-K wall, 3160 on the
    adiabatic one). With 408 it was 3180–3270 (y 2–5 mm).
  - `generate.py` and the IC rebuild use 3200. The gates take the measured β.
- **The similarity solution.** `similarity.py` solves the real-gas planar Lees–Dorodnitsyn equations on MOSE's N₂
  tables: (C f'')' + f f'' + T/T_e − f'² = 0, (C/Pr g')' + f g' = 0. Its `selftest` checks Hiemenz to 1e-5.
  - At β 3200 and p_e 102585 Pa, ρ_e u_e C_H0 = q_w/(h_e − h_w) is 0.1211 (T_w 300 K), 0.1196 (1000), 0.1191 (1500),
    0.1188 (2000) and 0.1188 (2500) kg/(m² s).
  - MOSE's mean q_w at 300 K (`ref/`) is 5.5669e5 W/m², against the similarity solution's 5.5581e5 at the run's own β
    (3124) and p_e: +0.16 %. On the 408 deck it was 5.60e5, uniform in x to 0.2 %.
- **The steady run is slow and rings.** Near the wall the local time step is acoustic-limited (diffusion number ~4e-3
  per iteration), so the thermal layer relaxes over ~1e4 iterations. The residual says nothing here.
  - MUSCL with minmod oscillates at the stagnation wall with a period of ~190 iterations.
  - With the inlet 408 the oscillation stays within ±200–320 Pa on the adiabatic wall but grows in pseudo-time on
    every isothermal wall: ±350 Pa → ±1.3 kPa over 20000 iterations at 300 K, ±0.6 → ±2.6 kPa at 1000 K. The density
    residual climbs 20–30× from its minimum near 3000–8000 iterations.
  - With the inlet 404 it decays: ±633 → ±105 Pa over 10000 iterations at 1000 K, residual 3.2e-5.
  - The mean state is the same with either inlet.
- **A wall-temperature change needs ~1e4 iterations of gas.** After a 300 → 1000 K wall step, q_w is half the
  similarity's value 8000 iterations later. With N MOSE iterations per coupling, the gas lags the wall by ~1e4/N
  couplings [inferred]. That lag is one leg of the instability below.
- **The isothermal runs (404).** Walls at 1000, 1500, 2000 and 2500 K, 20000 iterations each from the similarity
  solution.
  - ρ_e u_e C_H0 = q_w/(h_e − h_w) is 0.11926, 0.11872, 0.11844 and 0.11835 kg/(m² s), from MOSE's mean q_w
    (G (T_1 − T_w)_mean over the last 10000 iterations, G = k(T_w)/(Δy₁/2)).
  - These are +0.47 % to +0.73 % above the similarity solution at each run's own β (3132–3147 1/s) and p_e.
  - The snapshots lie within 0.8 % of the means. With 408 they scattered from −8 % to +25 %.
- **MOSE's local pseudo-time step sees the species that are absent** (`Mod_dt.f90`: the largest mixture-averaged
  diffusivity of every species, present or not, `Dmax = max(Dmax, maxval(Dm))`).
  - D of H atoms in N₂ is large, so with H among the species the step is 0.5–5.4 % smaller (median 1.5 %, 2 % at the
    wall) than on the five species N₂ CO C₂H₂ H₂ CH₄.
  - The steady state is the same, but the pseudo-time path is not: the adiabatic run's wall-p oscillation decays to
    218 Pa half peak-to-peak by 20000 iterations, against 95 Pa on the five species.
  - In the loose coupling, N iterations per coupling advance ~2 % less pseudo-time at the wall.
  - C₁₀H₈ diffuses more slowly than H, so it leaves the step alone: 300 iterations with and without it from one
    state agree to ≤ 2.5e-14 of each field's scale.

## The references (`ref/`, `regen_refs.sh`)

`regen_refs.sh` rebuilds the three files of `ref/` with a standalone MOSE and compares them with the committed ones.
- It starts each run from the similarity solution and rebuilds it once more after the pressure has relaxed. The
  second rebuild matters because the stagnant gas at the wall follows p isentropically, about 8.6e-3 K/Pa.
- Both runs (the steady 300-K wall, then the adiabatic wall) take 20000 iterations; the boundary layer relaxes with an
  e-fold of ~7500.
- It judges both runs by means over the last 2000 iterations of probes taken every 10 iterations.
- The gates are: both runs settled; the steady q_w within 1 % of the similarity solution at the measured β; P3 on
  h(T_1 mean). Each run also prints its oscillation's decay.
- The installed wall-file is one sample of the oscillation, so its stagnation h_r is up to ~1e-3 off h_0.
  `regen_refs.sh` prints that offset.

The committed files come from an earlier version of MOSE (standalone, 2 threads, 32 min): steady settled 4.4e-4;
steady q_w 5.5679e5 W/m², +0.20 % from the similarity solution at β 3123; adiabatic settled 1.7e-7, β 3167; P3
+1.4e-4. A later version of MOSE, at 1 and at 2 threads, gave three files equal to each other value for value, and
equal to the committed ones at round-off: h_r by at most 2.1e-8 J/kg (4.6e-15 relative), p_w by at most 1.2e-10 Pa
(1.1e-15 relative), the field by at most 1.9e-10 absolute. `regen_refs.sh`'s own comparison at 1e-12 relative fails
the field and the wall-file there (on near-zero numbers), so the committed files were kept.

## Running the gate

```bash
python3 generate.py <dir> --env-dump env-dump.dat     # the gate: (5, 100), 800 couplings; needs ref/
cd <dir> && ls INPUT/*phase.txt > filelist.txt && mkdir -p bin OUTPUT && cp $HYDRADIR/bin/hydra_MF bin/hydra-MF
ulimit -s unlimited; OMP_NUM_THREADS=1 ./bin/hydra-MF > run.log 2>&1
python3 <case>/check.py <dir> --t-end 2                          # G2-net and the rest
python3 <case>/replay.py <dir> --fuss <FUSS-nolto>                # G1 (and CS1); FUSS_GATE_SELFTEST=1 for its red
python3 <case>/replay.py <dir> --fuss <FUSS-nolto> --only dense   # then:
python3 <case>/g2l1.py <dir>                                      # G2-L1
```

FUSS sets its own step (vnn 0.25 on the 5e-5 m surface cell): on the gate run below, 4.29e-4 s at the first step,
5.41e-4 s the median, 6.06e-4 s at most. hydra's loose loop runs exactly N-coupling couplings, so 2 s at k = 5 took
724 couplings there (FUSS step 3619); the gate and the G6 runs use 800 at k = 5, 2000 at k = 2 and 4000 at k = 1. `<FUSS-nolto>` is `replay.py --build-fuss`'s: FUSS at hydra's commit with
hydra's flags. G6 compares runs that differ only in (k, N):

```bash
python3 <case>/g6.py <run_5_50> <run_5_100> <run_2_50> --red <run_5_5> --test <run_1_50> --t-end 2
```

`g6.py` gates smooth convergence in k/N (consecutive slopes within 10 %; not a first-order test: below), a decoupled
red (held on ≥ half its couplings) and, with `--test`, a held-out run inside the fit's prediction band (measured
(1, 50) outside it: below). It prints the per-step proxy. `check.py` gates the 1500–2500 K window only from `--t-end
30`.

## The gate run on this tree

`generate.py <dir> --env-dump env-dump.dat` (k = 5, N = 100, 800 couplings, eleven species), run with this tree's
hydra-MF (gfortran 12, Release, one thread) built against FUSS's branch `worktree-porous-pyrolysis` and MOSE's branch
`feat/coupled-ablating-wall` (`docs/getting-started/installation.md`; MOSE's sources as on that branch but for
comments); `check.py <dir> --t-end 2`, then `replay.py` with the FUSS of `replay.py --build-fuss`:
- **The run:** exit 0, 800 report lines; FUSS took 4000 steps to t = 2.193 s; one warning line, the factor's.
- **G2 wiring:** 9 wall files × 40 faces, `T_w` and `mdot` of every FUSS face equal its partner's on all 360.
- **G2 mass:** Σ ṁA of the faces against the partners, 0 relative in every file and at every one of the 800 steps.
- **G2-net:** 563 suction-free steps, from step 238 (t 0.70 s); 3.92e2–1.098e4 J/kg, the largest at step 238, under
  the bound 1.4e4: PASS. Suction on the other 237 steps (up to 32 faces), up to 4.13e7 J/kg there (reported).
- **G2's exact arithmetic:** at the 7 wall-file steps where every partner blows, MOSE's energy recomputed from the
  faces 5.0e-16 relative, FUSS's 3.9e-16 (≤ 1e-12).
- **G7:** 640 rows of `plate-seb.txt`, |F|/max|term| 9.49e-9 (≤ 1e-7), the B'_pg identity 0 (≤ 1e-14).
- **P2:** 0 of 40 faces differ. **The wall-pressure identity:** 0 of 160000 env-dump rows (40 faces × 4000 steps).
- **The run checks:** the coefficient held on 0 of 800 steps; the warning once, before the first report line; in
  the last file 40 of 40 faces emit gas and 40 of 40 partners blow.
- **T_w(2 s):** 993.8–1250.6 K over the 40 faces; 1218.17 K at the stagnation face (1, 1, 60, 1, 4), ṁ_pg
  1.553e-2 kg/(m² s). The 1500–2500 K window is reported only, as below 30 s.
- **G1:** the standalone FUSS fed the env-dump reproduces the coupled run's FUSS outputs byte for byte: the field and
  wall files at the 10 times both wrote, `bc306-state.dat`, `darcy.txt` (4000 rows), `energy-budget.txt`,
  `residual-history.dat`, `seb.txt`. Under `FUSS_GATE_SELFTEST=1` (the first step's coefficient of the stagnation face
  1e-12 relative off) it fails: its run ends 9.8e-15 s after the dump's end time, so none of its field and wall
  files falls at a time the coupled run wrote, and the five other files differ.
- **G5** (reported): CS1 is 13.2 % hotter than the coupled stagnation face at 0.25 s and 1.6 % at 2.19 s.

The numbers of the next section come from the runs that set the gates, with an earlier version of the coupler; this
run's differ from them: T_w(2 s) at the stagnation face is 1218.17 K here, 1220.76 K there; the G2-net maximum
1.098e4 J/kg here, 1.106e4 there.

## The runs that set the gates

The rest of this section comes from the runs that set these gates, with an earlier version of the coupler; not
repeated on this tree.

**The convergence family** (one thread each, on the case's gas without C₁₀H₈; with it, T_w(2 s) at the gate was
1220.764 K against 1220.716 K without):

| (k, N) | k/N | wall time | T_w(2 s), stagnation face | below (1, 50): a lower bound on the k/N error | faces at 2 s (spread) |
|---|---|---|---|---|---|
| (5, 50) | 0.10 | 4336 s | 1151.8 K | 116.2 K (9.2 %) | 949.8–1186.5 K (236.7 K) |
| (5, 100), the gate | 0.05 | 8226 s | 1220.7 K | 47.3 K (3.7 %) | 998.6–1253.0 K (254.4 K) |
| (2, 50) | 0.04 | 10058 s | 1235.6 K | 32.4 K (2.6 %) | 1010.1–1267.2 K (257.1 K) |
| (1, 50), held out | 0.02 | 18239 s | 1268.0 K | | 1036.2–1297.3 K (261.2 K) |
| (5, 5), the red | 1 | 1207 s | 1132.9 K | | 812.8–1254.4 K (441.6 K) |

- **G6 PASS** (`g6.py` on (5, 50), (5, 100), (2, 50), `--red` (5, 5)): consecutive slopes −1493.3 and −1377.5 K per
  unit k/N, 7.7 % apart (≤ 10 %); the least-squares intercept T∞ 1290.8 K; the red holds C on 799 of 800 couplings.
- **T∞ = 1290.8 K is an underestimate, and so is every "RUNs X % below T_inf" that `g6.py` prints:** (1, 50) lies
  5.0 K above the line.
- **The held-out test, (1, 50), FAILs** (`--test`): predicted 1263.0 K, band 1261.5–1266.1 K (the lines through
  consecutive runs, widened by the fit's largest residual, 0.56 K); measured 1268.0 K, +5.0 K, 1.9 K above the band.
  - **Not first order over the measured range, k/N 0.02–0.1:** the slopes −1377.5, −1493.3 and −1617.7 K per unit k/N
    (the last from (2, 50) to (1, 50)) each come 7.7 % steeper than the last (`g6.py`'s measure). The three fit runs
    alone could not show it, since G6's 10 % slope check passes such a sequence: it gates smooth convergence, not first
    order.
  - **The gate's k/N error, model-free:** (5, 100) sits 47.3 K (3.7 %) below (1, 50), a lower bound.
- **The gate is (5, 100)**, `generate.py`'s default (800 couplings).
  - A near tie on error × time: with the line's T∞, 55.2 K × 10058 s = 5.55e5 K s for (2, 50) against 70.1 K × 8226 s
    = 5.77e5 for (5, 100), ≈ 4 % apart (the line's figures, underestimates both). (5, 100) is 18 % cheaper in wall
    time.
- **The per-step proxy.** The raw proxy ≤ 1 % passes from 1 s for N/k ≥ 20. Before that, faces turning from suction to
  blowing dominate it, because MOSE's wall gas then swaps between N₂ and pyrolysis gas.
- **The 1500–2500 K window cannot be met at 2 s.** It is the radiative-equilibrium design (1637 K), which the plate
  reaches only in the 30-s run.

**G2 energy.** `check.py` gates the interface's mismatch per kilogram, |E_F − E_M| / |Σ ṁ A| from hydra's report, on
the coupling steps where no face sucks.
- **Why not the report's own `rel`.** The report's `rel` = |E_F − E_M| / max(|E_F|, |E_M|) cannot be gated here. h of
  the pyrolysis gas crosses 0 near 1350 K in the formation datum, and E_F < 0 < E_M on most steps, so `rel` sat at
  0.9–2 with the fixed composition. It is bounded by 2 whatever the gas.
- **Why suction steps are reported, not gated.** A sucking face loses MOSE's cell gas (N₂), which FUSS takes in as its
  own pyrolysis gas. Up to 1.2e7–2.2e7 J/kg there, whatever the blown composition.
- **Exact check of the arithmetic.** MOSE's E_M, recomputed from the wall files with the table interpolated as MOSE
  does, agrees to ≤ 5.2e-16 on every run.

**G2 per face.** Per suction-free coupling step, per 307 face i, h_F = FUSS's h_g(p_w, T_w) (`INPUT/plate-gas.dat` as
its `Gas_State` reads it) and h_M = MOSE's h(T_w, y_pg(T_w)) + enthalpy-datum, weighted by ṁA (A the MOSE partner's
area, as hydra's report):
- **G2-net** = |Σ ṁA (h_F − h_M)| / Σ ṁA, energy conservation: hydra's report gives it at every step (`check.py`);
- **G2-L1** = Σ ṁA |h_F − h_M| / Σ ṁA, enthalpy consistency: faces of opposite sign cannot cancel. It needs the faces
  at every step, and hydra writes them only every `coupling-diter` = 100 couplings (its wall files).

**The G2-L1 procedure:**
1. the hydra run, with `--env-dump` (as every gate run);
2. `python3 replay.py RUN --fuss FUSS --only dense`: G1's deck with `[FUSS-IO] sol-diter = 1` and `sol-overwrite =
   true`, so FUSS's `seb.txt` holds every face's T_w and ṁ_pg after every step (FUSS of hydra's commit with hydra's
   flags: `replay.py --build-fuss`). Its check: every `seb.txt` row of the coupled run is a row of the dense one;
3. `python3 g2l1.py RUN`: the per-step net, L1 over all steps, and L1 split at the faces' mass-weighted T_w, T_mw <
   1000 K ("early") and ≥ 1000 K ("late").
- **The proof, at every step:** the faces' Σ ṁA h_F and Σ ṁA h_M equal the report's E_F and E_M, and their difference
  its E_F − E_M, to ≤ 1.3e-15 of Σ |ṁA h| on every replayed run (round-off). The net as a ratio agrees to
  5e-10 only: hydra prints the mass with 10 digits.
- `check.py` checks the same per-face decomposition exactly at the wall-file steps: E_F ≤ 5.8e-16 and E_M ≤ 5.7e-16
  on every run. Its red: h_g read at the plate zone's `pw` column, which is not a pressure (1.8e-7), misses E_F by
  39–89 %.

**FUSS's gas table sets G2's early maximum, on any species set.**
- FUSS's ATC2 `gas.dat` is PATO 3.1's TACOT `gasProperties` interpolated linearly onto 1-K rows. PATO's table has
  25-K nodes (200–3975 K), five pressure levels and h_g to 4 digits ("Interpolation is linear"); every gas.dat row
  equals it to 3e-11 J/kg. So FUSS matches PATO by construction.
- Between the 25-K nodes the equilibrium enthalpy of the pyrolysis gas bows above the chord by up to 9.9e3 J/kg (938 K;
  2.9e3–9.9e3 at 875–1025 K, where the composition changes fastest).
- At the nodes the full C/H/O set's equilibrium (nasa_gas.yaml) sits 1.2e4 J/kg above PATO's values at 875 K, 3.1e3 at
  1000 K. Together: up to 1.94e4 J/kg at 935 K.
- The 11 species follow the full set within 1.1e2 J/kg there, so every run's early suction-free steps, at T_mw
  900–925 K, carry this gap: their early maxima were 1.10e4–1.22e4 J/kg on every coupled run, on 10 or 11 species.
- Per 0.1-s window on the 10-species (5, 50) run (J/kg; selected windows):

| t [s] | T_mw [K] | max net | max L1 |
|---|---|---|---|
| 0.94–1.0 | 901–922 | 1.22e4 | 1.22e4 |
| 1.0–1.1 | 923–952 | 1.09e4 | 1.09e4 |
| 1.1–1.2 | 953–977 | 9.6e3 | 9.6e3 |
| 1.2–1.3 | 978–999 | 8.4e3 | 8.4e3 |
| 1.3–1.4 | 1000–1019 | 7.7e3 | 7.8e3 |
| 1.4–1.5 | 1020–1036 | 5.7e3 | 6.4e3 |
| 1.9–2.0 | 1094–1106 | 1.3e3 | 4.7e3 |
| 2.2–2.24 | 1129–1132 | 4.3e3 | 7.9e3 |

  The bump region, 900–1000 K, is why L1 is split at T_mw = 1000 K.

**The measured G2** (J/kg; the largest over the suction-free steps, its step's T_mw in brackets):

| run | G2-net, all steps | G2-L1, all steps | G2-L1, T_mw < 1000 K | G2-L1, T_mw ≥ 1000 K |
|---|---|---|---|---|
| 11 sp, (5, 100), the gate | 1.106e4 (919 K) | 1.106e4 (919 K) | 1.106e4 | 8.02e3 (1004 K) |
| 11 sp, (5, 100), pure H₂ (the red) | 1.417e7 (1162 K) | 1.417e7 | 1.276e7 | 1.417e7 |
| 10 sp, (5, 100) (the L1 red) | 2.279e4 (1197 K) | 2.383e4 (1197 K) | 1.106e4 | 2.383e4 |
| 10 sp, (5, 50) | 1.221e4 (902 K) | 1.221e4 (902 K) | 1.221e4 | 7.86e3 (1133 K) |
| 10 sp, (2, 50) | 2.690e4 (1210 K) | 2.718e4 (1210 K) | 1.102e4 | 2.718e4 |
| 10 sp, (1, 50) | 3.302e4 (1238 K) | 3.305e4 (1238 K) | 1.115e4 | 3.305e4 |
| 10 sp, (5, 5), decoupled | 8.81e3 (898 K) | 1.472e4 (1057 K) | 9.32e3 | 1.472e4 |

**The bounds**, from the 11-species gate run, 1.2 × each maximum rounded up to two significant digits:
- **G2-net: 1.4e4 J/kg**, every suction-free step (`check.py`). The gate's largest was 1.1057e4 (step 249, t 0.73 s,
  faces 850–1053 K): 1.2 × 1.1057e4 = 1.3268e4, rounded up to 1.4e4.
- **G2-L1: 1.4e4 J/kg**, every suction-free step (`g2l1.py`), the same arithmetic on the same step.
- **One bound over all steps.** The 10-species gas at the gate reaches 2.3825e4 = 1.70 × 1.4e4. A bound on the late
  window alone would have been 1.2 × 8.0200e3 → 9.7e3; it is printed, not gated.
- **The reds:**
  - the pure-H₂ file at the gate fails G2-net and every L1 variant by ×877 or more (1.23e7–1.42e7 J/kg at every
    suction-free step);
  - the 10-species gas at the gate fails G2-L1 by ×1.70 and G2-net by ×1.63, at its last step (faces 1016–1272 K; its
    gap to FUSS's h_g is −1.8e4 J/kg at 1210 K and −4.2e4 at 1270 K, where the 11 species' is +4.9e3).
- **That gate run passed both:** G1 byte for byte over 4000 FUSS steps (its 1e-12 selftest FAILs, as it must); G2's
  exact arithmetic E_F 2.6e-16, E_M 3.6e-16; G7 9.5e-9; P2 0 of 40; the wall-pressure identity 0 of 160000; held 0 of
  800; every face blowing at the end. G5, reported: CS1 13.7 % hotter at 0.25 s, 1.7 % at 2.19 s.
- On the 10-species family the run at (5, 50) passes both (its hottest face reaches 1211 K at its last step), and the
  decoupled (5, 5) passes G2-net but not G2-L1 (×1.05): its faces spread over 825–1264 K and cancel in the net.

**The blown gas against T_w** (10 species against the five N₂ CO C₂H₂ H₂ CH₄; 2-s runs, one thread):

| gas | run | suction-free steps | \|E_F − E_M\| / \|Σ ṁ A\| [J/kg] | held | T_w(2 s), stagnation face |
|---|---|---|---|---|---|
| 10 species | (5, 50), the table | 483 from t = 0.94 s | 29 .. 1.22e4 (the largest at the first step) | 0 | 1151.8 K |
| 10 species | (5, 50), pure H₂ (G2's red) | 480 from t = 0.94 s | 1.23e7 .. 1.37e7 | 0 | 1148.1 K |
| 5 species | (5, 50), the table | 450 from t = 1.03 s | 32 .. 6.55e5 | 6 | 1201.1 K |
| 5 species | (5, 5), the table | 608 from t = 0.57 s | 53 .. 2.96e5 | 799 (decoupled) | 1260.1 K |
| 5 species | (5, 100), the fixed composition | 542 from t = 0.76 s | 3.41e6 .. 4.22e6 | 0 | 1273.9 K |
| 5 species | (5, 50), pure H₂ | 448 from t = 1.03 s | 1.23e7 .. 1.37e7 | 6 | 1201.4 K |

- **The gas moves the wall: T_w(2 s) falls by 49 K (−4.1 %) from 5 to 10 species at (5, 50).** The blown gas's
  composition sets MOSE's wall gas, hence k_wall and q_w (`Wall_Gas_State`). At ~1000 K the 10-species equilibrium
  holds CH₄, H₂O and CO₂ where the 5-species one held H₂, so k_wall is lower [inferred]. The pseudo-time step is also
  ~2 % smaller at the wall (above), which lengthens the coupling's lag a little.
- On five species the table could not reach FUSS's enthalpy below 900 K or at 1250–1600 K (`gas/README.md`).
- With the fixed composition and the remedies, on five species: G1 byte for byte over 4000 FUSS steps, G2 mass 0
  relative, G7 ≤ 1e-8, P2 0 of 40, the wall-pressure identity on 160000 dump rows; G5 (reported): CS1 17.5 % hotter at
  0.25 s and 2.2 % at 2.23 s; suction on faces i 1–20 at 0.29 s, every face blowing from ~1.1 s.

**The coupled run without the remedies (the red case).** hydra-MF's loose coupling does not give a physical run on
the 408 deck with a live p_w and an unrelaxed coefficient:
- **(5, 50).**
  - T_w is jagged from face to face (691–903 K at 0.11 s).
  - 15–29 of the 40 faces suck in every coupling, and up to 22 are held.
  - `max dC/C` reaches 621.
- **(5, 5).** FUSS stops in coupling 6, with the energy below its table.
- **(5, 500).** T_w still moves 16–22 % per coupling at coupling 20.
- **Type 1 (no Darcy).** A period-2 oscillation grows.

There are three mechanisms:
- **The thermal lag.** After N iterations MOSE's q_w answers a change of T_w through the first cell's conductance, not
  the layer's, so the loop gain is ≈ 1–2.
- **The sampling.** Each coupling reads one sample of the oscillation above (with 408; the 404 inlet removes its source).
- **The breathing.** The plate's pores follow the p_w they are handed.

On the 404 deck, still with a live p_w and an unrelaxed coefficient:
- **(5, 50), 200 couplings to 0.585 s.**
  - G1 passes byte for byte (1000 FUSS steps), and its 1e-12 selftest fails, as it must. G2 mass (0 relative), G7
    (9.9e-9) and P2 pass.
  - Half the faces still suck. C is held on 173 of 200 couplings, and the stagnation face is at 1033 K and sucking at
    0.5 s.
- **Type 1.** It grows to coupling ~21 and then decays (dC/C 2.1 → 0.35 by coupling 40).
- **So the breathing loop is the leg the remedies cure**, by handing FUSS a p_w that does not breathe.

**Limits of the checks.** G2-L1 needs the dense replay; L1 in hydra's report line (`MF_Lib_Ablation.f90`) would make
it unnecessary. The report prints the mass with 10 digits; with 16, the net as a ratio could be checked at round-off
too.

## Design choices, each measured

From the runs that set the gates, with an earlier version of the coupler; not repeated on this tree:
- **The inlet is 404 (mass flux and T fixed), not 408 (velocity and T fixed).** With 408 the stagnation wall's acoustic
  oscillation grows in pseudo-time on every isothermal wall, and a run never converges. With 404 it decays, and the mean
  state is unchanged: T_1 − T_w at 1000 K is 33.64 K against 33.86 K; β is 3131 1/s against 3157, because the inflow
  speed is now a result. A parallel deck confirms the same.
- **40 cells in x, not 80.** FUSS's type-2 Darcy solve takes sweeps per step that grow as NI² on the 2-D plate: 2342 at
  80, 614 at 40, 158 at 20 (one thread). The 2-s gate took ~14 h at 80 and ~1.7 h at 40 there. The x resolution has no
  fixed criterion.
- **The gas comes from a yaml of its own** (`gas/README.md`). GPB's species route drops C₂H₂ without a message.
- **The blown composition is the equilibrium at T_w** (`gas/pyrolysis-gas.dat`), not a fixed estimate, which misses
  TACOT's oxygen and carbon (`gas/README.md`).
- **The gas has eleven species, not five.** On the five the blown gas differed from FUSS's by up to 3.3e6 J/kg below
  900 K and ±3.9e5 J/kg at 1250–1600 K (no H₂O, CO₂ or aromatics). With H₂O, CO₂, C₂H₄, C₆H₆ and H the gap was at most
  6.9e4 J/kg over 300–2000 K; with C₁₀H₈ as well it is at most 3.7e4 J/kg, at 1625 K (`gas/README.md`). MOSE pays ×1.29
  per iteration for ten species against five and ×1.11 for eleven against ten (medians of side-by-side pairs).

## Files

| file | what |
|---|---|
| `generate.py` | writes the hydra-MF deck, or with `--mose 302:T` / `--mose 502:A:T` a standalone MOSE deck on the same gas mesh |
| `check.py` | the gates of a coupled run (G2, G7, P2, the wall-pressure identity, the run checks; T_w and ṁ_pg of the stagnation face at t_end) |
| `regen_refs.sh` | rebuilds `ref/` (the steady 302 run and the adiabatic run + `tools/hr_producer.py`), gates them (steady q_w against `similarity.py`, adiabatic settled, P3) and compares them with the committed files; `--install` only when every check passes |
| `similarity.py` | the real-gas stagnation similarity solution: `selftest`, `qw` (q_w and ρ_e u_e C_H0 at given T_w), `ic` (a MOSE initial field with that boundary layer) |
| `g6.py` | G6, the coupling-convergence comparison of runs with different (FUSS-iter, MOSE-iter), and the held-out test |
| `replay.py` | G1 (FUSS standalone fed the coupled run's env-dump, byte for byte), the CS1 run of G5, and the dense replay G2-L1 reads (`--only dense`); `--stages`: the same identity for a run on hydra-MF's stage-by-stage path (`test/coupled-307/README.md`, "The per-stage replay") |
| `g2l1.py` | G2-net and G2-L1 at every coupling step, from the dense replay, with the proof that its faces sum to hydra's report |
| `gas/` | the GPB deck and the tables of the gas, `make_gas_yaml.py`; the blown gas: `pyrolysis-gas.dat` (hydra `tools/pyrolysis_gas_table.py`) and, for `--fixed-ypg`, `pyrolysis_gas.py` (`gas/README.md`) |
| `bprime/` | the N₂ B′ table, its createBprimeTable inputs and `run.sh` (`bprime/README.md`) |
| `ref/` | `gas-ic.steady.tec.gz`, `plate-ablation-wall.adiabatic.dat`, `plate-wall-pressure.adiabatic.dat` (all three from `regen_refs.sh`) |
