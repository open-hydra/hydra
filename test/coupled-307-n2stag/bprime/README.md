# Equilibrium B′ table of `test/coupled-307-n2stag`

`bprime_tacot_n2.uniformT.dat` holds TACOT pyrolysis gas and carbon char under a pure N₂ edge at 101325 Pa, in PATO's
5-column layout `p B'g B'c T h_w` (SI). It has 1 pressure × 30 B′g × 200 T = 6000 rows, with T uniform from 300 to 4000
K (18.593 K steps), after the two header lines `FUSS_Lib_Bprime` reads (`// kind: equilibrium`, `// axes: p Bprime-g
T`). `generate.py` copies it into the case's `INPUT/` and names it on the 307 record. md5
`3812baf7e187f859a29d8d8651865387`.

## How it was made (PATO 3.1 / OpenFOAM 7, PATO's mutation++)

```bash
bprime/run.sh <scratch-dir>      # createBprimeTable + FUSS's assemble_uniform_T.py, then cmp with this file
```

This is the procedure of FUSS `test/pyrolysis/ablation/tables/README.md` (the Ablation Test Case 2.x table): the rows
come from createBprimeTable's uniform-T scans, not from its own log-B′c table, whose rows jump across the plateaus (15.7
K of `T_w` in ATC 2.2 there). `createBprimeTable.inputs` is FUSS's file with two changes: `tableName`, and the edge,
pure N₂ (`z_e[N] 1`, `z_e[O] 0` in place of Earth air's 0.767082 / 0.232918). The pyrolysis elements `z_pg` are those of
ATC 2.x. A rerun of `run.sh` reproduced the file byte for byte (51 s).

## Where the char is static

The case's 307 faces run `law = static`: they blow the pyrolysis gas and consume no char (`B′c = ṁ_c = ṡ = 0`, FUSS
`docs/user/input.md`). The table agrees where `B′c` sits at createBprimeTable's floor `minBc = 1e-5`, which also covers
equilibrium carbon deposition (a negative `B′c`, from createBprimeTable's own Cantera equilibrium). The last tabulated T at the floor:

| B′g | ≥ 0.2 | 0.17 | 0.13–0.15 | 0.1 | 0.032 | 0.01 | 0.001 |
|---|---|---|---|---|---|---|---|
| last floor T [K] | 2735.7–3274.9 | 2698.5 | 2661.3–2679.9 | 2605.5 | 2401.0 | 2215.1 | 1917.6 |

At every B′g the char is static up to 1917.6 K, and for B′g ≥ 0.1 up to 2605.5 K. At 2500 K `B′c` reaches at most 2.1e-3
(B′g 0.01; 1.6e-3 at 0.032, 7.2e-4 at 0.001). The design's radiative-equilibrium wall (1636.7 K, `generate.py`) is below
every floor exit. `generate.py` refuses a design above 2500 K. From 3703 K some rows hold `B′c = maxBc =
100` (sublimation; outside the case).

## Check: `h_w` → `h_N₂(T)` as B′g → 0

`h_w` of the B′g = 0.001 rows against pure N₂ of the case gas (`gas/n2stag-gas.yaml`, Cantera 3.1.0):

| T [K] | `h_w` [J/kg] | `h_N₂` [J/kg] | Δ [J/kg] |
|---|---|---|---|
| 300.0 | −5.30435e3 | 1.92335e3 | −7.2e3 |
| 1006.5 | 7.72541e5 | 7.73831e5 | −1.3e3 |
| 2010.5 | 2.02245e6 | 2.01583e6 | +6.6e3 |

The edge is pure N₂ and the table's datum is the gas's (formation enthalpies, `enthalpy-datum = 0`). Δ is
the pyrolysis gas's share, B′g/(1 + B′g) ≈ 1e-3 of its enthalpy difference to N₂ (about −7e6 J/kg at 300 K). At 2010.5 K
it also carries B′c = 8.6e-5 of carbon.
