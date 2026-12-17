# pyrolysis-wall-inlet

A pyrolysing fuel wall (MOSE `504`) loaded with IGLOO's phase injects it: on the cells whose section gives
`part-krho` (a particle inlet `401` in `part-bc.txt`) the coupler hands IGLOO the gas mass flow the wall blows,
MOSE's `bc%g_gsi` times the face-cell area, and its blowing velocity, `bc%u_face` = `g_gsi/rho_wall` along the normal
into the gas; IGLOO injects `krho/(1 - krho_tot)` times that flow at `kV` times that velocity (`check.sh`, `judge.py`).

| | |
|---|---|
| mesh | a column 2 x 6 mm, 8 x 12 cells, one layer of 0.5 mm (`MESH/mesh.tec`, `make_mesh.py`): face 3 the wall, face 4 the outflow (extrapolation), faces 1 and 2 symmetry planes |
| gas | JPL-Lagrangian-20micron's calorically perfect gas (cp 1070, gamma 1.4, Sutherland), 101325 Pa, at rest, at the wall temperature of the closed form, 840.1919025119898 K |
| wall | HTPB, qrad 1e6 W/m2, binder volume fraction 0.9, in two patches of the same fuel: `[fuel-part]` (i 1-4) with `part-krho` 0.2, `part-kV` 0.8, `part-kT` 1, `part-dp` 10 um; `[fuel-bare]` (i 5-8) without them |
| particles | `part`, 4004.62 kg/m3, 1380 J/(kg K), Chang drag, JAXA3 heat |
| MOSE | laminar, RK2, local time stepping, CFL 0.5 (the numerics of MOSE's `2D/viscous/ablating-wall`) |

The column at rest, isothermal at the wall temperature, conducts no heat into the wall: the wall's balance is
`0.9 q_HTPB(Tw) = qrad`, whose root `Tw` gives the blown flux `g = 0.9 mdot_HTPB(Tw)` = 0.5038767305942239 kg/(s m2)
and keeps the column a steady state of the wall (MOSE's own test checks it within 1e-3 after 4000 iterations).
`judge.py` computes the root apart (the HTPB constants of MOSE's `Lib_GSI.f90`, bisection) and checks the stored initial
field against it.

| Leg | Schedule | What it shows |
|---|---|---|
| `first` | one sweep before any gas iteration (`MOSE-iter = 0`) | the hand-off on the initial field, which hydra-MI2 evaluates before the sweep: the closed form itself |
| `steady` | the deck: two sweeps, after 400 and 800 iterations, IGLOO's sources in the gas | the hand-off of a running column, against MOSE's wall file of the same run |
| `inert` | qrad 0, the gas at 8 K, two sweeps after 20 and 40 iterations | the HTPB law underflows to 0 below about 9 K: MOSE takes the surface as inert, the coupler hands 0, IGLOO injects nothing, the run goes on |

| Claim | Tolerance | Measured (sprop2, ifx 2023.1) |
|---|---|---|
| deck: 401 with krho/(1 - krho) and kV of `input.ini` on `[fuel-part]` only; 504 with qrad and the binder fraction on all 8 cells; the initial temperature the root | 1e-15; 1e-15; 1e-12 | 0 |
| wall: mdot = 0.9 x the HTPB law at the Tw MOSE reports | 1e-9 | 2.2e-16 |
| (a) the report `igloo-inlet-mdot` counts the 4 cells of `[fuel-part]` and equals SUM(mdot x area) of MOSE's wall file: `first`, `steady` | 1e-12, 1e-9 | 0, 8.5e-12 |
| (a) every report against the closed form g x SUM(area): `first`, `steady` | 1e-11, 1e-3 | 8.4e-16, 1.0e-4 |
| (b) the parcels of IGLOO's injection file carry krho/(1 - krho) x the report, in all and per cell (9 printed digits) | 1e-8 | `first` 2.0e-9; `steady` 3.0e-10 in all, 2.8e-9 per cell |
| (c) each parcel's first velocity is kV x mdot/rho_w along the normal (the oracle at `first`, the wall file at `steady`) | 5e-7 m/s + 1e-9 \|u\| | 2.0e-7, 1.1e-7 m/s |
| (d) every parcel starts in a cell of `[fuel-part]`, every such cell injects; none of `[fuel-bare]` does | exact | |
| (e) `inert`: mdot 0 in the wall file, every report 0 with n = 4, every parcel mdot 0 at rest, GAME OVER | exact | |

In the `steady` leg the handed flux is that of MOSE's last flux evaluation (its last Runge-Kutta stage), the wall file
that of the state after the last update: hence the 1e-9 there.

What `inert` does not reach: a `504` under `equations = euler` stops MOSE at set-up ('Viscous wall BCs assigned with
Eulerian model'), and no sweep comes before MOSE's first flux evaluation (hydra-MI2 evaluates the gas first,
`Evaluate_Gas_Once`), so `bc%g_gsi` is never handed at its default 0. A negative qrad does not make the HTPB surface
inert: it still blows.

Not covered by this coupling: ICE is not handed the wall's gas flow, and the heat that brings the particles to the
wall temperature is not in MOSE's wall balance.

`INPUT/` is written by ATLAS GPB, BCB and ICB from `input.ini` and `MESH/mesh.tec` (`regen_case.sh <case> <scratch> GPB
BCB ICB` reproduces it byte for byte) with an ATLAS whose BCB writes the 401 of a `504` section with `<phase>-krho` and
the binder volume fraction as the last field of the `504` record (ATLAS branch `feat/gsi504-dispersed-phase`); the run
needs a MOSE that reads that field and sets `bc%g_gsi` and `bc%u_face` on a `504` (MOSE branch
`feat/gsi504-dispersed-phase`). Neither is on their `main` on 2026-12-17.
