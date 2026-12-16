# three-exchange

MOSE, ICE and a time-accurate IGLOO take each time step together, stage by stage (RK3 in MOSE and in ICE), on
`ice-exchange`'s box, with the same particles in both condensed solvers in unequal amounts: parcels like
`igloo-exchange`'s and `ice-exchange`'s drops side by side, the three-way exchange checked against the two-way exchange of their total mass (`check.py`).

| | |
|---|---|
| gas | N2 at 101325 Pa, 400 K, at rest; 20 x 20 x 1 cells of 5 mm, periodic in x, symmetry planes elsewhere (`ice-exchange`'s `INPUT/` and `MESH/`) |
| ICE | phase `drop` (`ice-exchange`'s phase `part` under another name, `INPUT/drop-*`): one MK family, uniform, 0.3 of the gas mass, d = 20 um, 1 m/s along x, 300 K, first-order reconstruction, RK3 |
| IGLOO | phase `part`: one parcel per cell centre (`INPUT/part-population.txt`, written by `igloo-exchange`'s `make_population.py` from `[igloo-exchange]` of `input.ini`), 0.2 of the gas mass, the same particles |
| models | Stokes drag (`C_d = 24/Re`) and Stokes heat (`Nu = 2`) in both, 1000 kg/m3, 4184 J/(kg K), emissivity 0 |
| schedule | 200 coupling steps of one MOSE iteration, one ICE iteration and IGLOO's stages; MOSE's step binds (3.7e-6 s; the step of the three 2.3e-4 s) |

**Why one oracle.** ICE's drag time `8 rho_m R_p / (3 rho_g C_d slip)` with `C_d = 24/Re`, `Re = 2 rho_g R_p slip/mu`,
and IGLOO's drag rate `pi/8 C_d d Re mu / m_p` are both `18 mu / (rho_m d^2)`; ICE's heat per drop `2 Nu k pi R_p` is
IGLOO's `Nu k pi d`. With the same particles in the same gas the two phases keep the same speed and temperature, and the
gas sees their sum: `igloo-exchange`'s two-way equations with `M = M_ICE + M_IGLOO`, `N = N_ICE + N_IGLOO`. Unequal
particles (half the diameter in IGLOO) would leave that oracle by 23 % in the gas speed. The same rates on the same
gas also keep ICE's force on the gas over IGLOO's at `M_ICE/M_IGLOO` in every step, which a solver handed the gas of
another stage breaks. The two loadings differ: with equal ones, MOSE taking one solver's source in the other's slot of
its residual would leave every number the same.

Over the run (t = 7.5e-4 s) the gas gains 0.222 m/s and cools by about 35 K, the drops warm by about 12 K.

| Claim | Tolerance |
|---|---|
| P0 the same particles: ICE's diameter, speed and temperature vs IGLOO's population; the loadings differ (`M_ICE/M_IGLOO` = 1.5) | 1e-12; 0.25 from 1 |
| R0 the schedule: `MOSE, ICE and IGLOO share each time step, stage by stage (3 stages)` | |
| S0, S1 the first step speeds the gas up and cools it; both solvers hand it that sign | sign |
| C0 each step: ICE's force on the gas over IGLOO's vs `M_ICE/M_IGLOO` | 1e-10 |
| A1 each step's momentum gain vs `(F_ICE + F_IGLOO) dt` of the report; the run's vs the oracle | 1e-10; 1e-7 |
| A2 the run's energy gain vs `sum (Q_ICE + Q_IGLOO) dt`; vs the oracle | 1e-11; 1e-7 |
| A5 the gas's and the drops' temperature changes vs the oracle | 1e-7 |
| A3 the gas gains at least 0.05 v0 and cools by at least 1 K; A4 the gas stays uniform | ; 1e-10 |
| B1 momentum of gas + ICE + IGLOO over the run, of (M_ICE + M_IGLOO) v0 | 1e-12 |
| B2 energy of gas + ICE + IGLOO over the run, of the condensed phases' change | 1e-11 |
| K the clocks: MOSE's and ICE's last residual rows, IGLOO's population, vs the report's end | 1e-9; 1e-12 |

The books are the three solvers' own states: MOSE's gas (the report's `gas-momentum`, `gas-energy`), ICE's field files
(`INPUT/drop-ic.tec`, `OUTPUT/drop-field.tec`) and IGLOO's parcels in flight (`igloo-parcels`). No mass moves, so each
energy is compared as a change on its own datum.
