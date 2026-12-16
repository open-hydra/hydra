# igloo-exchange

MOSE and a time-accurate IGLOO take each time step together, stage by stage (MOSE's RK3), on `ice-exchange`'s box: the
twin of `ice-exchange` with IGLOO, the same drag and heat laws, the two-way exchange checked against an oracle
(`check.py`).

| | |
|---|---|
| gas | N2 at 101325 Pa, 400 K, at rest; 20 x 20 x 1 cells of 5 mm, periodic in x, symmetry planes elsewhere (`ice-exchange`'s `INPUT/` and `MESH/`) |
| parcels | one per cell centre (`INPUT/part-population.txt`, `make_population.py .`; `material x y z u v w T d N`): 0.3 of the gas mass, d = 20 um, 1000 kg/m3, 4184 J/(kg K), 1 m/s along x, 300 K |
| models | Stokes drag (`C_d = 24/Re`) and Stokes heat (`Nu = 2`), as `ice-exchange` |
| schedule | 200 coupling steps of one MOSE iteration and IGLOO's stages; MOSE's step binds (3.7e-6 s, IGLOO offers 3.0e-4 s) |

With the properties of the initial gas, tau = rho_p d^2 / (18 mu) = 9.989e-4 s, phi = 0.3; tau_T = rho_p d^2 c_p /
(6 Nu k) = 4.337e-3 s, phi_T = M c_p / (m_g c_v) = 1.680. With these held constant the slip would decay as
`exp(-(1 + phi) t/tau)` and the temperature difference as `exp(-(1 + phi_T) t/tau_T)` towards
`T_eq = (T_g + phi_T T_p)/(1 + phi_T)` = 337.3 K; no claim uses these forms. Over the run (t = 7.48e-4 s) the gas
gains 0.142 m/s and cools by 22.7 K, the parcels warm by 13.5 K, and mu and k of the gas fall by 4 % and 5 %; the drag
work also heats the gas. `check.py` integrates the two-way equations (drag, heat, the drag work) with mu, k and e(T)
from the gas tables (RK4, 32 substeps per step of the run, converged to 3e-13) and compares the run with them within
1e-7, above the difference RK3 at MOSE's step makes (2.8e-9).

| Claim | Tolerance | Expected (derivation) |
|---|---|---|
| S0 the first step speeds the gas up (parcels faster than the gas) | sign | gain > 0, IGLOO hands Fx > 0 |
| S1 the first step cools the gas (parcels colder than the gas) | sign | change < 0, IGLOO hands Q < 0 |
| A0 the last step's relaxation time, between the oracle's at the step's two ends | 1e-9 | inside (the gas of IGLOO's last stage) |
| A1 each step's momentum gain vs `F dt` of the report | 1e-10 | round-off |
| A1 the run's momentum gain vs the oracle | 1e-7 | 2.8e-9 (RK3 at MOSE's step) |
| A2 the run's energy gain vs `sum Q dt` | 1e-11 | round-off (FLINT v2.1.1, below) |
| A2 the run's energy gain vs the oracle | 1e-7 | 4.6e-10 |
| A5 the gas's temperature change, the parcels', vs the oracle | 1e-7 | 4.6e-10, 4.6e-10 |
| A3 the gas gains at least 0.05 v0 and cools by at least 1 K | | 0.142 v0, 22.7 K |
| A4 the gas stays uniform | 1e-10 | |
| B0 IGLOO's parcels at the start (`igloo-parcels`) vs the population file: mass, momentum | 1e-12 | |
| B1 the parcels' mass constant; momentum of gas + parcels over the run and in each step, of M v0 | 1e-14; 1e-13 | round-off |
| B2 energy of gas + parcels over the run and in each step, of the parcels' change | 1e-11; 1e-9 | round-off |

The energy books: MOSE keeps primitive variables and returns to them after each stage through FLINT's e -> T, which
in FLINT v2.1.1 is the exact inverse of the tabulated energy (the bin whose node energies bracket e, one division):
the books hold to the round-off of the box's sums, at most 2.4e-12 of the run's exchange and 5.6e-10 of a step's.
FLINT v2.1.0's Newton loop, which stopped on 1e-6 of |e|, left up to (1 - s/c_v)^2 = 2.8e-9 of each stage's change
in the gas energy: these tolerances need v2.1.1.

The population's header may also carry a `group` column after `material`
(`material group x y z u v w T d N`) for a material with several groups; without it every parcel is in group 1 of
its material. `check.py` reads either header.
