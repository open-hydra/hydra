# Drop Evaporation

**Cases:** `test/MI2/validation/evap-box` (with `cases/igloo-evap`, `igloo-evap-sa`), `test/MI2/cases/gas-fraction`

Two questions are answered here. Does each drop evaporate as its model says, in the gas the coupler hands it? And
does the drop see the vapour that is already in that gas?

---

## Every drop against an independent integration

Four streams of 20 µm water drops at 320 K enter quiescent N2 at 350 K and 1 atm in a closed box. Stokes drag,
Ranz–Marshall heat transfer and the CEM evaporation model with the Langmuir–Knudsen interface act on them; each drop
stops within half a millimetre and evaporates in place.

`check_reference.py` integrates the same drop equations again, with its own adaptive Dormand–Prince integrator
(relative tolerance $10^{-11}$). It rebuilds the gas properties from the input tables and samples the gas exactly as
IGLOO does. The far field of the evaporation is the vapour fraction of the gas around the drop. It compares:

| Row | What | Result (`evap-box`) |
|---|---|---|
| E | each stream's stop point and its temperature at burnout | positions to the six printed digits; $T$ 331.265530 K in both |
| S | every printed sample (113 and 126), paired by drop mass | worst residual 1.2 and 1.6 print budgets (allowed 2 and 10) |
| Q | the wet-bulb plateau against its closed-form balance | within $1.6\times10^{-5}$ K beyond the reference's own lag |
| C | the sampling clock | within $4.7\times10^{-7}$ s |
| G | the source field and the Eulerian integrals against the parcels | mass, momentum and energy to the ten printed digits; $\sum n_p V$ to $1.8\times10^{-8}$ |

Two sweeps are judged: the first, in the uniform initial gas, and the last, in the gas of the last MOSE iteration,
which by then holds the vapour of the earlier sweeps. The same check runs on three more boxes: time-accurate
(`igloo-evap`), with the gas sampled at second order (`igloo-evap-ord2`), and with a RANS gas (`igloo-evap-sa`). All
four pass, with burnout temperatures within $2\times10^{-5}$ K of the reference.

## The vapour already in the gas

A drop must stop evaporating when the gas around it is saturated. `gas-fraction` sets the initial gas composition
cell by cell, at the vapour pressure of the drops' liquid:

| Gas around the drops | ICE: H2O handed to the gas | IGLOO |
|---|---|---|
| dry | $2.29\times10^{-8}$ kg | – |
| half saturated | $1.14\times10^{-8}$ kg | – |
| 1.001 times saturated | none | none |

A coupler that ignored the local gas would evaporate the drops at the same rate in all three. At saturation the
drops do not evaporate at all, in either solver.

---

## Running the cases

```bash
test/MI2/validation/evap-box/check.sh      # four boxes and their reference checks, about 10 minutes
test/MI2/run.sh gas-fraction
```

The model the reference integrates, and its tolerances, are described in `test/MI2/validation/evap-box/REFERENCE.md`.
