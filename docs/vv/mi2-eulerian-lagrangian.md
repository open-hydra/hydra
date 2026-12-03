# Eulerian and Lagrangian Agreement

**Cases:** `test/MI2/cases/twins`, `test/MI2/validation/vortex-cloud`

`hydra-MI2` can carry the same material in ICE (Eulerian moments) or in IGLOO (Lagrangian parcels). The two solvers
share the physics but not the numerics, so the same problem run through both is a strong cross-check: an error in
one is very unlikely to be reproduced in the other.

---

## Burning twins

`twins` burns one material, defined by one set of constants, once in an ICE box and once in an IGLOO box. Each run
first meets its own closed forms (see [Gas–Particle Exchange](mi2-exchange.md)); then the two are compared on what
does not depend on how the drops are represented:

- the **energy the gas receives per kg burnt**, which follows from the reaction and the material's enthalpy;
- the **constant of the burning law**: ICE's from the rate of one drop, IGLOO's from the diameters of its parcels in
  a run stopped inside the burn.

| Burning law | Energy per kg, ICE | Energy per kg, IGLOO | Law constant, ICE | Law constant, IGLOO |
|---|---|---|---|---|
| `direct` | 1 007 740.900000 J/kg | 1 007 740.900000 J/kg | $9.8029\times10^{-8}$ m²/s | $9.8041\times10^{-8}$ m²/s |
| `Beckstead` | 1 007 740.900000 J/kg | 1 007 740.900000 J/kg | $6.9500\times10^{-7}$ | $6.9500\times10^{-7}$ |
| `Beckstead` with burnout | 1 007 740.900000 J/kg | 1 007 740.900000 J/kg | – | – |

The energies agree to $10^{-13}$. The Beckstead constants agree to $7\times10^{-7}$, the seven digits IGLOO prints
of a diameter. The `direct` constants differ by $1.2\times10^{-4}$, which is the Ranz–Marshall correction of the
parcels' small slip ($Nu$ slightly above 2), allowed for in the check.

## Vortex cloud

A cloud released at the gas velocity into a frozen solid-body vortex, with Stokes drag and one diameter, has an exact
solution: every particle moves as $z(t) = C(t)\,z_0$, so the cloud turns by $\arg C$, lagging the gas, and dilates by
$|C|$. ICE and IGLOO each solve it over a quarter turn of the gas, at Stokes numbers from 0.01 to 10.

| St | $\lvert C\rvert$ exact | ICE error | IGLOO error | lag exact [rad] | ICE error | IGLOO error |
|---|---|---|---|---|---|---|
| 0.01 | 1.015723 | $-3.0\times10^{-4}$ | $-1.9\times10^{-8}$ | 0.000310 | $+2.2\times10^{-3}$ | $+2.5\times10^{-9}$ |
| 0.1 | 1.151551 | $-5.6\times10^{-4}$ | $-1.6\times10^{-9}$ | 0.025864 | $+1.6\times10^{-3}$ | $-2.8\times10^{-10}$ |
| 1 | 1.617416 | $-7.3\times10^{-4}$ | $+1.1\times10^{-8}$ | 0.345426 | $+3.4\times10^{-4}$ | $-2.5\times10^{-9}$ |
| 10 | 1.828830 | $-6.0\times10^{-4}$ | $-8.7\times10^{-9}$ | 0.538470 | $+1.4\times10^{-4}$ | $+2.0\times10^{-9}$ |

IGLOO integrates each trajectory, so it reproduces the exact map to the ODE tolerance. ICE solves for moments on a
96 × 96 grid, so its error is the grid's: below $10^{-3}$ in dilation over the whole range of Stokes numbers. Its mass
is conserved to $4\times10^{-7}$.

<figure markdown>
  --8<-- "docs/vv/images/vortex-cloud-profile.svg"
  <figcaption>Particle density at a quarter turn, along the ray through the exact centroid: ICE, IGLOO and the exact
  solution.</figcaption>
</figure>

---

## Running the cases

```bash
test/MI2/run.sh twins
python3 test/MI2/validation/vortex-cloud/compare.py --check     # about 3 minutes; see its README.md
```
