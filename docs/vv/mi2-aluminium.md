# Aluminium Combustion

**Cases:** `test/MI2/cases/ice-al`, `igloo-al`, `igloo-al-keep`, `gas-fraction`

Liquid aluminium burns with the steam of the gas, $2\,\mathrm{Al} + 3\,\mathrm{H_2O} \rightarrow
\mathrm{Al_2O_3} + 3\,\mathrm{H_2}$, on the Beckstead law. Each kg of metal makes 1.8894 kg of alumina, which is
condensed: it is not a species of the gas. Where it goes depends on the setup, and each route has its own case:

| Case | Burning phase | Where the alumina goes |
|---|---|---|
| `ice-al` | ICE | born as new drops in a second ICE family |
| `igloo-al` | IGLOO | 0.2 stays on the drop and is left as a residue parcel at burnout; the rest is born in ICE |
| `igloo-al-keep` | IGLOO, no ICE | all of it stays on the drop (`share = 1`) and becomes an oxide parcel at burnout |

In all three the burning rate is $K_{burn}\,X$, with $X = 0.6\,X_{H_2O}$ the oxidiser mole fraction of the gas
around the drop. The gas is N2, steam and H2 at 2791 K in a closed box.

---

## The books close across the solvers

The checks add what every phase holds at the end, gas, ICE field and IGLOO residues, and compare it with what was
injected or present at the start. None of them uses the coupler's own accounting.

| Check | `ice-al` | `igloo-al` | `igloo-al-keep` |
|---|---|---|---|
| Alumina generated vs 1.8894 × aluminium burnt | $3.2\times10^{-13}$ | $3.0\times10^{-10}$ | each residue within $7\times10^{-6}$ (printed diameter) |
| H2O consumed by the gas vs the reaction | $1.1\times10^{-7}$ | $2.5\times10^{-8}$ | $8.9\times10^{-8}$ |
| H2 produced vs the reaction | $2.2\times10^{-8}$ | $1.1\times10^{-7}$ | $2.0\times10^{-7}$ |
| Momentum | $1.4\times10^{-14}$ | $7.1\times10^{-5}$ | $4.3\times10^{-4}$ |
| Energy | $3.1\times10^{-10}$ | $3.9\times10^{-10}$ ¹ | $3.8\times10^{-10}$ ¹ |
| Number of drops born vs mass / drop size | exact | $5.4\times10^{-16}$ | – |

¹ Relative to the gas's total energy: the energy the burning exchanges is small beside it.

The species figures are the seven digits of the run log. The momentum of the IGLOO cases is bounded by the residue
parcels, whose final speed is that of the gas; the check allows for it. In `ice-al` the new drops are born with the
burning drops' velocity and temperature, to $10^{-15}$.

## No oxidiser, no burning

The same aluminium injected into a gas of N2 alone has $X = 0$. In `gas-fraction` it does not burn, in ICE or in
IGLOO: no H2 is made and no H2O consumed. A burning law that ignored the gas, as a fixed oxidiser fraction would,
would burn it at full rate and make hydrogen out of steam that is not there.

When a reaction asks more of a species than a cell holds, the coupler scales the whole reaction down, so the gas never
receives products made from missing oxidiser; above `[MI2-Coupling] shortage-limit` the run stops
(`floor-guard`).

---

## Running the cases

```bash
test/MI2/run.sh ice-al igloo-al igloo-al-keep gas-fraction floor-guard
```
