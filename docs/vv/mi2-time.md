# Time Accuracy, Steady Runs and Restarts

**Cases:** `test/MI2/cases/shared-step`, `ice-burnout-steady`, `restart`

A time-accurate `hydra-MI2` run advances MOSE and ICE together: one time step for both, ICE first, then MOSE over the
same step with ICE's exchange of that step. With the same RK2 or RK3 in both, the step is taken stage by stage. A
steady run hands every transfer as a rate. These cases check that the time-accurate scheme has its order and is
conservative, that a steady answer does not depend on the steps taken to reach it, and that a restart goes on exactly
as the run in one go.

---

## First order in time

`shared-step` takes the drag-and-heat box of [Gas–Particle Exchange](mi2-exchange.md) and runs it to the same end
time with a step, its half and its quarter. The slip between drops and gas has an exact decay,
$\exp(-(1+\phi)\,t/\tau)$ with $\phi$ the mass loading, against which the error is measured:

| Quantity | Error at $\Delta t$ | at $\Delta t/2$ | at $\Delta t/4$ | Ratios |
|---|---|---|---|---|
| Slip, drag only (vs exact) | $8.69\times10^{-4}$ | $4.34\times10^{-4}$ | $2.17\times10^{-4}$ | 2.002, 2.001 |
| Slip, drag and heat (successive differences) | $2.95\times10^{-4}$ | $1.47\times10^{-4}$ | – | 2.004 |
| Drop temperature (successive differences) | $3.27\times10^{-3}$ | $1.63\times10^{-3}$ | – | 2.002 |

The error halves with the step: first order, as designed. Gas and drop momentum together are conserved to
$10^{-14}$ in every run.

## Second and third order, stage by stage

The same box with RK2 or RK3 in both solvers, so that they take each step stage by stage. The exact decay is no longer
a usable reference (it holds to about $3\times10^{-8}$, below what these schemes reach), so the error is measured by
the differences of successive runs, which shrink by $2^p$:

| Scheme | Quantity | Difference $\Delta t \to \Delta t/2$ | $\Delta t/2 \to \Delta t/4$ | Ratio | Order |
|---|---|---|---|---|---|
| RK2 | Slip, drag only | $5.98\times10^{-7}$ | $1.49\times10^{-7}$ | 4.007 | 2 |
| RK2 | Slip, drag and heat | $5.96\times10^{-7}$ | $1.49\times10^{-7}$ | 4.007 | 2 |
| RK2 | Drop temperature | $3.24\times10^{-6}$ | $8.10\times10^{-7}$ | 4.004 | 2 |
| RK3 | Slip, drag only | $7.26\times10^{-10}$ | $9.06\times10^{-11}$ | 8.01 | 3 |
| RK3 | Slip, drag and heat | $7.34\times10^{-10}$ | $9.46\times10^{-11}$ | 7.76 | 3 |
| RK3 | Drop temperature | $2.15\times10^{-9}$ | $2.92\times10^{-10}$ | 7.36 | 3 |

Momentum is conserved to $10^{-15}$. The books hold as with euler: the cloud in half the box to $2.1\times10^{-10}$
(energy); the cloud that burns out, its remnant handed to the gas in the last stage, to $1.6\times10^{-9}$ (RK2) and
$9.1\times10^{-10}$ (RK3); the aluminium to $7.0\times10^{-11}$ (energy) and $2.1\times10^{-14}$ (alumina born).

## Heavy loads

The coupled step must stay stable when the drops outweigh the gas. With 1 µm drops carrying 0.5 to 20 times the
mass of the gas, the gas speeds up towards the equilibrium velocity and never passes it, with forward Euler and with
RK3:

| Drop mass / gas mass | 0.5 | 1.5 | 5 | 20 |
|---|---|---|---|---|
| Gas velocity after one step, fraction of equilibrium (Euler) | 1.000 | 1.000 | 0.899 | 0.807 |
| The same, RK3 | 0.741 | 0.827 | 0.835 | 0.792 |
| Largest value over the run | 1.000 | 1.000 | 1.000 | 1.000 |

The step limit that guarantees this accounts for the gas's own relaxation, which is faster than the drops' when the
load is heavy.

## Conservation in harder settings

| Setting | What is checked | Worst error |
|---|---|---|
| The cloud in half the box (waves, empty cells) | mass, momentum, energy of gas and drops | $2.1\times10^{-10}$ |
| The cloud burns out, its remnant removed | the gas ends with everything the cloud held | $9.2\times10^{-10}$ (energy) |
| Aluminium burning into alumina drops | alumina born; H2O, H2; momentum; energy | $1.1\times10^{-7}$ (printed species) |

## Steady answers do not depend on the step

`ice-burnout-steady` burns drops out in a nozzle, MOSE and ICE both in pseudo-time. Run as given and with ICE's CFL
halved, every cell-centred value of every output field agrees within $6.2\times10^{-14}$ of its peak. A coupler that
handed amounts instead of rates would make the converged field depend on ICE's local steps.

## Restarts

`restart` stops runs partway (also with `kill -9`) and restarts them. The restarted MOSE + ICE runs end with every
value of every field equal to the run in one go, and the residual histories match row by row. `shared-step` does the
same for the time-accurate scheme, with euler and with RK3 stage by stage: the restarted fields have the same bytes. A restart that cannot be continued
exactly stops and says how to proceed.

---

## Running the cases

```bash
test/MI2/run.sh shared-step ice-burnout-steady restart
```
