# Verification & Validation

Hydra contributes no physics of its own. MOSE, FUSS, GROOT, ARES, ICE and IGLOO each solve their own equations and each carry their own V&V suite; what Hydra adds is the **coupling** — the exchange of state between solvers inside one executable, and the iteration that drives them to a consistent solution.

This section therefore verifies the coupling, not the solvers.

<div class="grid cards" markdown>

-   :material-thermometer-lines:{ .lg .middle } __Conjugate Flat Plate__

    ---

    A laminar boundary layer over a conducting plate heated from below, where the interface temperature is produced by the coupling rather than prescribed. Run through both coupled executables and compared with an analytical correlation.

    [:octicons-arrow-right-24: Conjugate flat plate](conjugate-flat-plate.md)

</div>

### Gas and condensed phases (`hydra-MI2`)

MOSE (gas), ICE (Eulerian drops) and IGLOO (Lagrangian parcels) exchange mass, momentum and energy. Every case below
is checked against closed forms, an independent integration, an exact solution or published data, never against the
coupler's own bookkeeping alone.

<div class="grid cards" markdown>

-   :material-swap-horizontal:{ .lg .middle } __Gas–Particle Exchange__

    ---

    Drag, heat, burning and evaporation in closed boxes, against closed forms and the first law.

    [:octicons-arrow-right-24: Exchange](mi2-exchange.md)

-   :material-call-split:{ .lg .middle } __Eulerian and Lagrangian Agreement__

    ---

    One burning material in ICE and in IGLOO; a particle cloud in a vortex against its exact solution.

    [:octicons-arrow-right-24: ICE and IGLOO](mi2-eulerian-lagrangian.md)

-   :material-water-outline:{ .lg .middle } __Drop Evaporation__

    ---

    Every drop against an independent integration; no evaporation into a saturated gas.

    [:octicons-arrow-right-24: Evaporation](mi2-evaporation.md)

-   :material-fire:{ .lg .middle } __Aluminium Combustion__

    ---

    Aluminium burning with steam into alumina, the books closed across the three solvers.

    [:octicons-arrow-right-24: Aluminium](mi2-aluminium.md)

-   :material-clock-outline:{ .lg .middle } __Time Accuracy, Steady Runs and Restarts__

    ---

    First order in time, stable under heavy loads; steady answers independent of the step; exact restarts.

    [:octicons-arrow-right-24: Time](mi2-time.md)

-   :material-rocket-launch-outline:{ .lg .middle } __JPL Nozzle__

    ---

    Two-phase flow in a converging–diverging nozzle against Chang et al.; alumina freezing, ICE against IGLOO.

    [:octicons-arrow-right-24: JPL nozzle](mi2-jpl-nozzle.md)

</div>

---

## What is verified here

Three things, in increasing order of strength:

**Interface continuity.** Each side of a coupled interface computes its own wall state. Where the two sides must agree, they are checked against each other — this is the coupling's core invariant.

**Physical response.** The coupled solution is compared against an independent analytical reference over a parameter sweep wide enough to span the limiting regimes, so the check is a trend rather than a single point.

**Solver-agnosticism.** The coupling layer is instantiated once per solver pair (`src/app/MF`, `src/app/AF`). Running the same physical problem through both pairs cross-verifies the instantiations against each other. This check exists only at the Hydra level; no single-solver suite can perform it.

---

## Scope

| Level | Covered by |
|---|---|
| Interface exchange, coupling loop, coupled executables | this section |
| Fluid and solid physics, numerics, turbulence, radiation | the solver suites below |
| Parallel efficiency of the coupled run | [Parallel Execution](../user/parallel.md) |
| Which checks to run against which change | [Testing](../development/testing.md) |
| Gas–condensed-phase coupling of `hydra-MI2` | this section; every case in [Testing](../development/testing.md#hydra-mi2) |

Solver-level verification lives in the solver repositories:
[MOSE](https://open-hydra.github.io/MOSE/vv/) ·
[FUSS](https://open-hydra.github.io/FUSS/vv/) ·
[ARES](https://open-hydra.github.io/ARES/vv/) ·
[GROOT](https://open-hydra.github.io/GROOT/vv/) ·
[ICE](https://open-hydra.github.io/ICE/vv/) ·
[IGLOO](https://open-hydra.github.io/IGLOO/vv/)
