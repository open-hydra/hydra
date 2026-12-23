# Time Accuracy, Steady Runs and Restarts

**Cases:** `test/MI2/cases/shared-step`, `igloo-exchange`, `igloo-injection`, `three-exchange`, `ice-burnout-steady`,
`restart`, `relax-restart`

A time-accurate `hydra-MI2` run advances MOSE and ICE together: one time step for both, ICE first, then MOSE over the
same step with ICE's exchange of that step. With the same RK2 or RK3 in both, the step is taken stage by stage. A
time-accurate IGLOO shares MOSE's steps the same way, stage by stage at MOSE's stages. A steady run hands every
transfer as a rate. These cases check that the time-accurate scheme has its order and is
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
the differences of successive runs, which shrink by $2^p$.

With heat, the cloud holds 0.01 of the gas's mass, so that the gas stays between two nodes of its thermo table: its
$h(T)$ is a broken line with a kink at every kelvin, its temperature the exact inverse of it, and a step that crosses
a node loses an order. The drops' table has one $c_p$. RK2 takes drops of 20 µm at 300 K; RK3 takes drops of 4 µm at
390 K, whose faster heating ($\lambda\Delta t = 2\times10^{-2}$ against $8\times10^{-4}$, with
$\lambda = 12k/(\rho_p c_{p,p} d^2)$) makes its error in the drop temperature a thousand times the round-off; with 20 µm
drops it is lost in it one halving finer.

| Scheme | Quantity | Difference $\Delta t \to \Delta t/2$ | $\Delta t/2 \to \Delta t/4$ | Ratio | Order |
|---|---|---|---|---|---|
| RK2 | Slip, drag only | $5.98\times10^{-7}$ | $1.49\times10^{-7}$ | 4.007 | 2 |
| RK2 | Slip, drag and heat | $3.07\times10^{-7}$ | $7.67\times10^{-8}$ | 4.006 | 2 |
| RK2 | Drop temperature | $5.23\times10^{-7}$ | $1.31\times10^{-7}$ | 4.001 | 2 |
| RK3 | Slip, drag only | $7.26\times10^{-10}$ | $9.06\times10^{-11}$ | 8.01 | 3 |
| RK3 | Slip, drag and heat | $5.14\times10^{-8}$ | $6.21\times10^{-9}$ | 8.28 | 3 |
| RK3 | Drop temperature | $7.19\times10^{-7}$ | $8.92\times10^{-8}$ | 8.07 | 3 |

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

## MOSE and a time-accurate IGLOO

A time-accurate IGLOO takes each of MOSE's steps with it, stage by stage: at each stage IGLOO receives the gas of the
stage's state and takes its stage, then MOSE takes its own with IGLOO's rates of that stage; the step is the smaller of
MOSE's and the one IGLOO offers.

### The two-way exchange

`igloo-exchange` is the IGLOO twin of [`ice-exchange`](mi2-exchange.md): 400 parcels of 20 µm drops (1000 kg/m³,
$c_p$ = 4184 J/(kg K)), one per cell, 0.3 times the gas mass, at 1 m/s and 300 K in N2 at rest at 400 K, Stokes drag and Stokes heat (Nu = 2), 200
steps of RK3 to $7.48\times10^{-4}$ s. The gas gains 0.142 m/s and cools by 22.7 K while its viscosity and conductivity
fall with its temperature, so the reference is an integration of the same two-way equations with the gas tables (RK4,
32 substeps per step of the run):

$$
\frac{d(m_g u)}{dt} = F,\quad \frac{d(M v)}{dt} = -F,\quad F = M\,\frac{18\,\mu(T_g)}{\rho_p d^2}\,(v-u),\qquad
\frac{d(m_g e_g)}{dt} = F\,(v-u) - Q,\quad M c_p \frac{dT_p}{dt} = Q,\quad Q = N\,2\,k(T_g)\,\pi d\,(T_g - T_p).
$$

| Claim | Measured | Tolerance |
|---|---|---|
| First step: the gas speeds up, and cools | $+4.71\times10^{-8}$ kg m/s, $-4.54\times10^{-3}$ J | sign |
| Gas momentum gained vs the reference | $2.8\times10^{-9}$ | $10^{-7}$ |
| Gas energy gained vs the reference | $4.6\times10^{-10}$ | $10^{-7}$ |
| Gas and parcel temperature changes (−22.71 K, +13.51 K) vs the reference | $4.6\times10^{-10}$, $4.6\times10^{-10}$ | $10^{-7}$ |
| Each step: the gas gains the reported $F\,\Delta t$ (worst step) | $1.3\times10^{-12}$ | $10^{-10}$ |
| The run: the gas energy gained vs $\sum Q\,\Delta t$ | $4.3\times10^{-14}$ | $10^{-11}$ |
| Parcels at the start vs the population file | $5.2\times10^{-15}$ | $10^{-12}$ |
| Momentum of gas + parcels: the run; the worst step (of $M v_0$) | $2.0\times10^{-15}$; $1.3\times10^{-14}$ | $10^{-13}$ |
| Energy of gas + parcels: the run; the worst step (of the parcels' change) | $2.65\times10^{-13}$; $7.8\times10^{-11}$ | $10^{-11}$; $10^{-9}$ |
| IGLOO's relaxation time of the last step | $1.041774\times10^{-3}$ s, inside the reference's at the step's ends | — |

The books are those of both solvers' own states: MOSE's gas and IGLOO's parcels in flight, summed over the box at the
start and the end of each step. The energy of gas + parcels holds to the round-off of those sums: each is a sum of 400
cells (of about 1 J for the gas, 16 J for the parcels, each on its own datum), within 399 ulps of the sum of
magnitudes, and each stage rounds each cell's energy once more when MOSE returns to its primitive variables (FLINT
2.1.1 inverts the tabulated energy exactly). Against the 0.72 J the run exchanges that bounds the run's books at about
$2.4\times10^{-12}$; against the smallest step's exchange, about 2.8 mJ, a step's at about $5.6\times10^{-10}$. The tolerances sit above
these bounds; the measured residuals are below them.

### Order in time

The box of `shared-step`, MOSE with euler, RK2 or RK3 and IGLOO at its stages, to the same end time with a step, its
half and its quarter (IGLOO's offer binds: `step-tolerance` chosen for 3.2 µs on the initial state). Drag alone keeps
the twin's gas; drag and heat run on a gas of constant $c_p$, $\mu$ and $k$, because the gas tables are linear between
whole kelvins and a gas that cools across those nodes loses an order in time.

| Scheme | Gas speed, drag alone | Gas speed, drag and heat | Gas temperature, drag and heat |
|---|---|---|---|
| euler | error vs exact $1.32\times10^{-4}$, $6.61\times10^{-5}$, $3.30\times10^{-5}$: 2.0024, 2.0013 | differences $6.62\times10^{-5}$, $3.31\times10^{-5}$: 2.0035 | $5.04\times10^{-3}$, $2.52\times10^{-3}$ K: 2.0018 |
| RK2 | differences $1.38\times10^{-7}$, $3.44\times10^{-8}$: 4.0073 | 4.0073 | $4.98\times10^{-6}$, $1.24\times10^{-6}$ K: 4.0035 |
| RK3 | differences $1.68\times10^{-10}$, $2.09\times10^{-11}$: 8.0144 | 8.0141 | $2.87\times10^{-9}$, $3.49\times10^{-10}$ K: 8.2226 |

The windows are 1.95–2.05 (euler, drag), 1.9–2.1 (euler, with heat), 3.8–4.2 (RK2) and 7–9 (RK3). The books of each
scheme hold: the gas gains the reported $\sum F\,\Delta t$ to $3\times10^{-16}$ and $\sum Q\,\Delta t$ to
$3.2\times10^{-13}$; gas + parcels to $6.5\times10^{-15}$ (momentum, of $M v_0$) and $7.7\times10^{-13}$ (energy).
Booking only IGLOO's last stage instead of the stages weighed as MOSE's update weighs them would miss by
$5.5\times10^{-4}$ (RK2) and $3.8\times10^{-7}$ (RK3).

### Heavy loads

1 µm parcels carrying 0.5 to 20 times the gas mass, drag alone: IGLOO's offer takes the first step a fixed fraction of
the way to the equilibrium velocity, 0.0447 with euler and 0.3263 with RK3 (to $3\times10^{-7}$), at every load; the gas
never passes the equilibrium and ends on it to $1.1\times10^{-6}$ (euler) and $5.1\times10^{-11}$ (RK3).

### Restart

60 steps in one go against 30 restarted for 30 more (`newrun = false`, IGLOO's population read back): the gas field and
the population file have the same bytes. A restart without the population, or with one of another time, stops with
the reason; one from a field written while IGLOO was frozen stops too, as a resume after a gap.

### The parcels' time

IGLOO's first shared cycle after 30 steps of MOSE alone, or of MOSE and ICE: the parcels start at MOSE's time then
(1.1e-4 s), the population file holds the run's end time to $10^{-12}$, and every exit record is at the end of a step
IGLOO shared. A schedule in which IGLOO shares steps again after a cycle it sat out (MOSE alone, or MOSE and ICE)
stops at that cycle's first step.

### Parcels released at the inlet faces

`igloo-injection` makes the box of `igloo-exchange` a channel along x: N2 with one $c_p$ (1044 J/(kg K)), $\mu$ and
$k$ (those of 400 K), uniform at 150 m/s, 101325 Pa and 400 K, a 403 inlet of the same mass flux
($g = \rho u$ = 128.023 kg/(s m²), $T_0 = T + u^2/(2c_p)$ = 410.776 K) on face 1 and a 400 outlet on face 2. IGLOO's
phase enters on face 1 through a 401 inlet that rides with the gas ($k_V = k_T = 1$: the drops move at the gas velocity
and temperature, nothing is exchanged and the gas stays uniform), with $k_\rho$ = 0.2, a fixed flux $G = g/2$, 20 µm
drops and `parcels-per-cell = 2`, and leaves at face 2: 20 inlet face cells of 25 mm², one site each, its point
$10^{-8}$ m inside the face centre. MOSE's RK3 step at CFL 0.6 binds: 3.110 µs.

Each site collects $k_\rho (g + G) A = 9.6017\times10^{-4}$ kg/s and releases what it holds as one parcel when its
last release is at least $\tau/(N+1)$ ago, $\tau = (\Delta x - 10^{-8}\,\mathrm{m})/u$ = 33.33 µs the time a parcel
takes to the far face of its cell, and at most $N$ of its parcels are in its cell. The cadence is 3.572 steps: a
release every 4 steps from step 5, each of 4 steps of inflow ($1.19455\times10^{-8}$ kg), with 2 parcels of the site
in its cell, so the count never holds a release back here (IGLOO's own tests check it); 124 per site in 500 steps,
the first leaving the channel at step 219. IGLOO's step offer never binds: every step is MOSE's CFL step.

| Claim | Measured | Tolerance |
|---|---|---|
| Every step vs MOSE's CFL step $0.6/((u+c)/\Delta x + c/\Delta y)$ | $2.9\times10^{-14}$ | $10^{-9}$ |
| Each site's release times vs the rule on the run's clock | 124 a site, every site | the step; every test 0.283 steps or more from its tie (at least 0.05) |
| Each parcel's mass vs its site's inflow since its last release | $3.1\times10^{-14}$ | $10^{-12}$ |
| The IDs from 1, consecutive, a step's in site order | 1 to 2480 | exact |
| Each parcel's velocity and temperature vs $k_V u$ and $k_T T$ | $1.9\times10^{-16}$; $1.4\times10^{-16}$ | $10^{-9}$ |
| Exits through face 2 at the end of the step the path passes the channel's end, with the release mass | 1420, the closest 0.346 steps from its tie | exact |
| Every step: released + held vs the inflow since the start | $3.4\times10^{-14}$ | $10^{-12}$ |
| Every step: in flight vs released − exited | $1.6\times10^{-14}$ | $10^{-12}$ |
| The gas at the end: spread of $\rho$, $u$, $p$, $T$ | 0 | $10^{-10}$ |

250 steps restarted for 250 more (`newrun = false`) end with the gas field, the population, the exit and release
records of the 500 in one go, byte for byte, and print the coupling report's `igloo-injected` and `igloo-parcels` lines
of the same steps. No site releases at the restart's first step. The first hand-off of a restart takes MOSE's face
records of the restored field, the run in one go those of the input of the previous step's last stage, so two kinds
of run are not byte-identical across a restart: one whose gas inflow at a 401 or 411 inlet face MOSE computes (gas
boundaries 401, 402, a grain, 504), where the mass collected in that one step differs, and one whose 401
or 411 faces release at the restart's first step, where that parcel's velocity differs; both by the gas's change over
the step's last stage, of first order in the step with euler and RK3 and of second with RK2, once. With $k_V$ = 2
the books hold to $9.9\times10^{-15}$ while the parcels' drag moves the gas (a spread of $1.6\times10^{-2}$ over the
cells). With `parcels-per-cell = 0` there are no sites: nothing is released or held, and the outputs are those of the
same deck with walls in place of IGLOO's inlet, byte for byte; without the key the set-up stops.

## MOSE, ICE and a time-accurate IGLOO

ICE and a time-accurate IGLOO take each of MOSE's steps with it, stage by stage: at each stage both receive the gas of
the stage's state and take their stages, then MOSE takes its own with both exchanges.

### The three-way exchange

`three-exchange` holds parcels like `igloo-exchange`'s and `ice-exchange`'s drops in the same box: the same particles
in both solvers (20 µm, 1000 kg/m³, $c_p$ = 4184 J/(kg K), 1 m/s, 300 K, Stokes drag and Stokes heat), 0.3 times the
gas mass in ICE and 0.2 times in IGLOO, 200 steps of RK3. ICE's drag time and IGLOO's drag rate are the same function
of the gas, and so are their heat rates: the two phases keep the same speed and temperature, and the gas sees their
sum. The reference is `igloo-exchange`'s two-way integration with the two masses added. The loadings differ so that
MOSE taking one solver's source for the other's shows: with ICE's source in IGLOO's place at the second stage the gas
gains $3.3\times10^{-2}$ more momentum each step than the two solvers handed it, where equal loadings leave every
number of the case the same.

| Claim | Measured | Tolerance |
|---|---|---|
| ICE's drops and IGLOO's parcels at the start: diameter, speed, temperature | $5.1\times10^{-16}$ (the diameters; the rest equal) | $10^{-12}$ |
| The loadings: $M_{ICE}/M_{IGLOO}$ | 1.5 | at least 0.25 from 1 |
| Each step: ICE's force on the gas over IGLOO's vs the ratio of their masses (worst step) | $2.5\times10^{-14}$ | $10^{-10}$ |
| Each step: the gas gains the reported $(F_{ICE} + F_{IGLOO})\,\Delta t$ (worst step) | $5.6\times10^{-13}$ | $10^{-10}$ |
| Gas momentum gained vs the reference | $4.3\times10^{-9}$ | $10^{-7}$ |
| Gas energy gained vs $\sum (Q_{ICE} + Q_{IGLOO})\,\Delta t$; vs the reference | $3.9\times10^{-14}$; $1.4\times10^{-9}$ | $10^{-11}$; $10^{-7}$ |
| Gas, drop and parcel temperature changes (−34.59 K, +12.33 K, +12.33 K) vs the reference | $1.4\times10^{-9}$ | $10^{-7}$ |
| Momentum of gas + drops + parcels over the run (of $(M_{ICE} + M_{IGLOO})\,v_0$) | $8.4\times10^{-15}$ | $10^{-12}$ |
| Energy of gas + drops + parcels over the run (of the drops' and parcels' change) | $3.0\times10^{-15}$ | $10^{-11}$ |
| The three clocks at the end: IGLOO's population; MOSE's and ICE's last residual rows (10 digits) | 0; $6.3\times10^{-11}$ | $10^{-12}$; $10^{-9}$ |

The books are those of the three solvers' own states: MOSE's gas and IGLOO's parcels in flight as the report sums them,
ICE's drops from its field files. With MOSE's CFL number moved by $10^{-12}$ to $5\times10^{-3}$ (four runs) the books
stay within $9.3\times10^{-14}$ (energy, the run), $9.3\times10^{-15}$ (momentum) and $1.7\times10^{-12}$ (a step's
momentum); the tolerances sit above them.

### Order in time

The same box on a gas of constant $c_p$, $\mu$ and $k$, the same scheme in MOSE and ICE, MOSE's CFL step halved twice
(the other limits are above $3\times10^{-5}$ s): the gas's speed and temperature at $3.2\times10^{-4}$ s.

| Scheme | Gas speed | Gas temperature |
|---|---|---|
| euler | differences $1.39\times10^{-4}$, $6.94\times10^{-5}$: 2.0046 | $1.28\times10^{-2}$, $6.37\times10^{-3}$ K: 2.0029 |
| RK2 | $3.89\times10^{-7}$, $9.70\times10^{-8}$: 4.0080 | $2.08\times10^{-5}$, $5.19\times10^{-6}$ K: 4.0039 |
| RK3 | $6.34\times10^{-10}$, $7.91\times10^{-11}$: 8.0112 | $1.98\times10^{-8}$, $2.47\times10^{-9}$ K: 7.9974 |

With one stage the three's step is ICE's own euler step: beside an IGLOO that exchanges nothing (`NoDrag`, `NoHeat`),
MOSE's and ICE's fields, ICE's hand-off and both residual histories have the same bytes as with
`IGLOO-coupling = none`, where MOSE and ICE take their euler step without IGLOO.

The windows are 1.9–2.1 (euler), 3.8–4.2 (RK2) and 7–9 (RK3). ICE or IGLOO handed the gas of the step's start at the
later stages brings RK2 and RK3 down to 1.987–2.003; ICE's source taken for IGLOO's at the second stage, to
2.003–2.088.

### The step of the three

Drops and parcels of 1 µm, 5 and 2 times the gas mass, drag alone, RK3: ICE's relaxation step and IGLOO's offer are
each blind to the other's load; the first step is $1/(1/\Delta t_{ICE} + 1/\Delta t_{IGLOO})$ of the deck's loads
($1.8331949\times10^{-7}$ s against $1.8331949\times10^{-7}$, to $3\times10^{-16}$; ICE's relaxation step
$4.162\times10^{-7}$ s, IGLOO's offer $3.276\times10^{-7}$ s), shorter than either, and takes the gas 0.44859 of the
way to the equilibrium ($1 - R(z)$ to $3\times10^{-7}$); the gas never passes it and ends on it. With 3 and 5 times
the gas mass, `tau-factor = 0.5` and ICE's `dt-max` at $2\times10^{-7}$ s, below ICE's relaxation step
($3.121\times10^{-7}$ s) and above the step of the three, the first step is $1.074332\times10^{-7}$ s (to
$4\times10^{-16}$): the sum takes ICE's relaxation step at its `tau-factor`, not ICE's own step.

With ICE's `dt-max` at $5\times10^{-8}$ s, below the step of the three ($1.833\times10^{-7}$ s), each of the 100 steps
is ICE's own (to $7\times10^{-15}$). `time-threshold` sits $2.5\times10^{-18}$ s, half of $10^{-12}$ of it, past the
end of the 100th step: that step ends the run and is cut at the least offer, ICE's; cut at the step of the three it
would be longer than ICE's own, and ICE refuses it. At euler, IGLOO's offer for one stage ($3.723\times10^{-8}$ s) and
ICE's relaxation step give the first step, $3.4169497\times10^{-8}$ s (to $2\times10^{-16}$), $z = 0.10947$ of the way
to the equilibrium (to $6\times10^{-15}$).

### Restart

600 steps in one go against a copy taken at hydra's common output of step 300 and restarted (`newrun = false` in MOSE
and ICE, IGLOO's population read back): the gas field, ICE's field and hand-off, and the population file have the same
bytes. ICE's time-scheme other than MOSE's, and `tau-factor = 0`, stop the run at set-up. Read by ICE again during the
run (`[ICE-IO] ini-diter` 100, the run held at step 5 while `input.ini` is edited), a time-scheme other than MOSE's,
or `time-accurate = false`, stops it at the next step: 100 steps, then the refusal. Hydra's own re-read does not check
a cycle that has ended: with the three at RK3 in cycle 1 and ICE's time-scheme set to euler, read by ICE in cycle 2
(MOSE and ICE), the run ends, cycle 2 coupled at first order.

## Steady answers do not depend on the step

`ice-burnout-steady` burns drops out in a nozzle, MOSE and ICE both in pseudo-time. Run as given and with ICE's CFL
halved, every cell-centred value of every output field agrees within $6.2\times10^{-14}$ of its peak. A coupler that
handed amounts instead of rates would make the converged field depend on ICE's local steps.

## Restarts

`restart` stops runs partway (also with `kill -9`) and restarts them. The restarted MOSE + ICE runs end with every
value of every field equal to the run in one go, and the residual histories match row by row. `shared-step` does the
same for the time-accurate scheme, with euler and with RK3 stage by stage: the restarted fields have the same bytes. A restart that cannot be continued
exactly stops and says how to proceed.

`relax-restart` restarts a steady MOSE + IGLOO run with `relaxation = true` (`evap-box`, blocks of 100 gas
iterations). With IGLOO's under-relaxation store read back, the restart ends with every value of the gas field equal
to the run in one go (1 and 4 threads). A store that holds no source, which is what a restart had before the store
was kept, ramps the first block's source up from zero and ends 0.63 of a variable's range away; a restart without a
usable store takes the first source whole and ends 0.21 away.

On a converged two-phase motor case (2-D axisymmetric aft segment and nozzle, 100 288 cells, MOSE's multigrid cycle,
112 754 parcels per sweep, 10 000 gas iterations per sweep, `relaxation-coeff = 0.5`; density residual
$1\times10^{-6}$), restarted in the middle of a block:

| Restart | Density residual after 100, 200, 1000 iterations | Largest move of an axis pressure probe |
|---|---|---|
| the run in one go, same iterations | $1.1\times10^{-6}$, $1.3\times10^{-6}$, $1.4\times10^{-6}$ | — |
| ramp from zero (before the store was kept) | $1.1\times10^{-2}$, $1.9\times10^{-2}$, $2.7\times10^{-3}$ | 0.28 bar |
| no usable store: the first source whole | $7.3\times10^{-6}$, $2.8\times10^{-6}$, $1.4\times10^{-6}$ | $1\times10^{-4}$ bar |
| the store read back (2000 iterations later in the block) | $4.1\times10^{-6}$, $2.7\times10^{-6}$, not run | $1\times10^{-4}$ bar |

The run in one go itself reaches $0.9$ to $1.5\times10^{-5}$ in the 100 iterations after each sweep.

---

## Running the cases

```bash
test/MI2/run.sh shared-step igloo-exchange igloo-injection three-exchange ice-burnout-steady restart relax-restart
```
