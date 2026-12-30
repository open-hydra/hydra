# igloo-injection

A time-accurate IGLOO releases parcels at its inlet faces (`[IGLOO-BC] parcels-per-cell`) while it shares MOSE's
steps: each inlet face cell collects the mass its inlet brings in and releases it as one parcel at the cadence of
IGLOO's rule. The channel is built so that every number has a closed form: the parcels ride with the gas, the gas
stays uniform. `check.sh` builds each deck (`injection.py deck`) and judges it (`injection.py`).

| | |
|---|---|
| gas | `igloo-exchange`'s box (20 x 20 x 1 cells of 5 mm), N2 at 101325 Pa and 400 K with one c_p, mu and k (those of 400 K, `shared.py perfect-gas`), uniform at 150 m/s along x; face 1 a 403 inlet of g = rho u = 128.023 kg/(s m2) at T0 = T + u^2/(2 c_p) = 410.776 K, face 2 a 400 outlet, symmetry planes elsewhere |
| parcels | IGLOO's phase enters on face 1 through a 401 inlet: krho 0.2, kV = kT = 1 (the gas velocity of the face, the gas temperature), d = 20 um, field 10 G = g/2; it leaves at face 2 (400); no initial population |
| sites | one per inlet face cell, 20, each with one point 1e-8 m inside the face centre; `parcels-per-cell = 2` |
| schedule | one cycle of 500 coupling steps, one MOSE iteration (RK3, CFL 0.6) and IGLOO's stages each; MOSE's step binds (3.11e-6 s) |

The rule: a site's rate is krho (g + G) A = 9.6017e-4 kg/s; it releases what it holds when its last release is at
least tau/(N + 1) ago, tau = (5 mm - 1e-8 m)/150 m/s = 33.33 us the chord ahead of its point over the parcel's speed,
and at most N of its parcels are still in its cell (here N at every release: the count never holds a release back,
so the case does not check the count test; IGLOO's own tests do). Here: every 4 steps from step 5 (the cadence is
3.57 steps), each parcel 4 steps of inflow, 1.1946e-8 kg, 124 per site in 500 steps; the parcels cross the channel
in 214 steps. IGLOO's step offer never binds: every step is MOSE's CFL step.

| Leg | Claim | Tolerance |
|---|---|---|
| train | IGLOO's notice of its sites, once | text |
| train | the gas uniform at the end (rho, u, p, T) | 1e-10 |
| train | every step MOSE's CFL step 0.6/((u + c)/dx + c/dy) | 1e-9 |
| train | each site's release times against the rule replayed on the run's clock; every test 0.05 step or more from its tie | the step |
| train | each parcel's mass against its site's inflow since its last release | 1e-12 |
| train | the IDs from 1 (lastID 0 at a time-accurate set-up), consecutive, a step's in site order | exact |
| train | each row near a pinned point (a quarter of the spacing) and at its point, at kV u along x and kT T; d_p, m_p = rho_p pi d^3/6, N m_p = M | 1e-15 m; 1e-9; 1e-14, 1e-12 |
| train | the exits through face 2, each at the end of the step its path passes the channel's length, with its mass | exact, 1e-12 in time |
| train | the population (layout 3 with IGLOO 2.3, 4 after it) read by igloo-outputs' reader: its time the last step's, its live slots the snapshot's parcels in slot order, at their positions and times | 1e-12 |
| train, slip | every step: released + pending against the inflow since the start; released against the release record; in flight against released - exited; the change in flight | 1e-12 |
| restart | 250 + 250 steps against 500: the gas field, the population, the exit and release records, byte for byte; the report lines of the same steps; released + pending against the inflow since the first run's start; no release at the restart's first step | exact; 1e-12 |
| slip | kV = 2: the books above, releases and exits, the gas moved (its spread above a floor of 1e-3) | 1e-12 |
| zero | `parcels-per-cell = 0`: no notice, nothing released or held, no release record, no sites' state in the population (layout 1 or 2, or 4 without its injection section); `OUTPUT/` the bytes of the same deck with IGLOO's inlet records made walls (301) | exact |
| refuse | the key absent: IGLOO's message at set-up, no step | text |

The slip leg's floor, 1e-3, is a tenth of the spread of its first run (1.61e-2; pcprop4, ifx 2024.1, 2026-12-22).
The zero leg compares every file of the two `OUTPUT/` trees, MOSE's `gas-residual-history.dat` among them (its rows
start at iteration 1 here, the same in every run).

The restart is split where its first step releases nothing: the first step of a restart hands IGLOO the gas face
records of the restored field, the run in one go those of the step before's last stage, and a 401 parcel released
there would start at that face velocity. On this uniform gas the two differ in their last bits at most; with a gas
inflow MOSE computes (not this case's 403) the mass a site collects in that step would differ too.

The case does not see what IGLOO's own suite holds: the rotation over several points per site (one here), the size
laws (Dirac here), the 402, 403, 411 and 413 inlets, the own-born count test (the count equals N at every release
and never holds one back), the chord ahead against the cell's span (1e-8 m apart in 5 mm here), the planar slab's
chord rule (the parcels move in the plane), the birth records across a restart (no parcel born before the split is
alive at the end), an inflow and a step that vary, and two materials, also across a restart (IGLOO's step-inj-train
and step-inj-restart). Nor does it see a gas inflow MOSE computes, or several groups of one material.
