# Gas–Particle Exchange

**Cases:** `test/MI2/cases/ice-exchange`, `ice-burn`, `igloo-burn`, `ice-evap`, `igloo-evap`

In `hydra-MI2` the condensed phases hand the gas mass, momentum and energy every coupling step. These cases check
that what the gas receives is exactly what the drops give, and that both match formulas written from the inputs
alone. Nothing in the checks is read from the coupler's own bookkeeping unless it is compared with something
independent.

Every case is a small closed box (20 × 20 × 1 cells, 0.1 × 0.1 × 0.005 m) with walls, symmetry planes or periodic
faces, so no mass crosses the boundary and every gain of the gas must come from the drops.

---

## Drag and heat (ICE)

`ice-exchange` puts a uniform cloud of 20 µm drops, 0.3 times the gas density, moving at 1 m/s through N2 at rest
at 400 K. The drops are colder (300 K). One ICE step stores its source; the gas then runs 200 steps with that source
frozen, so the expected gains are closed forms:

| Quantity | Closed form | Measured against it |
|---|---|---|
| Relaxation time | $\tau = \rho_{mat} d^2 / (18\mu_g)$ | $2.2\times10^{-16}$ |
| Force on the gas | $F = \rho_p (u_p - u_g)/\tau \; V$ | $6.8\times10^{-16}$ |
| Gas momentum gained | $F\,t$ | $8.8\times10^{-16}$ |
| Energy to the gas | $W_{drag} - Q_{heat}$, $Q_{heat} = 2\,Nu\,k_g \pi R_p (T_g - T_p)\, n_p V$ | $3.7\times10^{-16}$ |
| Gas energy gained | $(W_{drag} - Q_{heat})\,t$ | $1.2\times10^{-10}$ |

The gas speeds up by 0.225 m/s and cools by 29 K, so the check is far from trivial. The field stays uniform to
$10^{-12}$.

## Burning (ICE and IGLOO)

`ice-burn` makes the same cloud burn into the gas (`combustion = direct`); `igloo-burn` injects four streams of
IGLOO parcels that burn out in the box (`Beckstead`). Mass, momentum, the heat of reaction and the energy all have
closed forms, from the burning law and the reaction of the coupling file.

| Check | ICE (`ice-burn`) | IGLOO (`igloo-burn`) |
|---|---|---|
| Mass handed vs closed form | $1.8\times10^{-16}$ | $2.1\times10^{-16}$ |
| Momentum handed vs closed form | $4.0\times10^{-16}$ | $2.1\times10^{-16}$ |
| Energy handed vs closed form | $3.8\times10^{-16}$ | $2.2\times10^{-16}$ |
| Gas energy gained vs handed | $1.3\times10^{-10}$ | $1.3\times10^{-7}$ |
| Gas warming vs first law of the rigid box | $1.3\times10^{-10}$ | $5.2\times10^{-6}$ |

The warming check is the strongest: the temperature of the final gas field is compared with the first law of a
rigid box, $\Delta(m e) = Q t$, with $e = h - RT$. The same check at constant pressure misses by about 36 %, so it
really tests that the heat of reaction ends where it should.

## Evaporation

`igloo-evap` (IGLOO, pseudo-time) and `ice-evap` (ICE, MOSE and ICE advancing together in physical time) evaporate
water drops into N2. The vapour is a species of the gas, so the books are per species.

| Check | IGLOO (`igloo-evap`) | ICE (`ice-evap`) |
|---|---|---|
| H2O gained by the gas vs lost by the drops | $1.1\times10^{-7}$ | $1.2\times10^{-7}$ |
| N2 | untouched | untouched |
| Momentum | – | $9.2\times10^{-15}$ |
| Energy | $2.9\times10^{-9}$ | $1.0\times10^{-10}$ |

The $10^{-7}$ mass figures are the seven digits the run log prints, not the error of the exchange. In `ice-evap` the
drops lose 4.5 % of their mass and half their slip, and the gas cools by 81 K.

---

## Running the cases

```bash
test/MI2/run.sh ice-exchange ice-burn igloo-burn ice-evap igloo-evap
```

Each case prints one `PASS`/`FAIL` line per check; the formulas are in the header of its `check.py`.
