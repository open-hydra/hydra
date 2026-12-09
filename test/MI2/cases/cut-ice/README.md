# cut-ice — ICE on a cut-overlap mesh

A gate for what `hydra-MI2` hands between ICE and the gas on a cut-overlap mesh (boundary codes 105/106 and the cut
files `INPUT/gas-cut.txt`, `INPUT/part-cut.txt` written by ATLAS BCB): the coupler reads and writes the exchange at the
cell that holds a merged pair, per unit volume of the pair, and never at a retired cell, so that every point of the
domain is counted once. The box is `cut-gas`'s (its `MESH/`): two blocks overlapping in y, Block1 the owner of the
overlap, Block2's rows 1–3 retired, its row 4 cut at y = 0.06 (open by 0.4) and merged with row 5 (20 pairs, each held
by its cut cell); every face is a symmetry plane. The one-block twin of each deck is the same deck on `igloo-evap`'s
mesh and boundary files.

ICE runs first order in space on a cut mesh: every deck sets `space-reconstruction = first-order`.

## The decks

- `exchange/`: the sections of `ice-exchange` (N2 at 400 K, drops of 20 µm at 300 K and 1 m/s, 0.3 of the gas's
  density, Stokes drag and heat; one forward-Euler ICE step, then 200 MOSE steps on its frozen source). What ICE hands
  the gas against `ice-exchange`'s closed forms over the box's volume and against the twin (`ice-exchange`'s initial
  files with the closed box).
- `input.ini` (`evap`): `ice-evap`'s water drops, at rest, evaporate into N2 at 600 K while MOSE and ICE advance stage
  by stage (RK3 in both) to 0.5 ms. Its balances against the twin's (`ice-evap`'s initial files with the closed box).
- `retired` (built by the check): `evap` with 10⁵ times more drops of the same mass in ICE's retired cells.
- `channel` and `channel-off` (built by the check): `evap` with MOSE in pseudo-time, the source frozen after one ICE
  step, steam in the gas, and with and without `cond = gas:H2O ICE:A constant rate=0.1`.

`make_case.py <deck>` writes the drops' velocity (`[cut-ice] up`) and an exact number density (ICE's radius is
`dp/2`) into `INPUT/part-ic.tec`, in every zone; `[cut-ice] steam` sets the gas's H2O, `[cut-ice] retired-np` the
number of drops of the retired cells. The stored initial files are its output.

The drag, heat and evaporation of the evaporating decks are Stokes's and the d2-law. Schiller-Naumann, Ranz-Marshall
and CEM carry the square root of the slip's Reynolds number: at zero slip it turns round-off into a flow that grows,
even on the twin (0.14 m/s and 0.8 K of spread in 0.5 ms with `ice-evap`'s models; uniform with heat and evaporation
off, or with these models), and the cut box and the twin then agree to 1 % only. The drops are at rest: with
`ice-evap`'s 5 m/s towards the symmetry planes of this closed box, the drops lose 27 % more mass than the gas gains,
on the twin as on the cut box.

## The claims

`check.sh` runs the decks (one thread) and `check.py` judges them:

- every deck: the set-up counts 20 cut cells (20 merged in pairs) and 60 retired cells over the box's volume, as the
  cut file's volumes do (1e-12);
- `exchange`: the drops start uniform, their radius is `dp/2`; tau is uniform over the cells the coupler counts and
  matches the closed form, and so do the force and the energy ICE hands the gas (`ice-exchange`'s tolerances); the
  gas gains the energy handed (1e-8, each step 1e-7); the force, the energy rate and the gas energy at the start equal
  the twin's (1e-12). The momentum the gas gains is not judged: the walls' pressure acts on a closed box;
- `evap`: each step's length is the twin's (1e-12); the run's balances of H2O and energy close like the twin's (within
  10 times, a closure below 1e-14 counting as 1e-14); the gas gains what the drops lose, from the two solvers' states
  (1e-6 in H2O, 1e-8 in energy); the drops lose, and ICE hands the gas, what the twin's do (1e-12); a merged pair holds
  one ICE state; ICE's hand-off file holds each pair's source on its cut cell and nothing at the pair's other cell or at
  a retired cell;
- `retired`: what ICE hands the gas is `evap`'s (1e-12): nothing of what ICE holds in its retired cells reaches the gas;
- `channel`: ICE takes R V dt more than without the channel in its step (1e-9), every MOSE block hands the gas −R V of
  H2O and the channel reports moving R V (1e-12).

The bounds against the twin and `evap` come from the first run (largest 1.4e-13), a factor of 7 at least; the others
are those of `ice-exchange`, `ice-evap` and `ch-gas-ice`.

What fails without the coupler's cut paths (the base's every-cell loops, ICE's refusal lifted): `exchange` reports
0.9375 of the closed forms and of the twin (the 20 pairs' other cells, 0.0625 of the box, read after ICE moved their
source to the holder), `evap`'s books hand 0.9375 of what the gas gains, and `channel` stops in ICE
(`add_absorption_rate` at a retired cell). Before ICE was coupled here every deck stopped at the set-up.

Printed, not judged: the steps of `retired`. ICE bounds the shared step by the drops of its retired cells too
(`gas_relaxation_step` reads every cell): the first step is 5.6 times shorter than `evap`'s (5.43e-7 s against
3.02e-6 s), until those drops have evaporated.

## Regenerate

```bash
ATLASDIR=<ATLAS tree> ATLAS_PYTHON=<python with cantera> \
  test/MI2/regen_case.sh test/MI2/cases/cut-ice <scratch> GPB BCB ICB
ATLASDIR=<ATLAS tree> ATLAS_PYTHON=<python with cantera> \
  test/MI2/regen_case.sh test/MI2/cases/cut-ice/exchange <scratch2> GPB BCB ICB
```

then copy the written `gas-ic.tec`, `part-ic.tec` (and, for the case, `gas-bc.txt`, `part-bc.txt`, `gas-cut.txt`,
`part-cut.txt`) into each `INPUT/` and run `make_case.py` on the case and on `exchange/`. The other files are links to
`igloo-evap`, `ice-evap` and `ice-exchange`, whose GPB output ATLAS reproduces; `exchange/`'s boundary and cut files are
links to the case's. `INPUT/` was written by ATLAS `d471644` built with ifx 2023.1 (the cases of this repository were
written with a gfortran build: the boundary and cut files of `cut-gas`, the same mesh, differ from these in their
last digits; the initial files hold `ice-evap`'s and `ice-exchange`'s values digit for digit).
