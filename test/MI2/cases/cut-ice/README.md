# cut-ice — ICE on a cut-overlap mesh

A gate for what `hydra-MI2` hands between ICE and the gas on a cut-overlap mesh (boundary codes 105/106 and the cut
files `INPUT/gas-cut.txt`, `INPUT/part-cut.txt` written by ATLAS BCB): the coupler reads and writes the exchange at the
cell that holds a merged pair, per unit volume of the pair, and never at a retired cell, so that every point of the
domain is counted once. The box is `cut-gas`'s (its `MESH/`): two blocks overlapping in y, Block1 the owner of the
overlap, Block2's rows 1–3 retired, its row 4 cut at y = 0.06 (open by 0.4) and merged with row 5 (20 pairs, each held
by its cut cell); every face is a symmetry plane. The one-block twin of each deck is the same deck on `igloo-evap`'s
mesh and boundary files. `momentum/` has its own box (below).

ICE runs first order in space on a cut mesh: every deck sets `space-reconstruction = first-order`.

## The decks

- `exchange/`: the sections of `ice-exchange` (N2 at 400 K, drops of 20 µm at 300 K and 1 m/s, 0.3 of the gas's
  density, Stokes drag and heat; one forward-Euler ICE step, then 200 MOSE steps on its frozen source). What ICE hands
  the gas against `ice-exchange`'s closed forms over the box's volume and against the twin (`ice-exchange`'s initial
  files with the closed box).
- `momentum/`: `exchange/` on `ice-exchange`'s box, periodic in x, around an interior owner
  (`momentum/MESH/make_mesh.py`): Block2 is `ice-exchange`'s mesh (20 × 20 cells of 5 mm), Block1 a box of 12 × 10
  cells of 4 mm rotated by 20° about z, 17 mm or more from every face, so that the cut region never reaches the
  periodic faces (ATLAS BCB refuses a cut region on a `periodic` face of the cut block). 45 cut cells (30 merged in
  pairs: 10 of the 20 pairs are two cut cells), 55 retired. The box keeps the gas's x-momentum but for what ICE hands
  it. Its twin is `ice-exchange` itself (its files, periodic in x).
- `input.ini` (`evap`): `ice-evap`'s water drops, at rest, evaporate into N2 at 600 K while MOSE and ICE advance stage
  by stage (RK3 in both) to 0.5 ms. Its balances against the twin's (`ice-evap`'s initial files with the closed box).
- `retired` (built by the check): `evap` with 1000 times fewer drops of the same mass in ICE's retired cells
  (`retired-np = 1e-3`), slower than the live cells' so that ICE's step bound stays the live cells'.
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

- every deck: the set-up counts 20 cut cells (20 merged in pairs) and 60 retired cells (`momentum`: 45 (30), 55) over
  the box's volume, as the cut file's volumes do (1e-12);
- `exchange`: the drops start uniform, their radius is `dp/2`; tau is uniform over the cells the coupler counts and
  matches the closed form, and so do the force and the energy ICE hands the gas (`ice-exchange`'s tolerances); the
  gas gains the energy handed (1e-8, each step 1e-7); the force, the energy rate and the gas energy at the start equal
  the twin's (1e-12). The momentum the gas gains is judged on `momentum` (the walls' pressure acts on a closed box);
- `momentum`: `exchange`'s claims; the gas gains Fx t over the cells counted once, every step Fx dt, and
  ρ_p u_p / τ V t (1e-8, `ice-exchange`'s); |dp_y|, |dp_z| ≤ 1e-10 |dp_x|; the gas's velocity over the cells not retired
  gains 0.05 u_p at least and stays uniform (1e-10); the rate of the gain equals the twin's (1e-12; with the frozen
  source this is the force against the twin's again, read from the gas's inventory). The owner's 4 mm cells shorten
  the steps (4.07e-4 s against the twin's 7.50e-4 s over 200 steps). Measured with ifx 2023.1 (gfortran 13): 2.3e-15
  (3.2e-16), each step 3.4e-13 (3.2e-13), |dp_y| 8.9e-14 (2.7e-14) |dp_x|, a spread of 6.3e-12 (6.5e-12), 3.5e-15
  (2.7e-16) against the twin;
- `evap`: each step's length is the twin's (1e-12); the run's balances of H2O and energy close like the twin's (within
  10 times, a closure below 1e-14 counting as 1e-14); the gas gains what the drops lose, from the two solvers' states
  (1e-6 in H2O, 1e-8 in energy); the drops lose, and ICE hands the gas, what the twin's do (1e-12); a merged pair holds
  one ICE state; ICE's hand-off file holds each pair's source on its cut cell and nothing at the pair's other cell or at
  a retired cell;
- `retired`: its steps, the drops' mass and energy losses over the cells counted once and the gas's energy gain are
  `evap`'s (1e-12): nothing of what ICE holds in its retired cells reaches the gas;
- `channel`: ICE takes R V dt more than without the channel in its step (1e-9), every MOSE block hands the gas −R V of
  H2O and the channel reports moving R V (1e-12).

The bounds against the twin and `evap` come from the first run (ifx 2023.1: largest 1.4e-13, a factor of 7 at least;
gfortran 13, the compiler of CI: largest 2.3e-13, `evap`'s step lengths, a factor of 4.4); the others are those of
`ice-exchange`, `ice-evap` and `ch-gas-ice`.

What fails without the coupler's cut paths (the base's every-cell loops, ICE's refusal lifted) depends on the regime:
inside a stage-by-stage step (`evap`) the every-cell read is exact and the books after ICE's fold hand 0.9375 of what
the gas gains; with a frozen source or euler the gain itself is off: `exchange` reports 0.9375 of the closed forms and
of the twin (the 20 pairs' other cells, 0.0625 of the box, read after ICE moved their source to the holder), `momentum`
0.9717 (its pairs' other members, 0.028 of the box) and its gas gains that, with |dp_y| 7.9e-2 |dp_x| and a velocity
spread of 3.3; `channel` stops in ICE (`add_absorption_rate` at a retired cell). On main before the cut-overlap work
(every cell at its own volume in the gas's inventory too) `momentum`'s gain is also 1.099 of Fx t. Before ICE was
coupled here every deck stopped at the set-up.

Not judged: ICE bounds the shared step by the drops of its retired cells too (`gas_relaxation_step` reads every
cell). With 10⁵ times more, smaller drops there the first step is 5.6 times shorter than `evap`'s (5.43e-7 s against
3.02e-6 s), until those drops have evaporated; `retired` keeps them slower, so that the bound stays the live cells'.

## Regenerate

```bash
ATLASDIR=<ATLAS tree> ATLAS_PYTHON=<python with cantera> \
  test/MI2/regen_case.sh test/MI2/cases/cut-ice <scratch> GPB BCB ICB
ATLASDIR=<ATLAS tree> ATLAS_PYTHON=<python with cantera> \
  test/MI2/regen_case.sh test/MI2/cases/cut-ice/exchange <scratch2> GPB BCB ICB
python3 test/MI2/cases/cut-ice/momentum/MESH/make_mesh.py
ATLASDIR=<ATLAS tree> ATLAS_PYTHON=<python with cantera> \
  test/MI2/regen_case.sh test/MI2/cases/cut-ice/momentum <scratch3> GPB BCB ICB
```

then copy the written `gas-ic.tec`, `part-ic.tec` (and, for the case, `gas-bc.txt`, `part-bc.txt`, `gas-cut.txt`,
`part-cut.txt`) into each `INPUT/` and run `make_case.py` on the case and on `exchange/`. The other files are links to
`igloo-evap`, `ice-evap` and `ice-exchange`, whose GPB output ATLAS reproduces; `exchange/`'s boundary and cut files are
links to the case's. For `momentum/` copy `gas-ic.tec`, `part-ic.tec`, `gas-bc.txt` and `gas-cut.txt` (its
`part-bc.txt` and `part-cut.txt` are links to these two: ATLAS writes the same files for both phases) and run
`make_case.py` on it. The three `INPUT/` were written by ATLAS `d471644` built with gfortran 13.3 (RELEASE, OpenMP, no
TecIO; `bin/BCB` md5 `1e58fb8113afbbdd16a8c167ebe4a05f`, `bin/ICB` `9bd4c726b7a14a5cedcbd1eca28037c1`), like the other
cases of this repository: the boundary and cut files of the case are `cut-gas`'s byte for byte (the same mesh), the
initial files hold `ice-evap`'s and `ice-exchange`'s values digit for digit. The same commit built with ifx 2023.1
writes the same initial files and integers, and reals of the boundary and cut files that differ in their last digits
(at most 9.5e-15 in absolute value, 3.4e-13 relative where the value is 1e-12 or more); the gate's numbers then
move by round-off only.
