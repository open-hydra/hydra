# JPL Nozzle

**Cases:** `test/MI2/validation/JPL-Lagrangian-20micron`, `JPL-Eulerian-20micron`, `JPL-3solver-20micron`,
`JPL-3solver-hot-2micron`

The JPL converging–diverging nozzle carrying alumina particles is the classic test of two-phase nozzle flow. The
particles lag the gas through the throat and pull on it, so the gas accelerates less than it would alone; how much
depends on the particle size. Chang, Hourng & Chien (1996, Fig. 11) give the gas Mach number on the axis and on the
wall for the gas alone, for particles of 2 µm and of 20 µm diameter. The cases run the 20 µm loading (0.3 of the
gas density at the inlet) in three ways:

| Case | Particles carried by |
|---|---|
| `JPL-Lagrangian-20micron` | IGLOO alone |
| `JPL-Eulerian-20micron` | ICE alone |
| `JPL-3solver-20micron` | ICE and IGLOO at once, half the loading each |

The third case is a test of the coupler rather than of the physics: the two condensed phases act on the same gas at
the same time, so its answer must fall between the other two.

---

## Results

<figure markdown>
  --8<-- "docs/vv/images/jpl-nozzle-mach.svg"
  <figcaption>Gas Mach number on the axis and on the wall, the three set-ups against Chang et al. $X$ is the distance
  from the throat over the throat diameter.</figcaption>
</figure>

The difference from Chang's 20 µm curve downstream of $X = 0.2$:

| | IGLOO | ICE | ICE and IGLOO |
|---|---|---|---|
| Axis, rms (outside the expansion's drop) | 0.042 | 0.018 | 0.029 |
| Axis, exit Mach | −0.054 | −0.009 | −0.031 |
| Wall, rms | 0.019 | 0.013 | 0.016 |
| Wall, exit Mach | −0.019 | −0.011 | −0.015 |
| Axis drop, place of half height (in $X$) | +0.013 | +0.030 | +0.022 |
| Closer to 20 µm than to 2 µm or gas alone, by a factor | 5.2 / 6.5 | 8.3 / 9.0 | 7.2 / 7.5 |

The last row is the rms against the 2 µm and gas-only curves over the rms against the 20 µm curve (axis / wall):
every set-up is unmistakably the 20 µm case. The three-solver run lies between ICE alone and IGLOO alone, on the axis
and on the wall, as it must.

The gate also checks that each run is steady (the exit Mach number moves by less than $10^{-7}$ over the last block)
and that the condensed inflow is the prescribed share of the local gas inflow, cell by cell: ICE to $10^{-3}$; IGLOO
within 1.5–3 % in the inner cells, its parcels being counted on a projection.

## Hot nozzle: alumina freezing

`JPL-3solver-hot-2micron` runs the same nozzle hotter (2500 K) with 2 µm alumina that enters liquid, supercools,
freezes on a plateau at its melting point and leaves solid. There are no data for it, so ICE and IGLOO, carrying the
same material with the same constants, are compared with each other: where the drops nucleate, where the plateau
ends, the exit temperature and the heat released. In the reference run they agree to about 0.5 mm in the nucleation
and end-of-plateau positions and to 3 K at the exit.

---

## Running the cases

```bash
test/MI2/validation/check_jpl.sh                      # the three cases at once, about 10 minutes
test/MI2/validation/JPL-3solver-hot-2micron/check.sh  # about 45 minutes at one thread
python3 test/MI2/validation/jpl_chang.py <run dir>    # the rows of one run, without a verdict
python3 test/MI2/make-vv-figures.py                   # redraw the figures of these pages
```
