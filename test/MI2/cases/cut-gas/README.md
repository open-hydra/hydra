# cut-gas — the gas alone on a cut-overlap mesh

A gate for the sums of `hydra-MI2` on a cut-overlap mesh (boundary codes 105/106 and the cut file
`INPUT/<name>-cut.txt` of each phase, written by ATLAS BCB for faces declared `chimera-cut`): every point of the
domain belongs to one cell, and every total the coupler prints counts it once. The case is the closed box of quiescent
N2 of `igloo-evap` on two overlapping blocks; `igloo-evap`'s mesh and inputs are its one-block twin.

Its gas is calorically perfect (species `H2Of`, `N2f` with the molar masses of NASA9's H2O and N2, so that
`igloo-evap`'s initial state is the same state): its energy is linear in the temperature and MOSE turns it back into a
temperature exactly, so the energy of a run moves only by the round-off of the scheme. With a tabulated gas, as
`igloo-evap`'s, MOSE inverts the energy only to the tolerance of the thermodynamic library, which alone moves the total
by about 1e-11 over a run, with or without a cut. The check runs both gases.

## The mesh

`MESH/make_mesh.py` writes `MESH/mesh.tec`:

| block | x | y | z |
|---|---|---|---|
| Block1 | 0 – 0.1 m, 20 cells of 5 mm | 0 – 0.06 m, 12 cells of 5 mm | 0 – 0.005 m, 1 cell |
| Block2 | 0 – 0.1 m, 20 cells of 5 mm | 0.0375 – 0.1 m, 10 cells of 6.25 mm | 0 – 0.005 m, 1 cell |

Face 4 of Block1 and face 3 of Block2 are `chimera-cut` (`[ATLAS-Parameters] BC-chimera = true`); every other face is
a symmetry plane. ATLAS makes Block1, the finer, the owner of the overlap: Block2's rows 1–3 lie inside it (retired:
filled from Block1, never updated, in no sum), its row 4 is cut at y = 0.06 (open fraction 0.4) and merged with row 5
(20 groups, each held by its cut cell). Block1's nodes are those of `igloo-evap`'s mesh, digit for digit, so its cells
are the twin's.

What ATLAS writes for it (both phases' cut files hold the same text): PAIRS `1 2`, mean size ratio 0.894427, no facelet
where the owner is coarser; CELLS 100 (20 cut, 60 retired, 20 partners); FACES 81 (21 along x, 40 along z, 20 closed
along y); PIECES 20; RETIRED 60; 20 records 105 on Block1 face 4, 20 records 106 on Block2 face 3. Counted once, the
coupler's cells hold the box's volume, 5e-5 m3 (360 cells: Block1's 240, Block2's 100 active cells and 20 groups);
counted per cell they would hold 1.1875 times it (the retired cells, 9.375e-6 m3).

## The gate

`check.sh` runs eight decks: the case (4 blocks of 50 RK3 iterations, no IGLOO: the Lagrangian phase is written but
unused), its twin (this `input.ini` and the case's gas on `igloo-evap`'s `INPUT/` and `MESH/`), `lone`, `bump` and
`bump0`, and `tab-bump` and `tab-twin`. Claims: the set-up's notice counts 20 cut cells (20 merged in pairs) and 60
retired cells over the box's volume (1e-12); the gas energy at the first block's start equals the twin's (1e-12); no
overset-mesh warning (it is for chimera faces, 102); every run ends; and:

- `lone`, the case on `make_mesh.py`'s 13-row Block1 with the gas files of `lone-cut/INPUT/`, covers a cut cell in no
  group (Block2's row 5, open by 0.6, counted with MOSE's open volume): 20 cut cells (0 merged in pairs) and 80 retired
  cells over the box's volume, the energy at the start against the twin's (1e-12). `make_mesh.py` with its default
  argument writes `MESH/mesh.tec` byte for byte (a claim).
- `bump`, the case with a pressure pulse inside the overlap (`make_case.py`): over 4 blocks the gas energy stays at its
  first value (the bound in `check.sh`, never above 1e-12) while the pulse reaches Block2's rows 7-10, which it does
  not touch at the start; `bump0`, the same deck without a step, holds those rows below the threshold (the claim of
  arrival fails on a run that does not move; rows 4-5, the merged pair, share one state from the set-up on).
- `tab-bump` and `tab-twin`, the same pulse with `igloo-evap`'s tabulated gas on this mesh and on the twin's:
  `tab-bump`'s drift not above 10 times `tab-twin`'s.

What the case cannot see. With the gas alone the coupler prints the gas energy and momentum, and computes the
species mass and the mean temperature only for the balances of IGLOO and ICE, which do not run here: the energy's
sum over the cut is judged. The momentum is not: in a box closed by symmetry walls no component is conserved, so no
exact claim exists, and against the twin the x-momentum of a pulse off the centre differs by 0.2-3 % (the two meshes
differ in the overlap). The species mass and the mean temperature on a cut mesh are left to the cases that couple a
condensed phase. A merged pair counts the same whichever member holds it (one state, the pair's volume); the pairs
here are held by their cut cell: a pair held by its uncut member is not exercised.

## Regenerate

```bash
python3 test/MI2/cases/cut-gas/MESH/make_mesh.py
ATLASDIR=<ATLAS tree> ATLAS_PYTHON=<python with cantera> \
  test/MI2/regen_case.sh test/MI2/cases/cut-gas <scratch> GPB BCB ICB --install
```

GPB writes the calorically perfect gas (tables from 1 K to 5000 K, no diffusion table), ICB the uniform initial state,
the same file as `igloo-evap`'s. Named like database species (N2, H2O), the species of such a gas come out twice: keep
the names apart. `INPUT/` was written by ATLAS built with gfortran, like the other cases of this repository: an ATLAS
built with ifx writes the same integers, and reals of the boundary and cut files that differ in their last digits
(1.8e-14 relative).

`lone-cut/INPUT/` holds what the same tools write for `make_mesh.py <scratch>/MESH/mesh.tec 13` with this
`input.ini` and `INPUT/` (regen_case.sh on that copy): its `gas-bc.txt`, `gas-cut.txt` and `gas-ic.tec`; the check
builds the mesh and takes everything else from the case.
