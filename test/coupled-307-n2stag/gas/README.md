# The gas of `test/coupled-307-n2stag`

`fromATLAStoSolver/gas-*` are the MOSE tables of the case (`generate.py` copies them into `INPUT/`).
- **Species.** N₂ CO C₂H₂ H₂ CH₄ H₂O CO₂ C₂H₄ C₆H₆ H C₁₀H₈, frozen: N₂ and the species the blown gas's equilibrium
  needs to follow FUSS's TACOT gas (below).
- **Thermo.** NASA-7 of Cantera's `nasa_gas.yaml`, 200–1000–6000 K (C₁₀H₈ is its `C10H8,naphthale`, L 8/93), formation
  enthalpies: the datum of FUSS's B′ and `gas.dat` tables, so `enthalpy-datum = 0`. `h(N₂, 298.15 K)` =
  1.6e-3 J/kg (the header of `../ref/plate-ablation-wall.adiabatic.dat`: 1.618200e-03).
- **Transport.** The Lennard-Jones records of one published file for all eleven species, USC Mech II's `trandat.txt`
  (below). Mixture-averaged transport and binary diffusion.

## How they were made

```bash
python3 make_gas_yaml.py n2stag-gas.yaml trandat.txt   # ATLAS's ct-env, Cantera 3.1.0; reruns differ in the date line
cp input.ini n2stag-gas.yaml <scratch> && cd <scratch> && $ATLASDIR/ATLAS.sh GPB     # ATLAS's GPB, 5.0 s
```

`trandat.txt` is optional: given, the script checks its sha256 and that each of the eleven records it copies is the
file's line. `input.ini` is the GPB deck: `phase = n2stag-gas`, `Tmax = 5000`. GPB wrote all eleven species without a
warning. A species added leaves the others' tables as they were (with an earlier version of ATLAS): with C₁₀H₈
appended to the yaml's species, the other ten species' thermo and transport zones and their 45 binary-diffusion pairs
were byte-identical to those of the ten-species tables (10 of 10, 10 of 10, 45 of 45), and so were the first five
species' when the next five were added.

md5 of the tables:

| file | md5 |
|---|---|
| `gas-composition.txt` | `e6d188547c4f39c7a312666936fa592c` |
| `gas-diffusion.dat` | `c26871ca71e6f7e90b3aae8a5ac54b1c` |
| `gas-phase.txt` | `8831d364715e6b80fcea3e0b1b1a1849` |
| `gas-thermo.dat` | `c90b24c5070a9c87211963c677d28642` |
| `gas-transport.dat` | `750ea47e9a45870af86a0bae0c5d1057` |

## Transport: all eleven from USC Mech II

- **The file.** USC Mech Version II's `trandat.txt` (H. Wang et al., 2007), fetched from the authors'
  copy: `https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/USC%20Mech%20II/trandat.txt`.
  - Last-Modified 2013-10-23 08:39:32 GMT, 17464 bytes, CRLF line ends.
  - sha256 `35c110cd2275845c4f4e4d57325cb59e4065ac7403b641cbd1cb7a3e1f6ca783`.
  - The original host, `ignis.usc.edu`, serves a certificate for `ruk.usc.edu` only. It could not be fetched with the
    certificate verified, so the record rests on the Stanford copy.
- **The records** (`make_gas_yaml.py` copies the lines verbatim):

| species | line | geometry | ε/k [K] | σ [Å] | dipole [D] | polarizability [Å³] | Z_rot |
|---|---|---|---|---|---|---|---|
| N₂ | 88 | linear | 97.53 | 3.621 | 0 | 1.76 | 4.0 |
| CO | 9 | linear | 98.1 | 3.65 | 0 | 1.95 | 1.8 |
| C₂H₂ | 20 | linear | 209.0 | 4.1 | 0 | 0 | 2.5 |
| H₂ | 84 | linear | 38.0 | 2.92 | 0 | 0.79 | 280.0 |
| CH₄ | 8 | nonlinear | 141.4 | 3.746 | 0 | 2.6 | 13.0 |
| H₂O | 85 | nonlinear | 572.4 | 2.605 | 1.844 | 0 | 4.0 |
| CO₂ | 10 | linear | 244.0 | 3.763 | 0 | 2.65 | 2.1 |
| C₂H₄ | 23 | nonlinear | 280.8 | 3.971 | 0 | 0 | 1.5 |
| C₆H₆ | 100 | nonlinear | 464.8 | 5.29 | 0 | 10.32 | 0 |
| H | 83 | atom | 145.0 | 2.05 | 0 | 0 | 0 |
| C₁₀H₈ | 162 | nonlinear | 630.4 | 6.18 | 0 | 16.50 | 1.0 |

- **gri30.yaml has nine of them, number for number**: taking those nine from gri30 and C₆H₆ from USC gives the same
  tables.
- **C₆H₆'s Z_rot = 0** is what the file says. Cantera's mixture-averaged viscosity, conductivity and diffusion of the
  eleven-species gas stay finite and positive from 300 to 5000 K.
- **Other published records** (LLNL `MCH_tran_dat.txt`, LLNL-MI-421252, released 2009-12-12,
  `https://combustion.llnl.gov/sites/combustion/files/MCH_tran_dat.txt`, sha256
  `34e677288d3d81ea04732349e03d20cfc90c6e19908e7689a151974a6e85cce0`; CRECK `TOT2003.TRAN`, mechanism
  TOT_HT_SOOT_452_24041 of `CRECKMODELING/Kinetic-Mechanisms` at `640d5b4`):
  - **C₆H₆: USC's record is the minority of three.** LLNL (line 199, `c6h6 2 468.500 5.230 0.000 10.30 1.000 ! NMM`)
    and CRECK (lines 464, 958 and 1064) give ε/k 468.5 K, σ 5.230 Å, polarizability 10.30 Å³ and Z_rot 1: ε/k
    +0.8 %, σ −1.1 % and Z_rot 1 against USC's 0. The case keeps USC's: one file for all eleven species.
  - **C₁₀H₈: all three agree** (LLNL lines 245 and 1768, the latter as `naph`; CRECK line 1146; USC also as `A2`, line
    106).
  - **C₂H₂ and C₂H₄ have a wider spread.** LLNL (`! NMM`) and CRECK's first two sections give 265.3 K / 3.721 Å and
    238.4 K / 3.496 Å, against USC's 209.0 / 4.100 and 280.8 / 3.971. CRECK's third section (lines 1073–1074) has
    USC's.
  - The other seven are the same in the three files.
  - USC's C₆H₆ is line 100 of its file. An earlier "line 199" for it was a doubled count of its CRLF line ends; 199
    is LLNL's line.
- **ATLAS's `Lennard-Jones.yaml`** (18 records) has seven of the eleven and agrees except for σ: CH₄ 3.750 Å (USC 3.746)
  and CO₂ 3.760 Å (3.763). It lacks C₂H₂, C₂H₄, C₆H₆ and C₁₀H₈.

The fetched files and the script that compares all of the above are kept outside this tree.

## Why a yaml of its own

ATLAS's GPB species route (`species = N2 CO C2H2 H2 CH4`, `thermo = NASA9`, `transport = CEA`) was the first choice. GPB cannot
build this gas that way (with an earlier version of ATLAS):
- its database `nasa9.yaml` names acetylene `C2H2,acetylene`. `species = N2 CO C2H2 H2 CH4` therefore writes N₂ CO H₂
  CH₄ and drops C₂H₂ without a message (exit 0);
- with the database's name, Cantera stops GPB (`Missing gas-phase transport data for species 'C2H2,acetylene'`): ATLAS's
  `Lennard-Jones.yaml` (18 records) has no C₂H₂;
- a comma-separated `species` list keeps only its last name, silently as well.

The `phase =` route reads the whole phase from the yaml, so `make_gas_yaml.py` writes one. `transport = CEA` is not
used.

## The blown gas

**It depends on the wall temperature.** `generate.py` sets `[MOSE-Coupled-Wall] pyrolysis-gas-file =
pyrolysis-gas.dat` and copies `pyrolysis-gas.dat` into `INPUT/gas-pyrolysis-gas.dat`. MOSE blows, and hydra values, the
file's composition at each partner's T_w, interpolated linearly between its rows.

`pyrolysis-gas.dat` is TACOT's pyrolysis elements (mole C 0.206, H 0.679, O 0.115) in gas-phase chemical equilibrium
among the gas's eleven species, at 101325 Pa, every 5 K from 200 to 4000 K (761 rows). md5
`e786753b0922b6181296219d079131a3`.

```bash
cd gas && python3 ../../../tools/pyrolysis_gas_table.py pyrolysis-gas.dat \
  --phase fromATLAStoSolver/gas-phase.txt --yaml n2stag-gas.yaml --T 200:4000:5 \
  --mose-thermo fromATLAStoSolver/gas-thermo.dat \
  --fuss-gas ../../../src/lib/FUSS/test/pyrolysis/darcy/ATC2-chemistryOff-type2/INPUT/gas.dat \
  --p-wall 102723.779009 --check-b1          # Cantera 3.1.0; the file comes out byte for byte, its checks PASS
```

The tool's checks on this file:
- **The rows.** Mass fractions ≥ 0, sums 1 to 4.4e-16.
- **MOSE's thermo.** It is the yaml's to 5.7e-7 J/kg.
- **The 2000-K row** is `generate.py`'s `Y_PG` to 8 decimals.
- **MOSE's linear interpolation** between the 5-K rows is off the equilibrium by at most 414 J/kg (at 947.5 K).
- **The fixed reference values are reproduced to their printed digits.** That uses the full set of 111 neutral C/H/O species of
  `nasa_gas.yaml`, so the reading of FUSS's `gas.dat` and Cantera's thermo are confirmed.
- **Why 101325 Pa.** FUSS's TACOT table does not depend on p above 1 atm: its h_g moves by 3.7e-9 J/kg between
  101325 Pa and the case's p-wall, 102724 Pa. The equilibrium composition's h moves there by up to 7.0e4 J/kg, at
  3850 K (H atoms). The table at FUSS's 1-atm zone is the one that matches what FUSS removes.

**How close it gets to FUSS's gas.** FUSS's gas is the equilibrium over every C/H/O species, aromatics included.
h(T, y(T)) − h_g^FUSS(T) [J/kg]; the last column is the largest magnitude from 300 to 2000 K in 5-K steps:

| blown gas | 300 | 500 | 700 | 1000 | 1300 | 1500 | 2000 | 2500 | max 300–2000 K |
|---|---|---|---|---|---|---|---|---|---|
| **this table, 11 species** | −9.0 | −4.9e2 | +2.2e3 | +3.0e3 | +6.1e3 | −3.3e3 | −1.08e3 | −1.07e4 | **3.71e4 (1625 K)** |
| the table on 10 species (without C₁₀H₈) | −9.0 | −4.9e2 | +2.2e3 | +3.0e3 | −4.83e4 | +4.19e4 | −1.08e3 | −1.07e4 | 6.89e4 (1560 K) |
| the table on the 5 species N₂ CO C₂H₂ H₂ CH₄ | +3.19e6 | +3.29e6 | +3.09e6 | +1.23e5 | −3.89e5 | +3.88e5 | −2.08e4 | −4.29e5 | 3.29e6 (550 K) |
| the fixed 2000-K composition, 5 species | +6.59e6 | +6.78e6 | +6.66e6 | +3.75e6 | +3.07e6 | +1.89e6 | −2.08e4 | −4.69e5 | |
| the full set of 111 C/H/O species (reference) | −8.9 | −4.9e2 | +2.3e3 | +3.1e3 | +7.3e3 | +1.28e4 | +2.4e3 | +1.2e3 | 2.02e4 (1635 K) |

- **The full set does not reach FUSS's table either.** Its gap is up to 2.0e4 J/kg, and the eleven species follow it
  within 1.1e2 J/kg up to 1000 K. At 875–1000 K both sit 3e3–1.9e4 J/kg above FUSS's h_g, the most between its 25-K
  nodes, where `gas.dat` is linear in T and the equilibrium is not (1.94e4 at 935 K).
- **Against 1 % of h_g at 1500 K.** In J/kg, on the eleven species:
  - −3.3e3 at 1500 K (−0.25 %);
  - at most 6.4e3 over 1150–1500 K (1350 K, beside h_g's zero crossing at 1360 K) and 1.94e4 over 300–1150 K
    (935 K, the full set's own gap);
  - −1.8e4 at 1550 K, down to −3.71e4 at 1625 K (−1.31 % of h_g), −1.6e4 at 1700 K, and at most 1.6e4 over
    1700–2000 K.
  - On the ten species it was +4.19e4 at 1500 K (3.15 %), −4.83e4 at 1300 K and 6.89e4 at 1560 K.
- **How the species set was chosen** (Cantera):
  - H₂O and CO₂ carry the oxygen below 1000 K. Without them it all sits in CO, and the gap is 3.1e6–3.3e6 J/kg.
  - C₆H₆ and C₁₀H₈ carry 1200–1700 K. On the ten species the gap there reached −4.8e4 (1300 K) and +6.9e4 J/kg
    (1560 K); C₁₀H₈ brings 1150–1500 K within 6.4e3. No other single species moved 1500 K below 3 % of h_g.
  - H carries 2000 K and above.

**The fixed composition (`generate.py --fixed-ypg`).** `[MOSE-Coupled-Wall] pyrolysis-gas` (`Y_PG` of `generate.py`) is
the same equilibrium at 2000 K and 101325 Pa among the eleven species (`pyrolysis_gas.py`): `N2 0, CO 0.64440859, C2H2
0.23305647, H2 0.11769529, CH4 0.00361405, H2O 0.00000221, CO2 0.00000046, C2H4 0.00108845, C6H6 0.00001505, H
0.00011930, C10H8 0.00000013` (8 decimals, summing to 1 exactly; on the ten species C₂H₂ was 0.23305660). The 502 deck
(`generate.py --mose 502:A:T`) injects it too. It is the INI's fallback key, not the default deck's blown gas: the
table's 2000-K row, above naphthalene's band (C₁₀H₈ ≥ 1 % by mass at 1245–1645 K, 5.67 % at 1455 K, 1.3e-7 at 2000 K).
- A first estimate `0 0.6602 0.2148 0.1215 0.0036` was never used: its oxygen (0.377) and carbon (0.484) miss
  TACOT's.
