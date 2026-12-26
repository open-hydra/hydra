#!/usr/bin/env python3
"""
Hot nitrogen on a static TACOT plate: hydra-MF's coupled ablating wall (FUSS 307 <-> MOSE
103) under a planar stagnation flow, in the loose coupling mode (FUSS time-accurate on its own step, MOSE pseudo-time
iterations between couplings).

    python3 generate.py [OUTDIR] [--gas-ic FIELD | --start] [--n-coupling N] [--fuss-iter K] [--mose-iter M]
                        [--env-dump FILE] [--fixed-ypg | --ypg-file FILE]
    python3 generate.py OUTDIR --mose 302:T   [--gas-ic FIELD | --start]     MOSE-only, isothermal no-slip wall at T [K]
    python3 generate.py OUTDIR --mose 502:A:T [--gas-ic FIELD | --start]     MOSE-only, the pyrolysis gas injected
                                                                              uniformly, A [kg/(m2 s)] at T [K]
    common: --dy1 D (first gas cell [m], default 1e-5)
    --env-dump FILE: [HYDRA-Ablation] env-dump = FILE, hydra writes OUTPUT/FILE, the values it hands FUSS at every
    FUSS step as a [FUSS-Ablation] coupled-env-file (the replay of G1)
    --fixed-ypg: the blown gas is [MOSE-Coupled-Wall] pyrolysis-gas, the 2000-K composition Y_PG (the deck before
    the pyrolysis-gas-file became wall-temperature-dependent); --ypg-file FILE: the pyrolysis-gas-file is FILE instead of gas/pyrolysis-gas.dat (G2's red)

The default OUTDIR is ./case, a hydra-MF deck at the case's gate: FUSS-iter 5, MOSE-iter
100, 800 couplings (2.19 s of FUSS time; README.md); --mose writes a standalone MOSE deck (INPUT/ without phase
prefixes) on the same gas mesh, steady. The case (planar; x along the wall from the symmetry line, y normal to it):
  - gas, MOSE block 1: x in [0, L], y in [0, H], L = H = 0.05 m, 40 x 100 cells, uniform in x, geometric in y from
    dy1; faces: y = H inlet 404 (static 4000 K, mass flux rho_E V along -y with rho_E = P_OUT W/(R T_E), i.e. 100
    m/s at 101325 Pa; pure N2), x = L outlet 406 (101325 Pa), x = 0 symmetry 300, y = 0 the coupled wall 103 (302 or
    502 with --mose), k faces 0. Not 408 (velocity fixed): it feeds the acoustic oscillation at the
    stagnation wall, which then grows in pseudo-time on an isothermal wall (300-2500 K, +-0.6 -> +-2.6 kPa in 20000
    iterations at 1000 K), while with 404 it decays (+-0.63 -> +-0.05 kPa in 20000; README.md). The inflow speed is a
    result, 98.4-99.7 m/s in the inlet row of cells of ref/gas-ic.steady.tec.gz (at 101.4-102.2 kPa), so h_0 is
    7.0e-6 to 3.3e-5 below the design's;
  - plate, FUSS block 2: x in [0, L], y in [-D, 0], D = 0.02 m, 40 x 60 cells, geometric in y from 5e-5 m at the
    surface; faces: y = 0 307 (the 103 connectivity record, T_inf 300 K, the N2 B' table), y = -D and x = L 301
    (q = 0), x = 0 symmetry 300; TACOT under the type-2 gas closure (the tables of FUSS's
    test/pyrolysis/darcy/ATC2-chemistryOff-type2) at 300 K, its pore pressure the largest wall pressure of the
    initial gas field (no start-up suction);
  - the gas: N2 CO C2H2 H2 CH4 H2O CO2 C2H4 C6H6 H C10H8 (11 species: the equilibrium of TACOT's pyrolysis
    elements needs them to follow FUSS's gas table, gas/README.md), frozen,
    laminar, transport and mixture-averaged diffusion from the tables (schmidt =
    prandtl = 0), NASA-7 thermo in the formation datum of the B' tables (enthalpy-datum = 0): gas/ holds
    the ATLAS GPB deck that wrote INPUT/gas-* (gas/README.md);
  - the faces blow [MOSE-Coupled-Wall] pyrolysis-gas-file = pyrolysis-gas.dat (INPUT/gas-pyrolysis-gas.dat, a copy of
    gas/pyrolysis-gas.dat): TACOT's pyrolysis elements in equilibrium at each wall temperature, 1 atm,
    among the gas's species (hydra tools/pyrolysis_gas_table.py, gas/README.md); --fixed-ypg blows the 2000-K
    composition at every T_w (pyrolysis-gas, gas/pyrolysis_gas.py); FUSS reads bprime/bprime_tacot_n2.uniformT.dat
    (createBprimeTable, bprime/README.md);
  - h_r per face (INPUT/plate-ablation-wall.dat) is ref/plate-ablation-wall.adiabatic.dat when it exists: hydra's
    tools/hr_producer.py on the adiabatic MOSE run of this deck, each face's edge composition in its y columns (no
    [HYDRA-Ablation] edge-gas key);
  - the initial gas field is --gas-ic FIELD (a MOSE OUTPUT/field.tec of this mesh), else ref/gas-ic.steady.tec.gz
    (the steady run with the wall at 300 K: generate.py --mose 302:300 from similarity.py's field, regen_refs.sh),
    else (--start) the uniform inflow state.
The generator prints the design's wall temperature in radiative equilibrium (planar stagnation correlation; sizing
only) at beta = 3200 1/s, the value measured at the boundary layer's edge (u/x at y 2-5 mm of the converged steady
run: 3124-3160 with the 404 inlet, 3180-3270 with 408; README.md), or --beta B; sized with V/(L/2) = 4000. It refuses a design above 2500 K
(the design choice): the face's law = static consumes no char, and the N2 B' table
agrees (B'c at its floor 1e-5) up to 1917 K at every tabulated B'g, up to 2605 K for B'g >= 0.1; at 2500 K its B'c
is at most 2.1e-3 (B'g 0.01, bprime/README.md).
"""
import gzip
import math
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
FUSS_TEST = os.path.join(ROOT, "src", "lib", "FUSS", "test", "pyrolysis")
TACOT = os.path.join(FUSS_TEST, "darcy", "ATC2-chemistryOff-type2", "INPUT")
GAS = os.path.join(HERE, "gas", "fromATLAStoSolver")
BPRIME = os.path.join(HERE, "bprime", "bprime_tacot_n2.uniformT.dat")
HR_REF = os.path.join(HERE, "ref", "plate-ablation-wall.adiabatic.dat")
PW_REF = os.path.join(HERE, "ref", "plate-wall-pressure.adiabatic.dat")   # the fixed p_w FUSS is handed
OMEGA = 0.25                                 # [HYDRA-Ablation] coefficient-relaxation
K_GATE, N_GATE, NCOUP_GATE = 5, 100, 800     # FUSS-iter, MOSE-iter, N-coupling of the gate (README.md)
IC_REF = os.path.join(HERE, "ref", "gas-ic.steady.tec.gz")
YPG_FILE = os.path.join(HERE, "gas", "pyrolysis-gas.dat")   # the blown gas against T_w

# NI = 40, not the design's 80: FUSS's type-2 Darcy solve (line solves along y, Jacobi across the lines) takes a number
# of sweeps per step growing as NI^2 on the 2-D plate, 2342 at 80 and 614 at 40 (1 thread, measured with an earlier
# version of the solid; README.md gives the gate run's time at 40).
L, H, NI, NJ = 0.05, 0.05, 40, 100           # gas block [m], cells
D, NJS, DYS = 0.02, 60, 5.0e-5               # plate: depth [m], cells in y, surface cell [m]
DZ = 1.0e-3                                  # planar: one cell in z, z = -DZ/2 .. DZ/2
T_E, V, P_OUT = 4000.0, 100.0, 101325.0      # inflow: static T [K], speed [m/s]; outlet pressure [Pa]
T_PLATE, T_INF, EPS = 300.0, 300.0, 0.9      # plate start, surroundings [K]; char emissivity (sizing)
SPECIES = ("N2", "CO", "C2H2", "H2", "CH4", "H2O", "CO2", "C2H4", "C6H6", "H", "C10H8")   # gas/README.md
Y_EDGE = (1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
# 2000 K (gas/pyrolysis_gas.py): --fixed-ypg, and the 502 deck's injectant
Y_PG = (0.0, 0.64440859, 0.23305647, 0.11769529, 0.00361405, 0.00000221, 0.00000046, 0.00108845, 0.00001505, 0.00011930,
        0.00000013)
T_MAX_DESIGN = 2500.0
BETA = 3200.0                                # 1/s at the boundary layer's edge, measured (README.md); C.2's V/(L/2) = 4000
SIGMA, RU = 5.670374419e-8, 8314.462618

INI = """; =============================================================================
;  Hot nitrogen on a static TACOT plate: the coupled ablating
;  wall (FUSS 307 <-> MOSE 103) in the loose mode. Generated by ../generate.py -- edit that.
; =============================================================================

[HYDRA-Parameters]
N-coupling = %(ncoup)d
FUSS-iter  = %(kf)d
MOSE-iter  = %(km)d
time-accurate = false

[HYDRA-IO]
coupling-diter = 100
coupling-wall  = true
coupling-overwrite = false

[HYDRA-Ablation]
wall-file      = plate-ablation-wall.dat
enthalpy-datum = 0.0
report-diter   = 1
coefficient-relaxation = %(omega)s
%(pwfile)s%(envdump)s
[MOSE-Parameters]
newrun = true
res-threshold = 1.0e-30

[MOSE-Physics]
equations = navier-stokes

[MOSE-Coupled-Wall]
%(ypg)s

%(mose_num)s
[MOSE-IO]
sol-overwrite = true
sol-format    = tecplot ascii
res-diter     = 10

[FUSS-Parameters]
newrun = true
res-threshold = 1.0e-30

[FUSS-Numerics]
time-scheme           = RK3
vnn                   = 0.25
time-accurate         = true
integration-variables = cons

[FUSS-Pyrolysis]
gas-closure = type2

[FUSS-Darcy]
solver = tridiag
p-init = %(pw).6f
p-wall = %(pw).6f

[FUSS-IO]
sol-dtime     = 0.25
sol-overwrite = false
sol-format    = tecplot ascii
"""

MOSE_NUM = """[MOSE-Numerics]
time-scheme           = RK3
cfl                   = 0.5
vnn                   = 0.5
time-accurate         = false
riemann-solver        = HLLC
flux-limiter          = minmod
space-reconstruction  = MUSCL
integration-variables = prim
irs                   = false
"""

INI_MOSE = """; =============================================================================
;  test/coupled-307-n2stag, MOSE only (generate.py --mose %(wall)s): the gas deck of the
;  coupled case with the wall %(what)s; steady. Generated by ../generate.py -- edit that.
; =============================================================================

[MOSE-Parameters]
newrun = true
res-threshold = 1.0e-8
iter-threshold = 400000

[MOSE-Physics]
equations = navier-stokes

%(mose_num)s
[MOSE-IO]
sol-overwrite = true
sol-format    = tecplot ascii
sol-diter     = 20000
res-diter     = 10
shell-diter   = 1000
wall-variables = mech thermal
"""


class Refusal(Exception):
    pass


# ------------------------------------------------------------------------------------------------------------------
# Mesh
# ------------------------------------------------------------------------------------------------------------------
def geometric(n, d1, length):
    """n + 1 node positions from 0 to length (exactly), the first spacing d1, the ratio constant."""
    if d1 * n >= length:
        raise Refusal("first spacing %g too large for %d cells over %g" % (d1, n, length))
    lo, hi = 1.0 + 1e-12, 2.0
    for _ in range(200):
        r = 0.5 * (lo + hi)
        if d1 * (r ** n - 1.0) / (r - 1.0) > length:
            hi = r
        else:
            lo = r
    r = 0.5 * (lo + hi)
    s = [d1 * (r ** m - 1.0) / (r - 1.0) for m in range(n + 1)]
    s[0], s[n] = 0.0, length
    return s, r


def gas_nodes(dy1):
    x = [L * i / NI for i in range(NI + 1)]
    y, r = geometric(NJ, dy1, H)
    return x, y, r


def plate_nodes():
    x = [L * i / NI for i in range(NI + 1)]
    s, r = geometric(NJS, DYS, D)
    y = [-s[NJS - j] for j in range(NJS + 1)]          # from -D up to the surface y = 0
    y[NJS] = 0.0
    return x, y, r


def zone_xyz(x, y):
    """Nodal x, y, z of a planar block, Fortran order (i fastest), two k planes."""
    xs, ys, zs = [], [], []
    for z in (-0.5 * DZ, 0.5 * DZ):
        for yj in y:
            for xi in x:
                xs.append(xi)
                ys.append(yj)
                zs.append(z)
    return xs, ys, zs


def write_zone(fh, title, x, y, cellvars, time=0.0):
    nn, nc = (len(x)) * (len(y)) * 2, (len(x) - 1) * (len(y) - 1)
    nv = 3 + len(cellvars)
    loc = "[1-3]=NODAL" + (",[4-%d]=CELLCENTERED" % nv if cellvars else "")
    fh.write(" ZONE  T = %s, I=%d, J=%d, K=2, DATAPACKING=BLOCK, VARLOCATION=(%s), SOLUTIONTIME=%.15E, STRANDID = 0\n"
             % (title, len(x), len(y), loc, time))
    for c in zone_xyz(x, y):
        assert len(c) == nn
        fh.write("".join(" %.15E\n" % v for v in c))
    for name, vals in cellvars:
        if len(vals) != nc:
            raise Refusal("%s: %d values, %d cells" % (name, len(vals), nc))
        fh.write("".join(" %.15E\n" % v for v in vals))


# ------------------------------------------------------------------------------------------------------------------
# Gas tables (the N2 zone, for the sizing and the inflow density)
# ------------------------------------------------------------------------------------------------------------------
def table_zone(path, zone):
    rows, on = [], False
    for line in open(path):
        if line.startswith("ZONE"):
            on = ('"%s"' % zone) in line
            continue
        if on:
            t = line.split()
            if len(t) >= 2 and re.match(r"[-+0-9.]", t[0]):
                rows.append([float(v) for v in t])
    return rows


def interp(rows, col, T):
    i = int(T)
    lo, hi = rows[i - 1], rows[i]                       # tables start at 1 K, 1 K apart
    return lo[col] + (hi[col] - lo[col]) * (T - lo[0])


def molar_masses():
    lines = open(os.path.join(GAS, "gas-phase.txt")).read().split("\n")
    w = {}
    for l in lines[1:]:
        t = l.split()
        if len(t) == 2:
            w[t[0]] = float(t[1])
    if tuple(w) != SPECIES:
        raise Refusal("gas-phase.txt species %s, expected %s" % (tuple(w), SPECIES))
    return [w[s] for s in SPECIES]


def design(beta=None):
    """The sizing: planar stagnation, q = 0.570 Pr^-0.6 sqrt(rho_e mu_e beta) (h_0 - h_w), radiative
    equilibrium of the char; beta = BETA (measured) unless given."""
    th = table_zone(os.path.join(GAS, "gas-thermo.dat"), "N2")
    tr = table_zone(os.path.join(GAS, "gas-transport.dat"), "N2")
    W = molar_masses()[0]
    rho_e = P_OUT * W / (RU * T_E)
    mu_e, k_e, cp_e = interp(tr, 1, T_E), interp(tr, 2, T_E), interp(th, 1, T_E)
    pr = mu_e * cp_e / k_e
    beta = beta if beta else BETA
    rhouch = 0.570 * pr ** -0.6 * math.sqrt(rho_e * mu_e * beta)
    h0 = interp(th, 2, T_E) + 0.5 * V * V
    lo, hi = T_INF, T_E
    for _ in range(100):
        tw = 0.5 * (lo + hi)
        if rhouch * (h0 - interp(th, 2, tw)) > EPS * SIGMA * (tw ** 4 - T_INF ** 4):
            lo = tw
        else:
            hi = tw
    hw300 = interp(th, 2, 298.15)
    return {"rho_e": rho_e, "mu_e": mu_e, "pr": pr, "beta": beta, "rhouch": rhouch, "h0": h0, "Tw": tw,
            "q_cold": rhouch * (h0 - interp(th, 2, T_PLATE)), "h298": hw300,
            "delta": math.sqrt(mu_e / rho_e / beta)}


# ------------------------------------------------------------------------------------------------------------------
# Boundary conditions
# ------------------------------------------------------------------------------------------------------------------
def rec(b, i, j, k, f, t):
    return "%8d%8d%8d%8d%8d%8d" % (b, i, j, k, f, t)


def e(v):
    return "%16.6E," % v


def faces(ni, nj):
    """(face, [(i, j, k)]) in ATLAS order: faces 1..6, the lower index fastest."""
    return [(1, [(1, j, 1) for j in range(1, nj + 1)]), (2, [(ni, j, 1) for j in range(1, nj + 1)]),
            (3, [(i, 1, 1) for i in range(1, ni + 1)]), (4, [(i, nj, 1) for i in range(1, ni + 1)]),
            (5, [(i, j, 1) for j in range(1, nj + 1) for i in range(1, ni + 1)]),
            (6, [(i, j, 1) for j in range(1, nj + 1) for i in range(1, ni + 1)])]


def gas_bc(path, wall):
    """MOSE bc.txt of the gas block; wall = ('103',) | ('302', T) | ('502', A, T)."""
    W = molar_masses()
    RHO_E = P_OUT / (RU * sum(yy / w for yy, w in zip(Y_EDGE, W)) * T_E)    # the inflow's density at the outlet pressure
    out = []
    for f, cells in faces(NI, NJ):
        for (i, j, k) in cells:
            if f == 1:
                out.append(rec(1, i, j, k, f, 300))
            elif f == 2:
                out += [rec(1, i, j, k, f, 406), "%s%s" % (e(P_OUT), e(1.0))]
            elif f == 4:                 # 404: T and the mass flux g along the face normal (outwards), as 408 takes un
                out += [rec(1, i, j, k, f, 404), e(T_E) + e(-RHO_E * V) + "%16s,%16s," % ("normal", "normal") + e(1.0)
                        + "".join(e(y) for y in Y_EDGE)]
            elif f == 3:
                if wall[0] == "103":
                    out += [rec(1, i, j, k, f, 103), "%8d%8d%8d%8d%8d%8d%8d%8d%8d" % (1, i, NJS, 1, 4, 1, 0, 0, 1)]
                elif wall[0] == "302":
                    out += [rec(1, i, j, k, f, 302), e(wall[1]) + e(0.0) + e(0.0)]
                elif wall[0] == "502":       # Taf, a, n, pRef, rhoGrain, SF, massf: n = 0 -> uniform a [kg/(m2 s)]
                    out += [rec(1, i, j, k, f, 502), e(wall[2]) + e(wall[1]) + e(0.0) + e(P_OUT) + e(1.0) + e(1.0)
                            + "".join(e(y) for y in Y_PG)]
                else:
                    raise Refusal("wall %s" % (wall,))
            else:
                out.append(rec(1, i, j, k, f, 0))
    open(path, "w").write("\n".join(out) + "\n")


def plate_bc(path):
    out, f307 = [], []
    for f, cells in faces(NI, NJS):
        for (i, j, k) in cells:
            if f == 1:
                out.append(rec(1, i, j, k, f, 300))
            elif f in (2, 3):
                out += [rec(1, i, j, k, f, 301), e(0.0)]
            elif f == 4:
                out += [rec(1, i, j, k, f, 307), "%8d%8d%8d%8d%8d%8d%8d%8d%8d  %.1f, %s"
                        % (1, i, 1, 1, 3, 1, 0, 0, 1, T_INF, os.path.basename(BPRIME))]
                f307.append((1, i, j, k, f))
            else:
                out.append(rec(1, i, j, k, f, 0))
    open(path, "w").write("\n".join(out) + "\n")
    return f307


# ------------------------------------------------------------------------------------------------------------------
# Initial fields
# ------------------------------------------------------------------------------------------------------------------
def read_field(path):
    """The cell-centred rho(1..n) u v w p of a one-zone MOSE field (OUTPUT/field.tec), with its dimensions."""
    op = gzip.open if path.endswith(".gz") else open
    text = op(path, "rt").read().split("\n")
    names = [v.strip('"') for v in text[0].split("=", 1)[1].replace(",", " ").split()]
    zl = text[1]
    if text[2:] and any(l.strip().upper().startswith("ZONE") for l in text[2:]):
        raise Refusal("%s: more than one zone" % path)
    dims = [int(re.search(r"\b%s\s*=\s*(\d+)" % d, zl).group(1)) for d in ("I", "J", "K")]
    nn, nc = dims[0] * dims[1] * dims[2], (dims[0] - 1) * (dims[1] - 1) * max(dims[2] - 1, 1)
    # MOSE main closes a field file with DATASETAUXDATA lines (the iteration, the output number, ...): not values
    vals = [float(v) for l in text[2:] if not l.lstrip().startswith("DATASETAUXDATA") for v in l.split()]
    out, off = {}, 0
    for n, name in enumerate(names):
        m = nn if n < 3 else nc
        out[name] = vals[off:off + m]
        off += m
    if off != len(vals):
        raise Refusal("%s: %d values, %d expected" % (path, len(vals), off))
    ns = len(SPECIES)
    want = ["rho(%d)" % (s + 1) for s in range(ns)] + ["u", "v", "w", "p"]
    alt = ["rho%d" % (s + 1) for s in range(ns)] + ["u", "v", "w", "p"]
    keys = want if all(k in out for k in want) else alt
    if not all(k in out for k in keys):
        raise Refusal("%s: variables %s lack %s" % (path, names, want))
    return dims, out["x"], out["y"], [out[k] for k in keys]


def gas_ic(path, dy1, field):
    x, y, _ = gas_nodes(dy1)
    nc, ns = NI * NJ, len(SPECIES)
    if field:
        dims, fx, fy, cells = read_field(field)
        if dims != [NI + 1, NJ + 1, 2]:
            raise Refusal("%s: dimensions %s, this mesh %s" % (field, dims, [NI + 1, NJ + 1, 2]))
        gx, gy, _ = zone_xyz(x, y)
        err = max(max(abs(a - b) for a, b in zip(fx, gx)), max(abs(a - b) for a, b in zip(fy, gy)))
        if err > 1e-12:
            raise Refusal("%s: nodes differ from this mesh by %.3g m (another --dy1?)" % (field, err))
        pw = max(cells[ns + 3][i] for i in range(NI))                 # the wall cells j = 1
        src = "the field %s" % field
    else:
        W = molar_masses()
        R = RU * sum(yy / w for yy, w in zip(Y_EDGE, W))
        rho = P_OUT / (R * T_E)
        cells = [[rho * yy] * nc for yy in Y_EDGE] + [[0.0] * nc, [-V] * nc, [0.0] * nc, [P_OUT] * nc]
        pw = P_OUT + 0.5 * rho * V * V
        src = "the uniform inflow state (--start)"
    names = ["rho%d" % (s + 1) for s in range(ns)] + ["u", "v", "w", "p"]
    with open(path, "w") as fh:
        fh.write(' VARIABLES ="x" "y" "z"  %s\n' % " ".join(names))
        write_zone(fh, "B1-IG", x, y, list(zip(names, cells)))
    return pw, src


def plate_ic(path):
    x, y, _ = plate_nodes()
    nc = NI * NJS
    with open(path, "w") as fh:
        fh.write(' VARIABLES ="x" "y" "z" T matID qvol\n')
        write_zone(fh, "B2-SP", x, y, [("T", [T_PLATE] * nc), ("matID", [1.0] * nc), ("qvol", [0.0] * nc)])


def mesh(path, dy1):
    gx, gy, _ = gas_nodes(dy1)
    px, py, _ = plate_nodes()
    with open(path, "w") as fh:
        fh.write(' VARIABLES ="x" "y" "z"\n')
        write_zone(fh, "Block1", gx, gy, [])
        write_zone(fh, "Block2", px, py, [])


# ------------------------------------------------------------------------------------------------------------------
def main(argv):
    opts, args, i = {}, [], 0
    while i < len(argv):
        a = argv[i]
        if a in ("--gas-ic", "--mose", "--dy1", "--n-coupling", "--fuss-iter", "--mose-iter", "--beta", "--env-dump",
                 "--omega", "--ypg-file"):
            opts[a] = argv[i + 1]
            i += 2
        elif a in ("--start", "--live-pw", "--fixed-ypg"):
            opts[a] = True
            i += 1
        elif a.startswith("--"):
            raise Refusal("unknown option %s" % a)
        else:
            args.append(a)
            i += 1
    out = os.path.abspath(args[0] if args else os.path.join(HERE, "case"))
    dy1 = float(opts.get("--dy1", 1e-5))
    dsg = design(float(opts["--beta"]) if "--beta" in opts else None)
    print("coupled-307-n2stag design: rho_e %.5f kg/m3, mu_e %.4e Pa s, Pr_e %.4f, beta %.1f 1/s%s, delta %.3e m,"
          % (dsg["rho_e"], dsg["mu_e"], dsg["pr"], dsg["beta"], "" if "--beta" in opts else " (measured)",
             dsg["delta"]))
    print("  rho_e u_e C_H0 %.4f kg/(m2 s), h_0 %.6e J/kg, cold-wall flux %.4e W/m2, radiative-equilibrium T_w %.1f K"
          % (dsg["rhouch"], dsg["h0"], dsg["q_cold"], dsg["Tw"]))
    print("  h(N2, 298.15 K) %.3f J/kg (enthalpy-datum 0 needs |h| < 1e3)" % dsg["h298"])
    if abs(dsg["h298"]) > 1e3:
        raise Refusal("the N2 table is not in the formation datum: h(298.15 K) = %.6g J/kg" % dsg["h298"])
    if dsg["Tw"] > T_MAX_DESIGN:
        raise Refusal("design T_w %.1f K > %.0f K: the N2 B' table consumes char there, law = static would not"
                      % (dsg["Tw"], T_MAX_DESIGN))
    ry = gas_nodes(dy1)[2]
    field = opts.get("--gas-ic")
    if field is None and not opts.get("--start") and os.path.exists(IC_REF):
        field = IC_REF
    if os.path.isdir(out):
        shutil.rmtree(out)
    os.makedirs(os.path.join(out, "INPUT"))
    I = os.path.join(out, "INPUT")
    if "--mose" in opts:
        w = opts["--mose"].split(":")
        if w[0] == "302" and len(w) == 2:
            wall, what = ("302", float(w[1])), "isothermal at %s K (302)" % w[1]
        elif w[0] == "502" and len(w) == 3:
            wall, what = ("502", float(w[1]), float(w[2])), \
                "injecting the pyrolysis gas, %s kg/(m2 s) at %s K (502, n = 0)" % (w[1], w[2])
        else:
            raise Refusal("--mose 302:T | 502:A:T, not %s" % opts["--mose"])
        for f in os.listdir(GAS):
            shutil.copy(os.path.join(GAS, f), os.path.join(I, f[len("gas-"):]))
        gas_bc(os.path.join(I, "bc.txt"), wall)
        pw, src = gas_ic(os.path.join(I, "ic.tec"), dy1, field)
        open(os.path.join(out, "input.ini"), "w").write(INI_MOSE % {"wall": opts["--mose"], "what": what,
                                                                     "mose_num": MOSE_NUM})
        print("coupled-307-n2stag: %s written, MOSE only, the wall %s; gas mesh ratio %.6f; initial gas %s"
              % (out, what, ry, src))
        return
    for f in os.listdir(GAS):
        shutil.copy(os.path.join(GAS, f), os.path.join(I, f))
    gas_bc(os.path.join(I, "gas-bc.txt"), ("103",))
    pw, src = gas_ic(os.path.join(I, "gas-ic.tec"), dy1, field)
    open(os.path.join(I, "plate-phase.txt"), "w").write("solid-bulk\nTACOT 1\n")
    shutil.copy(os.path.join(TACOT, "properties.dat"), os.path.join(I, "plate-properties.dat"))
    for f in ("virgin.dat", "char.dat", "gas.dat", "pyrolysis.dat"):
        shutil.copy(os.path.join(TACOT, f), os.path.join(I, "plate-" + f))
    shutil.copy(BPRIME, os.path.join(I, os.path.basename(BPRIME)))
    plate_ic(os.path.join(I, "plate-ic.tec"))
    f307 = plate_bc(os.path.join(I, "plate-bc.txt"))
    os.makedirs(os.path.join(out, "MESH"))
    mesh(os.path.join(out, "MESH", "mesh.tec"), dy1)
    if os.path.exists(HR_REF):
        shutil.copy(HR_REF, os.path.join(I, "plate-ablation-wall.dat"))
        hr = "h_r per face from ref/%s" % os.path.basename(HR_REF)
    else:
        hr = "NO h_r file yet (ref/%s): run regen_refs.sh" % os.path.basename(HR_REF)
    pwfile, pwnote = "", "p_w live from MOSE (--live-pw)" if opts.get("--live-pw") else \
        "p_w live from MOSE: NO wall-pressure file yet (ref/%s): run regen_refs.sh" % os.path.basename(PW_REF)
    if os.path.exists(PW_REF) and not opts.get("--live-pw"):
        # FUSS is handed the adiabatic run's p_w per face, constant in time; the plate starts at the
        # largest of them (no start-up suction), and FUSS holds it before the first exchange (p-wall)
        shutil.copy(PW_REF, os.path.join(I, "plate-wall-pressure.dat"))
        pref = [float(l.split()[5]) for l in open(PW_REF) if l.strip() and l.split()[0][0].isdigit()]
        if len(pref) != len(f307):
            raise Refusal("ref/%s: %d rows, %d 307 faces" % (os.path.basename(PW_REF), len(pref), len(f307)))
        pw = max(pref)
        pwfile = "wall-pressure-file = plate-wall-pressure.dat\n"
        pwnote = "p_w per face from ref/%s, %.3f..%.3f Pa" % (os.path.basename(PW_REF), min(pref), max(pref))
    if opts.get("--fixed-ypg"):
        if "--ypg-file" in opts:
            raise Refusal("--fixed-ypg and --ypg-file: the blown gas has one source")
        ypg, ypgnote = "pyrolysis-gas = " + " ".join("%.8f" % v for v in Y_PG), "blown gas: pyrolysis-gas, 2000 K"
    else:
        src_ypg = os.path.abspath(opts.get("--ypg-file", YPG_FILE))
        if not os.path.exists(src_ypg):
            raise Refusal("no %s (tools/pyrolysis_gas_table.py writes it, gas/README.md)" % src_ypg)
        shutil.copy(src_ypg, os.path.join(I, "gas-pyrolysis-gas.dat"))
        ypg, ypgnote = "pyrolysis-gas-file = pyrolysis-gas.dat", "blown gas: pyrolysis-gas-file %s" % src_ypg
    omega = float(opts.get("--omega", OMEGA))
    kf, km = int(opts.get("--fuss-iter", K_GATE)), int(opts.get("--mose-iter", N_GATE))
    ncoup = int(opts.get("--n-coupling", NCOUP_GATE))
    open(os.path.join(out, "input.ini"), "w").write(INI % {
        "ncoup": ncoup, "kf": kf, "km": km, "pw": pw, "mose_num": MOSE_NUM, "omega": repr(omega), "pwfile": pwfile,
        "envdump": "env-dump       = %s\n" % opts["--env-dump"] if "--env-dump" in opts else "", "ypg": ypg})
    print("coupled-307-n2stag: %s written (%d coupled ablating faces; %s; %s; coefficient-relaxation %s; %s; initial gas"
          " %s; p-init = p-wall %.6f Pa; %d couplings of %d FUSS steps and %d MOSE iterations)"
          % (out, len(f307), hr, pwnote, repr(omega), ypgnote, src, pw, ncoup, kf, km))


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except Refusal as exc:
        print("[generate.py] refused: %s" % exc)
        sys.exit(1)
