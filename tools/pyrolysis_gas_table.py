#!/usr/bin/env python3
"""
pyrolysis_gas_table.py: the [MOSE-Coupled-Wall] pyrolysis-gas-file of hydra-MF's coupled ablating wall (FUSS 307 <->
MOSE 103): the composition of the gas the MOSE partners blow, as a function of the wall
temperature, so that the enthalpy MOSE gives the blown gas follows the one FUSS's gas table gives it when it leaves the
solid.

    pyrolysis_gas_table.py OUT --phase PHASE_TXT --yaml GAS_YAML --T TMIN:TMAX:DT
                           [--elements C:0.206,H:0.679,O:0.115] [--p P]
                           [--mose-thermo THERMO_DAT] [--fuss-gas GAS_DAT [--p-wall PW] [--check-b1]]

OUT holds, after comment lines (//), a line "species" and MOSE's species in PHASE_TXT's order, then one row
"T y_1 .. y_nsc" per temperature of the grid TMIN, TMIN + DT, ... up to TMAX (%.17g, exact through a list-directed
read): the gas-phase chemical equilibrium (Cantera, constant T and p) of the material's pyrolysis elements, given as
element mole fractions (default TACOT's, from the Ablation Workshop ATC 2.x case), at the pressure P (default
101325 Pa), among MOSE's species. Their thermodynamics come from GAS_YAML, the Cantera phase MOSE's tables were made
from (ATLAS GPB); the mass fractions are written in PHASE_TXT's order, and every name of PHASE_TXT must be a species
of GAS_YAML. MOSE interpolates the rows linearly in T (MOSE_Lib_BC_Fluxes_GSI_Coupled, Pyrolysis_Gas); the tool
prints the error of that interpolation, the largest |h(T, y interpolated) - h(T, y in equilibrium)| at the grid's
midpoints. Equilibrium is unique for an ideal gas: the start composition (any species amounts that hold the
element amounts, found among the subsets of MOSE's species) does not change the rows.

Checks, printed with PASS or FAIL (exit 1 on a FAIL):
  - every row's mass fractions >= 0 and their sum 1 to 1e-12 (MOSE refuses beyond 1e-10);
  - --mose-thermo THERMO_DAT (MOSE's thermo.dat of the same gas): the species enthalpies of GAS_YAML against the
    table's, every 100 K inside both, to 1 J/kg (the table's six decimals);
  - --fuss-gas GAS_DAT (the FUSS gas table of the material, "T p M h mu" zones by pressure): the file covers the table's
    temperatures (hydra refuses a pyrolysis-gas-file that does not); then, reported, h(T, y(T)) - h_g^FUSS(P, T) at
    the temperatures of the fixed reference table below and its largest magnitude over the table, h_g^FUSS interpolated as FUSS's
    Gas_State does (linear in T between rows, linear in p between zones); with --p-wall PW, how much FUSS's h_g moves
    between P and PW against how much the equilibrium does;
  - --check-b1 (with --fuss-gas, TACOT's elements): the fixed reference values above, recomputed on the full set of neutral C/H/O
    species of Cantera's nasa_gas.yaml, each value within half a unit of its last printed digit: h(y_2000, T) -
    h_g^FUSS(T) of the 2000-K equilibrium composition (+3.77e6, +3.66e6, +1.91e6, +2.4e3, -4.45e5, -2.79e6 J/kg at
    1000, 1100, 1500, 2000, 2500, 3000 K) and the "FUSS's table IS the gas-phase equilibrium" pairs (equilibrium
    -2.167e6, 1.342e6, 4.993e6, 7.268e6 against FUSS -2.170e6, 1.329e6, 4.991e6, 7.267e6 J/kg at 1000, 1500, 2000,
    2500 K). It anchors the reading of GAS_DAT and Cantera's thermodynamics to the numbers above; the species-set
    difference of OUT's composition is then the restriction to MOSE's species.

Refusals (exit 1): a grid that is not TMIN < TMAX, DT > 0; element fractions that are not positive; a species of
PHASE_TXT that GAS_YAML lacks, or whose molar mass differs from GAS_YAML's by more than 1e-4 relative; element
amounts that no subset of MOSE's species holds; with --fuss-gas, a grid that does not cover the gas table.
Needs Cantera (ATLAS's ct-env, Cantera 3.1) and numpy.
"""
import argparse
import hashlib
import itertools
import math
import os
import re
import sys

import numpy as np
import cantera as ct

TACOT = "C:0.206,H:0.679,O:0.115"
P_ATM = 101325.0
# Computed with Cantera 3.1, nasa_gas.yaml, every C/H/O species, 1 atm, each value
# with the significant digits printed here
B1_FIXED = [(1000.0, 3.77e6, 3), (1100.0, 3.66e6, 3), (1500.0, 1.91e6, 3), (2000.0, 2.4e3, 2), (2500.0, -4.45e5, 3),
            (3000.0, -2.79e6, 3)]
B1_PAIRS = [(1000.0, -2.167e6, -2.170e6), (1500.0, 1.342e6, 1.329e6), (2000.0, 4.993e6, 4.991e6),
            (2500.0, 7.268e6, 7.267e6)]                     # 4 significant digits


class Refusal(Exception):
    pass


def half_unit(v, digits):
    """Half a unit of the last digit of v printed with that many significant digits."""
    return 0.5 * 10.0 ** (math.floor(math.log10(abs(v))) - digits + 1)


def read_phase(path):
    """MOSE's species and molar masses [kg/kmol] from phase.txt: line 1 the phase type, then 'name W' per species."""
    lines = [l.split() for l in open(path).read().split("\n")[1:]]
    sp = [(t[0], float(t[1])) for t in lines if len(t) == 2]
    if not sp:
        raise Refusal("%s: no 'name W' species lines" % path)
    return sp


def parse_elements(text):
    out = {}
    for item in text.split(","):
        k, v = item.split(":")
        out[k.strip()] = float(v)
    if not out or any(not (v > 0.0) for v in out.values()):
        raise Refusal("--elements: element mole fractions must be positive, not %s" % text)
    s = sum(out.values())
    return {k: v / s for k, v in out.items()}


def start_composition(gas, names, elements):
    """Species amounts >= 0 among names that hold the element amounts exactly: the first subset (smallest first, in
    names' order) whose least-squares solution is exact and non-negative."""
    el = gas.element_names
    for e in elements:
        if e not in el:
            raise Refusal("element %s is not in the gas's elements %s" % (e, el))
    b = np.array([elements.get(e, 0.0) for e in el])
    A = np.array([[gas.n_atoms(s, e) for s in names] for e in el])
    for k in range(1, min(len(names), len(el)) + 1):
        for combo in itertools.combinations(range(len(names)), k):
            x, _, _, _ = np.linalg.lstsq(A[:, combo], b, rcond=None)
            if np.max(np.abs(A[:, combo] @ x - b)) <= 1e-12 and np.all(x >= -1e-15):
                return {names[c]: max(v, 0.0) for c, v in zip(combo, x) if v > 0.0}
    raise Refusal("no subset of %s holds the element amounts %s" % (names, elements))


def equilibrium(gas, T, p, X0):
    gas.TPX = T, p, X0
    gas.equilibrate("TP")
    return gas.Y.copy()


def read_fuss_gas(path):
    """FUSS's gas table: {p: rows [T, p, M, h, mu]} (the zones of every material together: one material assumed)."""
    zones, cur = {}, None
    for line in open(path):
        if line.lstrip().upper().startswith("ZONE"):
            m = re.search(r"p=\s*([-+0-9.eE]+)", line)
            if not m:
                raise Refusal("%s: a zone without p= in its title: %s" % (path, line.strip()))
            cur = zones.setdefault(float(m.group(1)), [])
            continue
        t = line.split()
        if cur is not None and len(t) == 5:
            try:
                cur.append([float(v) for v in t])
            except ValueError:
                pass
    if not zones:
        raise Refusal("%s: no zones" % path)
    return {p: np.array(r) for p, r in sorted(zones.items())}


def fuss_h(zones, p, T):
    """h_g(p, T) as FUSS's Gas_State takes it: linear in T inside a zone, linear in p between the zones that bracket
    p (Lib_Pyrolysis.f90: ip from the top level down while p < p_lev(ip))."""
    lev = sorted(zones)
    if len(lev) == 1:
        z = zones[lev[0]]
        return float(np.interp(T, z[:, 0], z[:, 3]))
    ip = len(lev) - 2
    while ip > 0 and p < lev[ip]:
        ip -= 1
    wp = (p - lev[ip]) / (lev[ip + 1] - lev[ip])
    z0, z1 = zones[lev[ip]], zones[lev[ip + 1]]
    return (1.0 - wp) * float(np.interp(T, z0[:, 0], z0[:, 3])) + wp * float(np.interp(T, z1[:, 0], z1[:, 3]))


def read_mose_thermo(path):
    """{species: rows [T, cp, h, s, dcp]} of a MOSE thermo.dat."""
    out, cur = {}, None
    for line in open(path):
        if line.startswith("ZONE"):
            cur = out.setdefault(line.split('"')[1], [])
            continue
        t = line.split()
        if cur is not None and len(t) == 5 and re.match(r"[-+0-9.]", t[0]):
            cur.append([float(v) for v in t])
    return {k: np.array(v) for k, v in out.items()}


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("out")
    ap.add_argument("--phase", required=True)
    ap.add_argument("--yaml", required=True)
    ap.add_argument("--T", required=True, help="TMIN:TMAX:DT [K]")
    ap.add_argument("--elements", default=TACOT)
    ap.add_argument("--p", type=float, default=P_ATM)
    ap.add_argument("--mose-thermo")
    ap.add_argument("--fuss-gas")
    ap.add_argument("--p-wall", type=float)
    ap.add_argument("--check-b1", action="store_true")
    a = ap.parse_args(argv)
    ok = True

    tmin, tmax, dT = (float(v) for v in a.T.split(":"))
    if not (tmin > 0.0 and tmax > tmin and dT > 0.0):
        raise Refusal("--T %s: TMIN:TMAX:DT with 0 < TMIN < TMAX, DT > 0" % a.T)
    n = int(round((tmax - tmin) / dT))
    Ts = [tmin + k * dT for k in range(n + 1)]
    if Ts[-1] < tmax - 1e-9 * tmax:
        Ts.append(tmax)
    elements = parse_elements(a.elements)
    if not (a.p > 0.0):
        raise Refusal("--p must be > 0")

    phase = read_phase(a.phase)
    names = [s for s, _ in phase]
    gas = ct.Solution(a.yaml)
    for s, W in phase:
        if s not in gas.species_names:
            raise Refusal("%s: species %s is not in %s (%s)" % (a.phase, s, a.yaml, gas.species_names))
        Wy = gas.molecular_weights[gas.species_index(s)]
        if abs(Wy - W) > 1e-4 * W:
            raise Refusal("%s: %s has W %.6f, %s %.6f" % (a.phase, s, W, a.yaml, Wy))
    idx = [gas.species_index(s) for s in names]
    if sorted(idx) != list(range(gas.n_species)):
        raise Refusal("%s holds species %s that %s does not name" % (a.yaml, sorted(set(gas.species_names) - set(names)),
                                                                     a.phase))
    X0 = start_composition(gas, names, elements)
    print("pyrolysis_gas_table.py: %d species (%s), elements %s, p %.6g Pa, T %.6g..%.6g K every %.6g K (%d rows)"
          % (len(names), " ".join(names), " ".join("%s %.6g" % kv for kv in elements.items()), a.p, Ts[0], Ts[-1], dT,
             len(Ts)))
    print("  start composition (mole amounts): %s" % ", ".join("%s %.6g" % kv for kv in X0.items()))

    rows = []
    for T in Ts:
        y = equilibrium(gas, T, a.p, X0)
        rows.append([y[i] for i in idx])
    rows = np.array(rows)
    neg, ssum = float(rows.min()), float(np.max(np.abs(rows.sum(axis=1) - 1.0)))
    good = neg >= 0.0 and ssum <= 1e-12
    ok &= good
    print("rows: smallest mass fraction %.3e, largest |sum - 1| %.3e (>= 0, <= 1e-12)  %s"
          % (neg, ssum, "PASS" if good else "FAIL"))

    # MOSE interpolates the rows linearly in T: its error at the midpoints
    worst = (0.0, 0.0, 0.0)
    for k in range(len(Ts) - 1):
        Tm = 0.5 * (Ts[k] + Ts[k + 1])
        ye = equilibrium(gas, Tm, a.p, X0)
        he = gas.enthalpy_mass
        yi = np.zeros(gas.n_species)
        yi[idx] = 0.5 * (rows[k] + rows[k + 1])
        gas.TPY = Tm, a.p, yi
        d = abs(gas.enthalpy_mass - he)
        if d > worst[0]:
            worst = (d, Tm, float(np.max(np.abs(yi - ye))))
    print("linear interpolation in T (MOSE's): largest |h(y interpolated) - h(y in equilibrium)| at the midpoints "
          "%.4e J/kg at %.1f K (largest |dy| %.3e), reported" % worst)

    if a.mose_thermo:
        th = read_mose_thermo(a.mose_thermo)
        dmax = (0.0, "", 0.0)
        for s in names:
            if s not in th:
                raise Refusal("%s: no zone for %s" % (a.mose_thermo, s))
            z = th[s]
            sp = gas.species(gas.species_index(s))
            for T in np.arange(max(200.0, z[0, 0]), min(z[-1, 0], sp.thermo.max_temp) + 1.0, 100.0):
                hc = sp.thermo.h(T) / gas.molecular_weights[gas.species_index(s)]
                d = abs(hc - float(np.interp(T, z[:, 0], z[:, 2])))
                if d > dmax[0]:
                    dmax = (d, s, T)
        good = dmax[0] <= 1.0
        ok &= good
        print("MOSE's thermo %s against %s: largest |dh| %.3e J/kg (%s at %g K; <= 1)  %s"
              % (os.path.basename(a.mose_thermo), os.path.basename(a.yaml), dmax[0], dmax[1], dmax[2],
                 "PASS" if good else "FAIL"))

    if a.fuss_gas:
        zones = read_fuss_gas(a.fuss_gas)
        z = zones[sorted(zones)[0]]
        tlo, thi = z[0, 0], z[-1, 0]
        if Ts[0] > tlo or Ts[-1] < thi:
            raise Refusal("the grid %.6g..%.6g K does not cover %s's %.6g..%.6g K: hydra refuses such a "
                          "pyrolysis-gas-file" % (Ts[0], Ts[-1], a.fuss_gas, tlo, thi))
        print("FUSS gas table %s: T %.6g..%.6g K, p levels %s Pa: covered by the grid  PASS"
              % (os.path.basename(a.fuss_gas), tlo, thi, " ".join("%.6g" % p for p in sorted(zones))))

        def h_file(T):
            yi = np.zeros(gas.n_species)
            yi[idx] = [float(np.interp(T, Ts, rows[:, c])) for c in range(len(names))]
            gas.TPY = T, a.p, yi
            return gas.enthalpy_mass

        print("  h(T, y(T)) - h_g^FUSS(%.6g Pa, T) [J/kg], reported: %s" % (a.p, ", ".join(
            "%g K %+.4e" % (T, h_file(T) - fuss_h(zones, a.p, T)) for T, _, _ in B1_FIXED)))
        gap = [(abs(h_file(T) - fuss_h(zones, a.p, T)), T) for T in np.arange(tlo, thi, 5.0)]
        mid = max(g for g in gap if 300.0 <= g[1] <= 1700.0)
        print("  largest |h(T, y(T)) - h_g^FUSS| %.4e J/kg at %g K over %g..%g K, %.4e J/kg at %g K over 300..1700 K"
              % (max(gap)[0], max(gap)[1], tlo, thi, mid[0], mid[1]))
        if a.p_wall:
            dF = max(abs(fuss_h(zones, a.p_wall, T) - fuss_h(zones, a.p, T)) for T in np.arange(tlo, thi, 25.0))
            dE = (0.0, 0.0)
            for T in np.arange(max(tlo, Ts[0]), min(thi, Ts[-1]), 25.0):
                y1 = equilibrium(gas, T, a.p, X0)
                h1 = gas.enthalpy_mass
                equilibrium(gas, T, a.p_wall, X0)
                gas.TPY = T, a.p, gas.Y
                if abs(gas.enthalpy_mass - h1) > dE[0]:
                    dE = (abs(gas.enthalpy_mass - h1), T)
            print("  p %.6g -> %.6g Pa: FUSS's h_g moves by at most %.3e J/kg (its zones, linear in p); the "
                  "equilibrium composition's h by %.3e J/kg (at %g K), reported" % (a.p, a.p_wall, dF, dE[0], dE[1]))
        if a.check_b1:
            if parse_elements(TACOT) != elements:
                raise Refusal("--check-b1 holds for TACOT's elements %s only" % TACOT)
            full = [s for s in ct.Species.list_from_file("nasa_gas.yaml")
                    if set(s.composition) <= {"C", "H", "O"} and s.charge == 0]
            g2 = ct.Solution(thermo="ideal-gas", species=full)
            acet = [s for s in g2.species_names if s.split(",")[0] == "C2H2"][0]
            Xf = {"CO": elements["O"], acet: (elements["C"] - elements["O"]) / 2.0,
                  "H2": (elements["H"] - (elements["C"] - elements["O"])) / 2.0}
            y2000 = equilibrium(g2, 2000.0, P_ATM, Xf)
            for T, ref, nd in B1_FIXED:
                g2.TPY = T, P_ATM, y2000
                v = g2.enthalpy_mass - fuss_h(zones, P_ATM, T)
                good = abs(v - ref) <= half_unit(ref, nd)
                ok &= good
                print("  check-b1 (%d species): h(y_2000, %g K) - h_g^FUSS = %+.4e J/kg, reference %+.3g (+-%.3g)  %s"
                      % (len(full), T, v, ref, half_unit(ref, nd), "PASS" if good else "FAIL"))
            for T, ref_eq, ref_f in B1_PAIRS:
                equilibrium(g2, T, P_ATM, Xf)
                heq = g2.enthalpy_mass
                hf = fuss_h(zones, P_ATM, T)
                good = abs(heq - ref_eq) <= half_unit(ref_eq, 4) and abs(hf - ref_f) <= half_unit(ref_f, 4)
                ok &= good
                print("  check-b1 pair at %g K: equilibrium %+.4e (reference %+.4g), FUSS %+.4e (reference %+.4g) J/kg  %s"
                      % (T, heq, ref_eq, hf, ref_f, "PASS" if good else "FAIL"))

    md5 = hashlib.md5(open(a.yaml, "rb").read()).hexdigest()
    with open(a.out, "w") as fh:
        fh.write("// [MOSE-Coupled-Wall] pyrolysis-gas-file: the gas-phase equilibrium of the pyrolysis elements (mole "
                 "fractions %s)\n" % " ".join("%s %.6g" % kv for kv in elements.items()))
        fh.write("// at %.17g Pa among MOSE's species, Cantera %s, thermo of %s (md5 %s);\n"
                 % (a.p, ct.__version__, os.path.basename(a.yaml), md5))
        fh.write("// hydra tools/pyrolysis_gas_table.py --T %s. Rows: T [K], then the mass fraction of each species "
                 "of the next line\n" % a.T)
        fh.write("species %s\n" % " ".join(names))
        for T, r in zip(Ts, rows):
            fh.write("%.17g %s\n" % (T, " ".join("%.17g" % v for v in r)))
    print("written %s (%d rows)" % (a.out, len(Ts)))
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv[1:]))
    except Refusal as exc:
        print("[pyrolysis_gas_table.py] refused: %s" % exc)
        sys.exit(1)
