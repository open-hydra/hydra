#!/usr/bin/env python3
"""Numeric check of check.sh: the first row of every IGLOO parcel injected at the gas inlet against the gas velocity of
the face state of MOSE's inflow flux, computed here apart from both solvers.
  usage: judge.py <run-dir> <field> grain <mdot_ref> <n> <p_ref> <T_af>   gas inlet: a grain 502 of mode 2 (a 404 with
                                                                           the burn law's flux at the cell pressure)
         judge.py <run-dir> <field> 404 <T> <g> <alpha>                    gas inlet 404, static T, flux g, angle alpha
                                                                           (beta = 0)
<field> is the gas field the sweep saw (the initial condition, or the field of a restart: MOSE iterates 0 times
before the sweep, so the residual hydra-MI2 evaluates before it, Evaluate_Finest_Grid, is on that field).
<run-dir> holds INPUT/{part-bc.txt,gas-phase.txt,gas-thermo.dat} and OUTPUT/part-trajectories-A.dat.
Face state (face 1; the gas a calorically perfect mixture, cp of gas-thermo.dat, R = Runiv/W of gas-phase.txt), per
inlet cell j with the pressure p_j of the field's first column and n_j the unit normal of its face, into the domain
(the cross product of the face's diagonals, from the field's nodes: the mesh is a 0.5 degree wedge whose inlet nodes
lie off x = 0 by up to 6e-11 m, so n_j leaves the x axis by up to ~5e-8 rad, 1e-6 m/s of u_face):
  grain: g = mdot_ref (p_j/p_ref)^n; T3 of cp T3 + u^2/2 = cp T_af, u = g R T3/p_j (the root of the quadratic; MOSE's
         Newton stops at 1e-12 T_af); u_face = (g R T3/p_j) n_j
  404  : rho3 = p_j/(R T), u_n = g/rho3; u_face = u_n D/(n_j . D), D = (1, tan(alpha), tan(beta)): MOSE's face velocity
         u_n (n + E1 t + E2 b) with v/u = tan(alpha), w/u = tan(beta) and its normal component u_n (rel_fac 1)
Each parcel starts (first row of its zone, injection at the face, every inlet cell holding kV = field 2 of its
part-bc.txt record, direction normal) at kV u_face: every component within the F12.6 print (5e-7 m/s) plus 1e-9 of
|u_face|. The parcel's inlet cell is the face-1 cell of the mesh whose y range holds its first row's Y."""
import math, os, re, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from tec_cc import read_cc

RUNIV = 8314.46261815324                    # FLINT's universal gas constant
fails = 0


def verdict(ok, text):
    global fails
    if not ok:
        fails += 1
    print(('PASS  ' if ok else 'FAIL  ') + text)


def first_rows(path):
    """(X, Y, Z, U, V, W) of the first row of every zone of a trajectory file."""
    out, take = [], False
    for line in open(path, errors='replace'):
        if line.lstrip().upper().startswith('ZONE'):
            take = True
            continue
        if take:
            t = line.split()
            if len(t) >= 6:
                out.append(tuple(float(x) for x in t[:6]))
            take = False
    return out


def main():
    run, field, mode = sys.argv[1], sys.argv[2], sys.argv[3]
    par = [float(x) for x in sys.argv[4:]]
    W = float(open(os.path.join(run, 'INPUT', 'gas-phase.txt')).read().split()[-1])
    R = RUNIV / W
    rows = [l.split() for l in open(os.path.join(run, 'INPUT', 'gas-thermo.dat')) if re.match(r'\s*[0-9]', l)]
    cps = {float(r[1]) for r in rows}
    cp = cps.pop()
    verdict(not cps, f'gas-thermo.dat: one cp ({cp} J/(kg K)) at every temperature, a calorically perfect gas')
    kv = {float(l.split()[1]) for l in open(os.path.join(run, 'INPUT', 'part-bc.txt'))
          if len(l.split()) > 6 and not re.match(r'^\s*\d+\s+\d+\s+\d+\s+\d+\s+\d+\s+\d+\s*$', l)}
    verdict(len(kv) == 1, f'part-bc.txt: one kV on every inlet record ({sorted(kv)})')
    kv = kv.pop()
    f = read_cc(field)
    p = f['p'][0, :, 0]                                  # the first column, i = 1 (K = 1)
    yn = f['y'][0, :, 0]                                 # its face nodes, j = 1..J
    P = np.stack([f['x'][:, :, 0], f['y'][:, :, 0], f['z'][:, :, 0]], axis=-1)   # the face-1 nodes, [k, j, xyz]
    nrm = np.cross(P[1, 1:] - P[0, :-1], P[0, 1:] - P[1, :-1])
    nrm = nrm / np.linalg.norm(nrm, axis=1)[:, None]
    nrm = nrm * np.sign(nrm[:, 0])[:, None]                # into the domain: + x
    rows = first_rows(os.path.join(run, 'OUTPUT', 'part-trajectories-A.dat'))
    verdict(len(rows) > 0, f'{len(rows)} parcels in part-trajectories-A.dat')
    worst, nbad, ex = 0.0, 0, None
    for x, y, z, u, v, w in rows:
        j = int(np.searchsorted(yn, y, side='right')) - 1
        j = min(max(j, 0), len(p) - 1)
        if mode == 'grain':
            mref, n, pref, taf = par
            g = mref * (p[j] / pref) ** n
            a2 = (g * R / p[j]) ** 2
            t3 = (-cp + math.sqrt(cp * cp + 2.0 * a2 * cp * taf)) / a2
            uf = tuple(g * R * t3 / p[j] * nrm[j])
        else:
            t, g, alpha = par
            un = g * R * t / p[j]
            d = np.array([1.0, math.tan(alpha), 0.0])
            uf = tuple(un * d / np.dot(nrm[j], d))
        want = tuple(kv * c for c in uf)
        tol = 5.0e-7 + 1.0e-9 * math.sqrt(sum(c * c for c in uf))
        err = max(abs(a - b) for a, b in zip((u, v, w), want))
        if err > worst:
            worst, ex = err, (j + 1, (u, v, w), want)
        if err > tol:
            nbad += 1
    if ex:
        print(f'      worst parcel: inlet cell j = {ex[0]}, first row ({ex[1][0]:.6f}, {ex[1][1]:.6f}, {ex[1][2]:.6f}) '
              f'm/s, kV u_face ({ex[2][0]:.6f}, {ex[2][1]:.6f}, {ex[2][2]:.6f}) m/s')
    verdict(rows and nbad == 0, f'{len(rows) - nbad} of {len(rows)} parcels start at kV u_face ({mode}; worst '
            f'component difference {worst:.2e} m/s, tolerance 5e-7 + 1e-9 |u_face|)')
    sys.exit(1 if fails else 0)


if __name__ == '__main__':
    main()
