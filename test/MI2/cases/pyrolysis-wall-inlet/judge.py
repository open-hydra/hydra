#!/usr/bin/env python3
"""Numeric checks of check.sh: what the coupler hands IGLOO on a pyrolysing wall (504) loaded with part, and what IGLOO
injects from it. Prints PASS/FAIL lines with the numbers compared; exits 1 on any FAIL.
  usage: judge.py <leg-dir> first|steady|inert
<leg-dir> holds input.ini, MESH/mesh.tec, INPUT/{gas-bc.txt,part-bc.txt,gas-ic.tec,gas-phase.txt} and run/{run.log,
OUTPUT/gas-wall.tec,OUTPUT/part-injection-A.dat}.

Oracle, apart from ATLAS (which wrote INPUT/) and from both solvers: the HTPB law of MOSE (Lib_GSI.f90 GSI_HTPB; the
constants below, as MOSE's test 2D/viscous/ablating-wall/gsi_models.py mirrors them) times the binder volume fraction
b of input.ini, mdot(T) = b rho A exp(-Ea/(Runiv T)) (A, Ea of T <= Ts, else the second pair), and the heat it absorbs
q(T) = mdot(T) (dh + cp (T - Ti)). The column at rest, isothermal at the wall temperature, conducts nothing into the
wall, so the wall's balance is q(Tw) = qrad: Tw by bisection, g = mdot(Tw), the blowing velocity g/rho_w along the
wall normal into the gas, rho_w = p/(R Tw), R = Runiv/W of gas-phase.txt. krho' = krho/(1 - krho_tot) and kV come
from the [fuel-part] keys of input.ini; the face areas as IGLOO computes cell%area (IO.f90: the mean of the two
j-faces of the wall-row hexahedron, each quad split along a diagonal), the normals from the mesh nodes.

Claims (a)-(e) of check.sh, and the deck:
  deck   : the 401 records of part-bc.txt hold krho' (field 1) and kV (field 2) of input.ini to 1e-15, on the cells of
           [fuel-part] only; the 504 records of gas-bc.txt hold b and qrad of input.ini on all eight wall cells; the
           initial field's temperature p/(rho R) is Tw of the oracle to 1e-12 (the inert leg: the 8 K it was set to).
  wall   : MOSE's wall file: mdot = b x the HTPB law at the Tw it reports, to 1e-9 (MOSE's own test's band), on every
           wall cell; the eight cells blow the same flux to 1e-12 (first) -- the two patches differ by part's keys
           alone.
  (a)    : every ' [MI2-report] igloo-inlet-mdot <sum> <n>' line counts n = the 401 cells and its sum is the wall's
           blown flux x area over them: against MOSE's wall file (the last line) and against g x SUM(area) of the
           oracle (every line). first: 1e-12 and 1e-11 (measured 0 and 8.4e-16); steady: 1e-9 and 1e-3 (measured
           8.5e-12, and 1.0e-4 and 8.3e-5: the column after 400 and 800 iterations; 1e-3 is the band of MOSE's own
           test for the closed form). The wall file is MOSE's state after its last update, the handed flux that of
           the last flux evaluation (the last Runge-Kutta stage), hence the 1e-9 of steady.
  (b)    : the parcels of IGLOO's injection file (the last sweep's) carry krho' x the last report's sum in all, and
           those of each 401 cell krho' x its mdot x area of the wall file: the file prints mdot with 9 digits, so
           to 1e-8 (measured 2.0e-9 first; 3.0e-10 in all, 2.8e-9 per cell steady).
  (c)    : each parcel's first velocity (U, V, W) is kV x mdot/rho_w x n of its cell: first with the oracle's g and
           rho_w, steady with mdot, pw and Tw of the wall file; within the F12.6 print, 5e-7 m/s, plus 1e-9 |u|
           (measured 2.0e-7 and 1.1e-7 m/s). A coupler that hands the velocity of the injection cell gives 0 at the
           first sweep (the gas at rest), one that leaves kV out 1.25 times the value.
  (d)    : every parcel starts on face 3 inside a 401 cell of [fuel-part], and every 401 cell injects: none from
           [fuel-bare], whose 504 records blow the same gas.
  (e)    : inert: MOSE's wall file holds mdot = 0 on every wall cell (the surface inert), every report line has the
           sum 0 with n = the 401 cells, and every parcel carries mdot = 0 at rest: nothing is injected."""
import math
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import mi2check as m

RUNIV = 8314.46261815324                    # FLINT's universal gas constant [J/(kmol K)]
# HTPB: MOSE src/lib/physics/Lib_GSI.f90 (cp_HTPB ... rho_HTPB, GSI_HTPB)
HTPB = dict(cp=1632.0, dh=1.1e6, Ti=298.15, rho=960.0, A1=3.965, Ea1=55.8564e6, A2=11.04e-3, Ea2=20.54344e6, Ts=722.0)
GUIDE = {3: (6, 2, 1, 5), 4: (4, 3, 7, 8)}  # IGLOO geometry.f90 guide: the vertices of faces 3 and 4
CELL_CODES = {0, 300, 301, 400, 401, 402, 403, 411, 413, 504}
PAY = {401: 1, 402: 1, 403: 1, 411: 1, 413: 1, 504: 1}   # payload lines after a record header


def mdot_htpb(T, b):
    c = HTPB
    A, Ea = (c['A1'], c['Ea1']) if T <= c['Ts'] else (c['A2'], c['Ea2'])
    return b * c['rho'] * A * math.exp(-Ea / (RUNIV * T))


def q_htpb(T, b):
    return mdot_htpb(T, b) * (HTPB['dh'] + HTPB['cp'] * (T - HTPB['Ti']))


def wall_temperature(qrad, b, lo=300.0, hi=2500.0):
    """The root of b q_HTPB(T) = qrad by bisection (q increases with T)."""
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if q_htpb(mid, b) < qrad:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def records(path):
    """[(i, j, k, face, code, payload fields)] of a one-block bc file."""
    lines = [l for l in open(path).read().splitlines() if l.strip()]
    out, n = [], 0
    while n < len(lines):
        t = lines[n].split()
        b, i, j, k, f, code = (int(x) for x in t)
        npay = PAY.get(code, 0)
        pay = lines[n + 1].replace(',', ' ').split() if npay else []
        out.append((i, j, k, f, code, pay))
        n += 1 + npay
    return out


def tec_block(path):
    """{name: values} of a one-zone Tecplot BLOCK file (nodal x, y, z; the rest cell-centred) and (I, J, K)."""
    lines = open(path).read().split('\n')
    names = re.findall(r'"([^"]+)"', lines[0]) or lines[0].split('=', 1)[1].split()
    I, J, K = (int(re.search(r'\b%s=\s*(\d+)' % c, lines[1]).group(1)) for c in 'IJK')
    vals = [float(x) for l in lines[2:] if l.strip() and not re.match(r'\s*[A-Za-z]', l) for x in l.split()]
    nn = I * J * K
    nc = max(I - 1, 1) * max(J - 1, 1) * max(K - 1, 1)
    out, pos = {}, 0
    for q, name in enumerate(names):
        c = nn if q < 3 else nc
        out[name] = vals[pos:pos + c]
        pos += c
    return out, (I, J, K)


def wall_face3(mesh):
    """Per wall cell i = 1..NX of face 3 (j = 1, k = 1): IGLOO's cell%area, the unit normal into the gas, and the x
    range of the face."""
    d, (I, J, K) = tec_block(mesh)
    P = lambda i, j, k: [d['x'][i + j * I + k * I * J], d['y'][i + j * I + k * I * J], d['z'][i + j * I + k * I * J]]
    sub = lambda a, b: [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    cross = lambda a, b: [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    norm = lambda a: math.sqrt(a[0] ** 2 + a[1] ** 2 + a[2] ** 2)
    cells = []
    for i in range(1, I):
        j, k = 1, 1                                        # the hexahedron (i, 1, 1): IGLOO getVertices order
        V = {1: P(i - 1, j - 1, k - 1), 2: P(i - 1, j - 1, k), 3: P(i - 1, j, k), 4: P(i - 1, j, k - 1),
             5: P(i, j - 1, k - 1), 6: P(i, j - 1, k), 7: P(i, j, k), 8: P(i, j, k - 1)}
        area = 0.0
        for f in (3, 4):                                    # computeArea: triangles (g1, g2, g3) + (g1, g4, g3)
            g, a = GUIDE[f], 0.0
            for q in (2, 4):
                a = norm(cross(sub(V[g[q - 1]], V[g[0]]), sub(V[g[2]], V[g[q - 1]]))) + a
            area += a / 2
        area *= 0.5
        n = cross(sub(V[6], V[1]), sub(V[2], V[5]))         # the diagonals of the wall face (j = 0 nodes)
        n = [c / norm(n) for c in n]
        inward = sub([sum(V[q][c] for q in V) / 8 for c in range(3)], [sum(V[q][c] for q in (1, 2, 5, 6)) / 4
                                                                       for c in range(3)])
        if sum(a * b for a, b in zip(n, inward)) < 0:
            n = [-c for c in n]
        cells.append({'area': area, 'n': n, 'x0': min(V[1][0], V[5][0]), 'x1': max(V[1][0], V[5][0])})
    return cells


def wall_file(path):
    """pw, Tw, mdot per cell of the face-3 zone of MOSE's wall file, in i order."""
    d, (I, J, K) = tec_block(path)
    return {k: d[k] for k in ('pw', 'Tw', 'mdot')}


def injection(path):
    """[(X, Y, Z, U, V, W, mdot)] of the parcels of IGLOO's injection file."""
    out = []
    for line in open(path, errors='replace'):
        t = line.split()
        if len(t) == 12 and not line.lstrip()[:1].isalpha():
            v = [float(x) for x in t]
            out.append((v[0], v[1], v[2], v[3], v[4], v[5], v[9]))
    return out


def report_lines(log):
    return [(float(t[2]), int(t[3])) for t in (l.split() for l in open(log, errors='replace'))
            if len(t) == 4 and t[0] == '[MI2-report]' and t[1] == 'igloo-inlet-mdot']


def end():
    """Exit 1 on any FAIL line (check.sh counts the lines and prints the summary)."""
    sys.exit(1 if m._count[1] else 0)


def main():
    if len(sys.argv) != 3 or sys.argv[2] not in ('first', 'steady', 'inert'):
        sys.exit(__doc__)
    leg, mode = sys.argv[1], sys.argv[2]
    run = os.path.join(leg, 'run')
    ini = m.read_ini(os.path.join(leg, 'input.ini'))
    fp = ini['fuel-part']
    krho = float(fp['part-krho'])
    krho_tot = sum(float(v) for k, v in fp.items() if k.endswith('-krho'))
    kp, kv = krho / (1.0 - krho_tot), float(fp['part-kV'])
    b, qrad = float(fp['binder-volume-fraction']), float(fp['qrad'])
    p0 = float(ini['ICB-Block1']['p'])
    R = RUNIV / float(open(os.path.join(leg, 'INPUT', 'gas-phase.txt')).read().split()[-1])
    Tw = wall_temperature(qrad, b)
    g = mdot_htpb(Tw, b)
    cells = wall_face3(os.path.join(leg, 'MESH', 'mesh.tec'))
    print(f'  oracle: Tw {Tw!r} K, g {g!r} kg/(s m2), rho_w {p0 / (R * Tw)!r} kg/m3, krho\' {kp!r}, kV {kv!r}')

    # --- the deck ---
    gas = [r for r in records(os.path.join(leg, 'INPUT', 'gas-bc.txt')) if r[3] == 3]
    part = [r for r in records(os.path.join(leg, 'INPUT', 'part-bc.txt')) if r[3] == 3]
    loaded = sorted(r[0] for r in part if r[4] == 401)
    pay401 = [r[5] for r in part if r[4] == 401]
    m.claim(loaded == list(range(1, len(loaded) + 1)) and 0 < len(loaded) < len(cells) and
            all(abs(float(p[0]) - kp) <= 1e-15 * kp and abs(float(p[1]) - kv) <= 1e-15 * kv for p in pay401),
            f'deck: 401 on the cells i {loaded} of face 3 ([fuel-part]), each with krho\' {kp!r} and kV {kv!r} of '
            f'input.ini; 300 on the other {len(cells) - len(loaded)}')
    q504 = 0.0 if mode == 'inert' else qrad
    m.claim(len(gas) == len(cells) and all(r[4] == 504 for r in gas) and
            all(abs(float(r[5][1]) - q504) <= 1e-15 * max(q504, 1.0) and abs(float(r[5][-1]) - b) <= 1e-15
                for r in gas),
            f'deck: 504 on all {len(cells)} cells of face 3, qrad {q504:g}, binder volume fraction {b} (last field)')
    ic, _ = tec_block(os.path.join(leg, 'INPUT', 'gas-ic.tec'))
    Tic = [pp / (rr * R) for pp, rr in zip(ic['p'], ic['rho1'])]
    Tref = 8.0 if mode == 'inert' else Tw
    m.judge('deck', max(Tic, key=lambda t: abs(t - Tref)), Tref, 1e-12, 'initial temperature p/(rho R)')

    # --- MOSE's wall ---
    w = wall_file(os.path.join(run, 'OUTPUT', 'gas-wall.tec'))
    nw = len(w['mdot'])
    m.claim(nw == len(cells), f'wall: {nw} wall cells in the wall file ({len(cells)} on face 3)')
    if mode == 'inert':
        m.claim(all(x == 0.0 for x in w['mdot']), f'(e) wall: mdot 0 on every wall cell, the surface inert '
                f'(Tw {min(w["Tw"]):.6g} to {max(w["Tw"]):.6g} K)')
    else:
        err = max(abs(md - mdot_htpb(T, b)) / mdot_htpb(T, b) for md, T in zip(w['mdot'], w['Tw']))
        m.claim(err <= 1e-9, f'wall: mdot = {b} x the HTPB law at the reported Tw on every wall cell (worst rel. '
                f'diff {err:.2e}, tol 1e-09)')
        spread = (max(w['mdot']) - min(w['mdot'])) / max(w['mdot'])
        if mode == 'first':
            m.claim(spread <= 1e-12, f'wall: the {nw} cells blow the same flux, loaded or not (spread {spread:.2e}, '
                    f'tol 1e-12)')
        else:
            print(f'  wall: spread of mdot over the {nw} cells {spread:.2e} (not judged)')

    # --- (a) the report ---
    rep = report_lines(os.path.join(run, 'run.log'))
    m.claim(bool(rep) and all(n == len(loaded) for _, n in rep),
            f'(a/d) every report line counts n = {len(loaded)}, the 401 cells, not the {len(cells)} cells of the 504 '
            f'wall: ' + (' '.join(str(n) for _, n in rep) if rep else 'no " [MI2-report] igloo-inlet-mdot" line'))
    wallA = sum(w['mdot'][i - 1] * cells[i - 1]['area'] for i in loaded) if nw == len(cells) else float('nan')
    gA = sum(g * cells[i - 1]['area'] for i in loaded)
    for s, n in rep:
        print(f'  report: sum {s:.16e} kg/s, n {n}; wall-file SUM(mdot area) {wallA:.16e}; oracle g SUM(area) '
              f'{gA:.16e}')
    if mode == 'inert':
        m.claim(bool(rep) and all(s == 0.0 for s, _ in rep), '(e) every report sum is 0: nothing handed')
    elif rep:
        tw, tc = (1e-12, 1e-11) if mode == 'first' else (1e-9, 1e-3)
        m.judge('(a) last report vs wall file', rep[-1][0], wallA, tw, 'SUM over the 401 cells of mdot x area')
        worst = max(rep, key=lambda r: abs(r[0] - gA))[0]
        m.judge('(a) every report vs closed form', worst, gA, tc, 'g x SUM(area), the worst line')
    else:
        m.claim(False, '(a) no report line to judge')

    # --- (b), (c), (d) the parcels ---
    par = injection(os.path.join(run, 'OUTPUT', 'part-injection-A.dat'))
    where = []
    for X, Y, Z, U, V, W, md in par:
        i = [q + 1 for q, c in enumerate(cells) if c['x0'] <= X <= c['x1']]
        where.append(i[0] if i else 0)
    m.claim(bool(par) and all(i in loaded for i in where) and all(abs(p[1]) <= 1e-12 for p in par) and
            set(where) == set(loaded),
            f'(d) {len(par)} parcels, all from face 3 in the 401 cells {sorted(set(where))}; none from the cells of '
            f'[fuel-bare]')
    if not par or not rep:
        m.claim(False, '(b/c) no parcels or no report line to judge')
        end()
    if mode == 'inert':
        m.claim(all(p[6] == 0.0 and p[3:6] == (0.0, 0.0, 0.0) for p in par),
                '(e) every parcel carries mdot 0 and starts at rest: nothing is injected')
        end()
    m.judge('(b) parcels vs report', sum(p[6] for p in par), kp * rep[-1][0], 1e-8, 'SUM of the parcels\' mdot vs '
            'krho\' x the last report sum')
    worst = 0.0
    for i in loaded:
        s = sum(p[6] for p, c in zip(par, where) if c == i)
        worst = max(worst, abs(s - kp * w['mdot'][i - 1] * cells[i - 1]['area']) / (kp * w['mdot'][i - 1] *
                                                                                      cells[i - 1]['area']))
    m.claim(worst <= 1e-8, f'(b) each 401 cell: its parcels carry krho\' x mdot x area of the wall file (worst rel. '
            f'diff {worst:.2e}, tol 1e-08)')
    worst, nbad, ex = 0.0, 0, None
    for p, i in zip(par, where):
        c = cells[i - 1]
        if mode == 'first':
            ub = g / (p0 / (R * Tw))
        else:
            ub = w['mdot'][i - 1] / (w['pw'][i - 1] / (R * w['Tw'][i - 1]))
        want = [kv * ub * nc for nc in c['n']]
        err = max(abs(a - b_) for a, b_ in zip(p[3:6], want))
        tol = 5e-7 + 1e-9 * kv * ub
        if err > worst:
            worst, ex = err, (i, p[3:6], want)
        nbad += err > tol
    print(f'  worst parcel: cell i {ex[0]}, first velocity ({ex[1][0]:.6f}, {ex[1][1]:.6f}, {ex[1][2]:.6f}) m/s, kV x '
          f'the blowing velocity ({ex[2][0]:.7f}, {ex[2][1]:.7f}, {ex[2][2]:.7f}) m/s')
    m.claim(nbad == 0, f'(c) {len(par) - nbad} of {len(par)} parcels start at kV x mdot/rho_w along the wall normal '
            f'({"the oracle" if mode == "first" else "the wall file"}; worst component difference {worst:.2e} m/s, '
            f'tolerance 5e-7 + 1e-9 |u|)')
    end()


if __name__ == '__main__':
    main()
