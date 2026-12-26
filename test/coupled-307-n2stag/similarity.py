#!/usr/bin/env python3
"""
The planar stagnation-point boundary layer of the hot-nitrogen case, without blowing, on the
case's own N2 tables (gas/fromATLAStoSolver: NASA-7 h(T), transport mu(T), k(T)), and the initial gas field built on it:

    python3 similarity.py selftest
    python3 similarity.py qw BETA P_E TW [TW ...]
    python3 similarity.py ic FIELD_IN FIELD_OUT BETA TW [--blend Y]

The equations (Lees-Dorodnitsyn, eta = sqrt(beta/(rho_e mu_e)) int rho dy, one species, kinetic energy neglected):
    (C f'')' + f f'' + rho_e/rho - f'^2 = 0,   (C/Pr g')' + f g' = 0,   g = h/h_e,   C = rho mu/(rho_e mu_e),
    f(0) = f'(0) = 0, f'(inf) = 1, g(0) = h(T_w)/h_e, g(inf) = 1,   rho_e/rho = T/T_e;
    q_w = sqrt(rho_e mu_e beta) h_e (C/Pr)_w g'(0),   u = beta x f'(eta),   rho v = -sqrt(rho_e mu_e beta) f(eta).
The edge is the stagnation point of the inflow: h_e = h_0 = h(N2, 4000 K) + V^2/2, at pressure P_E [Pa].
selftest: with C = 1, rho_e/rho = 1 and a constant Pr the equations are Hiemenz's: f''(0) = 1.23259, g'(0) = 0.49587
    (Pr 0.7) and 0.57047 (Pr 1), to 1e-5. Exit 0 on PASS.
qw: q_w and rho_e u_e C_H0 = q_w/(h_e - h_w) at each wall temperature TW [K] (beta [1/s] at the boundary layer's edge).
ic: FIELD_OUT is the MOSE field FIELD_IN (one zone, the n2stag gas mesh, pure N2 in species 1) with
    - the outer flow given the inflow's total enthalpy: T = T(h_0 - |u|^2/2), u v p kept, rho = p W/(R T);
    - below y = Y (default 3e-3 m) the similarity solution at TW, the field's p kept (TW = T_e: the adiabatic wall);
    - between 0.8 Y and Y a linear blend of the two.
    A uniform start leaves the gas that the wall stopped first on the stagnation line with excess entropy (+15 K at the
    same pressure after 10000 first-order iterations), and the boundary layer grows from nothing; both clear in
    pseudo-time only over 1e4-1e5 iterations (the local time step is set by the speed of sound). From this field MOSE
    settles in a few thousand (regen_refs.sh).
Needs numpy and scipy (solve_bvp).
"""
import os
import re
import sys

import numpy as np
from scipy.integrate import solve_bvp

HERE = os.path.dirname(os.path.abspath(__file__))
GAS = os.path.join(HERE, "gas", "fromATLAStoSolver")
RU = 8.314462618
T_E, V = 4000.0, 100.0                        # the inflow (generate.py)


def zone(path, name):
    rows, on = [], False
    for line in open(path):
        s = line.strip()
        if s.startswith("ZONE"):
            on = ('"%s"' % name) in s
            continue
        if on and s and (s[0].isdigit() or s[0] == "-"):
            rows.append([float(v) for v in s.split()])
    return np.array(rows)


class N2:
    """h(T), T(h), mu, k, cp of N2 from the case's tables, linear in T on their 1 K grid."""

    def __init__(self):
        th = zone(os.path.join(GAS, "gas-thermo.dat"), "N2")
        tr = zone(os.path.join(GAS, "gas-transport.dat"), "N2")
        self.T, self.cp_t, self.h_t = th[:, 0], th[:, 1], th[:, 2]
        self.Tt, self.mu_t, self.k_t = tr[:, 0], tr[:, 1], tr[:, 2]
        self.W = None
        for line in open(os.path.join(GAS, "gas-phase.txt")):
            t = line.split()
            if len(t) == 2 and t[0] == "N2":
                self.W = float(t[1])
        if self.W is None:
            raise SystemExit("gas-phase.txt: no N2")
        if self.W > 1.0:                      # g/mol
            self.W *= 1e-3

    def h(self, T):
        return np.interp(T, self.T, self.h_t)

    def Tof(self, h):
        return np.interp(h, self.h_t, self.T)

    def mu(self, T):
        return np.interp(T, self.Tt, self.mu_t)

    def k(self, T):
        return np.interp(T, self.Tt, self.k_t)

    def cp(self, T):
        return np.interp(T, self.T, self.cp_t)


def solve(props, gw, tol=1e-8):
    """props(g) -> (T/T_e, C, Pr); returns the solve_bvp solution of (f, f', C f'', g, (C/Pr) g')."""
    eta = np.linspace(0.0, 10.0, 2001)

    def ode(x, y):
        tr, C, Pr = props(y[3])
        fpp, gp = y[2] / C, y[4] * Pr / C
        return np.vstack([y[1], fpp, -y[0] * fpp - (tr - y[1] ** 2), gp, -y[0] * gp])

    bc = lambda a, b: np.array([a[0], a[1], b[1] - 1.0, a[3] - gw, b[3] - 1.0])
    y0 = np.zeros((5, eta.size))
    y0[0], y0[1], y0[2] = np.log(np.cosh(eta)), np.tanh(eta), 1.0 / np.cosh(eta) ** 2
    y0[3], y0[4] = gw + (1.0 - gw) * np.tanh(eta), (1.0 - gw) / np.cosh(eta) ** 2
    sol = solve_bvp(ode, bc, eta, y0, tol=tol, max_nodes=500000)
    if sol.status != 0:
        raise SystemExit("solve_bvp: %s" % sol.message)
    return sol


class Edge:
    def __init__(self, gas, pe):
        self.he = float(gas.h(T_E)) + 0.5 * V * V
        self.Te = float(gas.Tof(self.he))
        self.rho = pe * gas.W / (RU * self.Te)
        self.mu = float(gas.mu(self.Te))
        self.pr = self.mu * float(gas.cp(self.Te)) / float(gas.k(self.Te))


def real_gas(gas, edge, tw):
    def props(g):
        T = gas.Tof(np.clip(g, gas.h_t[0] / edge.he, gas.h_t[-1] / edge.he) * edge.he)
        return T / edge.Te, (edge.Te / T) * (gas.mu(T) / edge.mu), gas.mu(T) * gas.cp(T) / gas.k(T)
    return solve(props, float(gas.h(tw)) / edge.he), props


def selftest():
    ok = True
    for pr, gref in ((0.7, 0.49587), (1.0, 0.57047)):
        s = solve(lambda g: (np.ones_like(g), np.ones_like(g), np.full_like(g, pr)), 0.0, tol=1e-10)
        fpp, gp = s.y[2, 0], s.y[4, 0] * pr
        good = abs(fpp - 1.23259) <= 1e-5 and abs(gp - gref) <= 1e-5
        ok &= good
        print("%s  Hiemenz, Pr %.1f: f''(0) %.6f (1.23259), g'(0) %.6f (%.5f)" % ("PASS" if good else "FAIL", pr, fpp, gp,
                                                                               gref))
    return ok


def qw(beta, pe, tws):
    gas = N2()
    edge = Edge(gas, pe)
    pre = np.sqrt(edge.rho * edge.mu * beta)
    print("edge: T_e %.2f K, rho_e %.5f kg/m3, mu_e %.4e Pa s, Pr_e %.4f, h_e %.6e J/kg; beta %.1f 1/s, p_e %.1f Pa"
          % (edge.Te, edge.rho, edge.mu, edge.pr, edge.he, beta, pe))
    for tw in tws:
        sol, _ = real_gas(gas, edge, tw)
        q = pre * edge.he * sol.y[4, 0]
        print("T_w %7.1f K: q_w %.5e W/m2, rho_e u_e C_H0 %.5f kg/(m2 s), f''(0) C_w %.5f"
              % (tw, q, q / (edge.he - float(gas.h(tw))), sol.y[2, 0]))


def read_field(path):
    text = open(path).read().split("\n")
    names = text[0].split("=", 1)[1].split()
    zl = text[1]
    dims = [int(re.search(r"\b%s\s*=\s*(\d+)" % d, zl).group(1)) for d in "IJK"]
    body = [l for l in text[2:] if l.strip() and not l.lstrip().startswith("DATASETAUXDATA")]
    aux = [l for l in text[2:] if l.lstrip().startswith("DATASETAUXDATA")]
    vals = np.array([float(v) for l in body for v in l.split()])
    I, J, K = dims
    nn, nc = I * J * K, (I - 1) * (J - 1) * max(K - 1, 1)
    out, off = {}, 0
    for n in names:
        m = nn if n in ("x", "y", "z") else nc
        out[n] = vals[off:off + m].copy()
        off += m
    if off != vals.size:
        raise SystemExit("%s: %d values, %d expected" % (path, vals.size, off))
    return text[0], zl, names, dims, out, aux


def ic(fin, fout, beta, tw, yb):
    gas = N2()
    head, zl, names, (I, J, K), F, aux = read_field(fin)
    ni, nj = I - 1, J - 1
    xn, yn = F["x"].reshape(K, J, I)[0], F["y"].reshape(K, J, I)[0]
    xc = 0.25 * (xn[:-1, :-1] + xn[1:, :-1] + xn[:-1, 1:] + xn[1:, 1:])
    yc = 0.25 * (yn[:-1, :-1] + yn[1:, :-1] + yn[:-1, 1:] + yn[1:, 1:])
    p = F["p"].reshape(nj, ni)
    edge = Edge(gas, float(p[0, 0]))
    pre = np.sqrt(edge.rho * edge.mu * beta)
    sol, props = real_gas(gas, edge, min(tw, edge.Te))
    xs = np.linspace(0.0, 10.0, 8001)
    ys = sol.sol(xs)
    Tx = props(ys[3])[0] * edge.Te
    yph = np.concatenate([[0.0], np.cumsum(0.5 * (Tx[1:] + Tx[:-1]) / edge.Te * np.diff(xs))])
    yph *= np.sqrt(edge.rho * edge.mu / beta) / edge.rho
    species = [n for n in names if n.startswith("rho(")]
    rho = [F[n].reshape(nj, ni) for n in species]
    u, v, T = F["u"].reshape(nj, ni), F["v"].reshape(nj, ni), F["T"].reshape(nj, ni)
    for j in range(nj):
        for i in range(ni):
            y = yc[j, i]
            To = float(gas.Tof(edge.he - 0.5 * (u[j, i] ** 2 + v[j, i] ** 2)))
            ro = p[j, i] * gas.W / (RU * To)
            w = 0.0 if y >= yb else (1.0 if y < 0.8 * yb else (yb - y) / (0.2 * yb))
            e = float(np.interp(y, yph, xs))
            Ts = float(np.interp(y, yph, Tx))
            rs = p[j, i] * gas.W / (RU * Ts)
            us = beta * xc[j, i] * float(np.interp(e, xs, ys[1]))
            vs = -pre * float(np.interp(e, xs, ys[0])) / rs
            r = w * rs + (1.0 - w) * ro
            for s, a in enumerate(rho):
                a[j, i] = r if s == 0 else 0.0
            u[j, i], v[j, i] = w * us + (1.0 - w) * u[j, i], w * vs + (1.0 - w) * v[j, i]
            T[j, i] = p[j, i] * gas.W / (RU * r)
    with open(fout, "w") as fh:
        fh.write(head + "\n" + zl + "\n")
        for n in names:
            a = F[n]
            for s in range(0, a.size, 5):
                fh.write(" ".join("%.17E" % x for x in a[s:s + 5]) + "\n")
        for l in aux:
            fh.write(l + "\n")
    print("similarity.py ic: %s from %s; T_w %.2f K, beta %.1f 1/s, p_e %.1f Pa, q_w %.5e W/m2, blend at %.3g m"
          % (fout, fin, min(tw, edge.Te), beta, float(p[0, 0]), pre * edge.he * sol.y[4, 0], yb))


def main(argv):
    if argv[:1] == ["selftest"]:
        return 0 if selftest() else 1
    if argv[:1] == ["qw"] and len(argv) >= 4:
        qw(float(argv[1]), float(argv[2]), [float(a) for a in argv[3:]])
        return 0
    if argv[:1] == ["ic"] and len(argv) in (5, 7):
        yb = float(argv[6]) if len(argv) == 7 and argv[5] == "--blend" else 3e-3
        ic(argv[1], argv[2], float(argv[3]), float(argv[4]), yb)
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
