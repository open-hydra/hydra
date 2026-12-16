#!/usr/bin/env python3
"""igloo-exchange: MOSE and a time-accurate IGLOO take each time step together, stage by stage (RK3).

usage: check.py <run-dir>   (the run's log: <run-dir>/run.log)

Oracle: the exchange of the box as ordinary differential equations, from the INPUT files and the population alone,
independent of both integrators, integrated here by the classic RK4 with 32 substeps per step of the run (V: box volume,
m_g = rho_g V, M = N m_p summed over the parcels; the gas's speed u and specific energy e, the parcels' v and T_p):
  tau = rho_p d^2 / (18 mu(T_g)),  F = M (u - v) / tau,  Q = N Nu k(T_g) pi d (T_g - T_p),  Nu = 2 (Stokes)
  dv/dt = F/M,  du/dt = -F/m_g,  dT_p/dt = Q/(M c_p),  de/dt = (F (u - v) - Q)/m_g,  T_g = the T of e
mu and k from INPUT/gas-transport.dat, e(T) = h(T) - R T from INPUT/gas-thermo.dat, linear between integer kelvins as
FLINT; R = the gas field's (FLINT's own). With constant properties the temperatures relax as exp(-(1 + phi_T) t/tau_T),
tau_T = rho_p d^2 c_p/(6 Nu k), phi_T = M c_p/(m_g c_v) (README); here the gas cools by 23 K, mu by 4 %, k by 5 %.
Round-off (energy_floor.py): MOSE keeps primitives and FLINT (v2.1.1, hydra's range 2.1) inverts the tabulated
energy exactly, so the energy books hold to the round-off of the box's sums (400 cells, four sums a book): at most
2.4e-12 of the run's exchange and 5.6e-10 of a step's; RK3 at MOSE's step differs from the oracle by 2.8e-9
(momentum) and 5e-10 (energy, temperatures); the oracle's own error is below 3e-13. The books (B) are the two solvers'
own states: the gas's report lines and IGLOO's parcels in flight (igloo-parcels, parcel_totals); no parcel reaches a
face (0.75 mm from a cell centre 2.5 mm from it), so nothing bounces or exits. Prints PASS/FAIL lines; exits 1 on any
FAIL."""
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import mi2check as m

NU = 2.0             # Stokes heat (IGLOO and ICE heat-transfer = Stokes)
SUB = 32             # oracle: RK4 substeps per step of the run
HEADER = 'material group x y z u v w T d N'.split()   # the population's header; the group column is optional
TOL_TAU = 1e-9       # A0  slack of the bracket of the last step's reported tau (the oracle's tau at its two ends)
TOL_STEP = 1e-10     # A1  each step: the gas's momentum gain vs F dt of the report (round-off; last-stage books: 2e-6)
TOL_OR = 1e-7        # A1, A2, A5  the run vs the oracle (RK3 at MOSE's step: 2.8e-9 at most)
TOL_EN = 1e-11       # A2, B2  energy books over the run (round-off of the box's sums: 2.4e-12 at most)
TOL_EN_STEP = 1e-9   # B2  energy books of each step (round-off of the box's sums: 5.6e-10 of the smallest step's)
TOL_YZ = 1e-10       # A1  |dp_y|, |dp_z| relative to dp_x
TOL_UNI = 1e-10      # A4  spread of the gas speed over the cells
TOL_POP = 1e-12      # B0  the parcels' mass and momentum at the start vs the population file (text read, sum of 400)
TOL_MASS = 1e-14     # B1  the parcels' mass in flight, end vs start (constant N and m, summed in slot order)
TOL_BOOKS = 1e-13    # B1  momentum of gas + parcels: its change over the run and in each step, of M v0
NON_VAC = 0.05       # A3  gas speed gained, fraction of v0 (0.142 expected)
NON_VAC_T = 1.0      # A3  the gas cools by at least this [K] (23 K expected)


def rows(path, n):
    """The numeric rows of an ATLAS table with at least n columns, their first n."""
    out = []
    for line in open(path):
        f = line.split()
        if len(f) >= n:
            try:
                out.append([float(x) for x in f[:n]])
            except ValueError:
                pass
    return out


class Gas:
    """FLINT's tables of the gas: linear between the rows of integer kelvins."""

    def __init__(self, inp, R):
        th, tr = rows(inp + 'gas-thermo.dat', 3), rows(inp + 'gas-transport.dat', 3)
        if th[0][0] != tr[0][0] or any(r[0] != th[0][0] + i for i, r in enumerate(th)):
            m.die('the gas tables are not on the same integer-kelvin rows')
        self.t0, self.R = int(th[0][0]), R
        self.h, self.mu, self.k = [r[2] for r in th], [r[1] for r in tr], [r[2] for r in tr]

    def lin(self, col, T):
        i = int(T) - self.t0
        return col[i] + (col[i + 1] - col[i]) * (T - int(T))

    def e(self, T):
        return self.lin(self.h, T) - self.R * T

    def T(self, e, guess):
        """The inverse of e(T), piecewise linear: exact."""
        i = int(guess)
        while e < self.e(i):
            i -= 1
        while e >= self.e(i + 1):
            i += 1
        return i + (e - self.e(i)) / (self.e(i + 1) - self.e(i))


def main():
    run = sys.argv[1]
    inp = run + '/INPUT/'
    ini = m.read_ini(run + '/input.ini')
    txt = m.read_log(run + '/run.log')
    st = m.report(txt)
    n = int(ini['HYDRA-Parameters']['N-coupling'].split()[-1])

    # the population and the gas at the start
    lines = [l.split() for l in open(inp + 'part-population.txt').read().split('\n') if l.strip()]
    if lines[0] not in (HEADER, HEADER[:1] + HEADER[2:]):
        m.die('P0 population: the header is %s, not %s with or without group' % (' '.join(lines[0]), ' '.join(HEADER)))
    c = {name: i for i, name in enumerate(lines[0])}
    rows_p = lines[1:]
    g, vol = m.field(inp + 'gas-ic.tec')
    rho = [sum(x) for x in zip(*[v for k, v in g.items() if k.startswith('rho')])]
    mat = ini['igloo-exchange']['material']
    Tp0, d, v0 = float(rows_p[0][c['T']]), float(rows_p[0][c['d']]), float(rows_p[0][c['u']])
    rho_p = m.at(m.zones(inp + 'part-properties.dat', 2)[mat], Tp0)
    cp = m.at(m.zones(inp + 'part-properties.dat', 1)[mat], Tp0)
    Ntot = sum(float(r[c['N']]) for r in rows_p)
    mp = rho_p * math.pi / 6.0 * d ** 3
    M = Ntot * mp
    mg = sum(r * v for r, v in zip(rho, vol))
    phi = M / mg
    m.claim(len(rows_p) == len(vol) and all(r[0] == mat and ('group' not in c or r[c['group']] == '1') for r in rows_p),
            'P0 population: %d parcels of %s (group 1), for %d cells, phi %.12f' % (len(rows_p), mat, len(vol), phi))
    f, _ = m.field(run + '/OUTPUT/gas-field.tec')
    gas = Gas(inp, sum(f['R']) / len(f['R']))
    T0 = sum(g['p']) / len(g['p']) / (rho[0] * gas.R)
    u0 = sum(g['u']) / len(g['u'])
    print('      gas: m_g %.12e kg, R %.9f J/(kg K) (the field), T %.9f K; parcels: M %.12e kg, c_p %.3f, T %.3f K'
          % (mg, gas.R, T0, M, cp, Tp0))

    # the schedule and the report
    m.claim('MOSE and IGLOO share each time step, stage by stage (3 stages)' in txt,
            'R0 schedule: MOSE and IGLOO share each time step, stage by stage')
    m.claim('FROZEN' not in txt, 'R0 no frozen source')
    if len(st) != n or any('F' not in s or 'tau' not in s or 'p1' not in s for s in st):
        m.die('R1 report: %d steps with igloo-to-gas and its relaxation time, %d expected' % (len(st), n))
    m.claim(all(b['t0'] == a['t1'] for a, b in zip(st, st[1:])), 'R1 report: %d steps, the clock continuous' % n)

    # the oracle at the ends of every step of the run
    def rhs(y, Tg):
        mu, k = gas.lin(gas.mu, Tg), gas.lin(gas.k, Tg)
        F = M * (y[0] - y[1]) * 18.0 * mu / (rho_p * d * d)
        Q = Ntot * NU * k * math.pi * d * (Tg - y[3])
        return [-F / mg, F / M, (F * (y[0] - y[1]) - Q) / mg, Q / (M * cp)]

    y, Tg = [u0, v0, gas.e(T0), Tp0], T0
    orc = [(y[:], Tg)]
    for s in st:
        h = (s['t1'] - s['t0']) / SUB
        for _ in range(SUB):
            k1 = rhs(y, Tg)
            ya = [a + 0.5 * h * b for a, b in zip(y, k1)]
            k2 = rhs(ya, gas.T(ya[2], Tg))
            yb = [a + 0.5 * h * b for a, b in zip(y, k2)]
            k3 = rhs(yb, gas.T(yb[2], Tg))
            yc = [a + h * b for a, b in zip(y, k3)]
            k4 = rhs(yc, gas.T(yc[2], Tg))
            y = [a + h / 6.0 * (b + 2.0 * c + 2.0 * e + f_) for a, b, c, e, f_ in zip(y, k1, k2, k3, k4)]
            Tg = gas.T(y[2], Tg)
        orc.append((y[:], Tg))
    (u, v, e, Tp), Tg = orc[-1]
    t = st[-1]['t1'] - st[0]['t0']
    print('      oracle at t = %.9e s: u %.12e m/s, v %.12e m/s, T_g %.9f K, T_p %.9f K' % (t, u, v, Tg, Tp))

    # S0 the sign: parcels faster than the gas speed it up in the first step
    m.claim(v0 > u0 and st[0]['p1'][0] - st[0]['p0'][0] > 0.0 and st[0]['F'][0] > 0.0,
            'S0 sign: parcels at %g m/s in gas at %g m/s: the first step gains %.6e kg m/s, IGLOO hands %.6e N'
            % (v0, u0, st[0]['p1'][0] - st[0]['p0'][0], st[0]['F'][0]))
    # S1 the energy's sign: parcels colder than the gas take its heat in the first step (the drag work is 1e-5 of it)
    m.claim(Tp0 < T0 and st[0]['E1'] - st[0]['E0'] < 0.0 and st[0]['Q'] < 0.0,
            'S1 sign: parcels at %g K in gas at %.3f K: the first step changes the gas energy by %.6e J, IGLOO hands '
            '%.6e W' % (Tp0, T0, st[0]['E1'] - st[0]['E0'], st[0]['Q']))

    # A0 the relaxation time of the last step: that of the gas IGLOO saw last, between the oracle's at the step's ends
    taus = [rho_p * d * d / (18.0 * gas.lin(gas.mu, T)) for T in (orc[-2][1], orc[-1][1])]
    lo, hi = min(taus) * (1.0 - TOL_TAU), max(taus) * (1.0 + TOL_TAU)
    m.claim(lo <= st[-1]['tau'] <= hi, 'A0 tau: the last step reports %.12e s, the oracle %.12e .. %.12e s'
            % (st[-1]['tau'], taus[0], taus[1]))

    # A1 momentum
    worst = max(abs((s['p1'][0] - s['p0'][0]) / (s['F'][0] * (s['t1'] - s['t0'])) - 1.0) for s in st)
    m.claim(worst <= TOL_STEP, 'A1 momentum: every step gains Fx dt, worst rel.err %.2e (tol %.0e)' % (worst, TOL_STEP))
    dP = [b - a for a, b in zip(st[0]['p0'], st[-1]['p1'])]
    m.judge('A1 momentum', dP[0], mg * (u - u0), TOL_OR, 'the gas gained vs the oracle, t = %.9e s' % t)
    m.claim(max(abs(dP[1]), abs(dP[2])) <= TOL_YZ * abs(dP[0]), 'A1 momentum: |dp_y|, |dp_z| <= %.0e |dp_x|' % TOL_YZ)

    # A2 energy
    dE = st[-1]['E1'] - st[0]['E0']
    m.judge('A2 energy', dE, sum(s['Q'] * (s['t1'] - s['t0']) for s in st), TOL_EN, 'the gas gained vs sum Q dt')
    m.judge('A2 energy', dE, mg * (e - gas.e(T0) + 0.5 * (u * u - u0 * u0)), TOL_OR, 'the gas gained vs the oracle')

    # B the books of both solvers' states: what the gas gains, the parcels lose
    if any('parcels0' not in s for s in st):
        m.die('B report: a step without its igloo-parcels line')
    pc0, pc1 = st[0]['parcels0'], st[-1]['parcels1']
    m.judge('B0 parcels', pc0[0], M, TOL_POP, 'mass in flight at the start vs the population file')
    m.judge('B0 parcels', pc0[1], M * v0, TOL_POP, 'momentum at the start vs M v0')
    m.judge('B1 parcels', pc1[0], pc0[0], TOL_MASS, 'mass in flight at the end vs at the start')
    m.judge('B1 momentum', dP[0] + pc1[1] - pc0[1], 0.0, TOL_BOOKS, "gas + parcels, the run's change", scale=M * v0)
    worst = max(abs(s['p1'][0] - s['p0'][0] + s['parcels1'][1] - s['parcels0'][1]) for s in st) / (M * v0)
    m.claim(worst <= TOL_BOOKS, 'B1 momentum: gas + parcels in every step, worst %.2e of M v0 (tol %.0e)'
            % (worst, TOL_BOOKS))
    dEp = pc1[4] - pc0[4]
    m.judge('B2 energy', dE + dEp, 0.0, TOL_EN, "gas + parcels, the run's change", scale=dEp)
    worst = max(abs(s['E1'] - s['E0'] + s['parcels1'][4] - s['parcels0'][4]) / abs(s['parcels1'][4] - s['parcels0'][4])
                for s in st)
    m.claim(worst <= TOL_EN_STEP, "B2 energy: gas + parcels in every step, worst %.2e of the parcels' change (tol %.0e)"
            % (worst, TOL_EN_STEP))

    # A5 the temperatures: the gas's at the end (field), the parcels' change (igloo-parcels: E and P at both ends)
    Tf = sum(f['T']) / len(f['T'])
    m.judge('A5 gas temperature', Tf - T0, Tg - T0, TOL_OR, 'its change to the end vs the oracle [K]')
    dTp = (dEp - (pc1[1] ** 2 - pc0[1] ** 2) / (2.0 * pc0[0])) / (pc0[0] * cp)
    m.judge('A5 parcels\' temperature', dTp, Tp - Tp0, TOL_OR, 'its change over the run vs the oracle [K]')

    # A3 non-vacuity, A4 uniform gas
    ug = f['u']
    m.claim(sum(ug) / len(ug) >= NON_VAC * v0, 'A3 non-vacuity: the gas gained %.6e m/s (>= %g v0)'
            % (sum(ug) / len(ug), NON_VAC))
    m.claim(T0 - Tf >= NON_VAC_T, 'A3 non-vacuity: the gas cooled by %.6f K (>= %g K)' % (T0 - Tf, NON_VAC_T))
    spread = (max(ug) - min(ug)) / abs(sum(ug) / len(ug))
    m.claim(spread <= TOL_UNI, 'A4 uniform: the gas speed spreads %.2e over the cells (tol %.0e)' % (spread, TOL_UNI))
    m.done('igloo-exchange')


main()
