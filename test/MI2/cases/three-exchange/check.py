#!/usr/bin/env python3
"""three-exchange: MOSE, ICE and a time-accurate IGLOO take each time step together, stage by stage (RK3), with the
same particles in both condensed solvers, in unequal amounts.

usage: check.py <run-dir>   (the run's log: <run-dir>/run.log)

Oracle: igloo-exchange's two-way exchange (its check.py) with the drops of both solvers as one phase, M = M_ICE +
M_IGLOO, N = N_ICE + N_IGLOO (V: box volume, m_g = rho_g V; the gas's speed u and specific energy e, the drops' v, T_p):
  tau = rho_p d^2 / (18 mu(T_g)),  F = M (u - v) / tau,  Q = N Nu k(T_g) pi d (T_g - T_p),  Nu = 2 (Stokes)
  dv/dt = F/M,  du/dt = -F/m_g,  dT_p/dt = Q/(M c_p),  de/dt = (F (u - v) - Q)/m_g,  T_g = the T of e
ICE's drag time 8 rho_p R_p/(3 rho_g C_d slip) with C_d = 24/Re, Re = 2 rho_g R_p slip/mu, and IGLOO's drag rate
pi/8 C_d d Re mu/m_p are both 18 mu/(rho_p d^2); ICE's heat 2 Nu k pi R_p per drop is IGLOO's Nu k pi d: with the same
particles the two phases keep the same speed and temperature and the gas sees their sum. mu and k from
INPUT/gas-transport.dat, e(T) = h(T) - R T from INPUT/gas-thermo.dat, linear between integer kelvins as FLINT; R the gas
field's. RK4, 32 substeps per step of the run. The books (B) are the three solvers' own states: MOSE's gas (report),
ICE's field files (INPUT/drop-ic.tec, OUTPUT/drop-field.tec), IGLOO's parcels in flight (igloo-parcels); no mass moves,
so each energy is a change on its own datum. Prints PASS/FAIL lines; exits 1 on any FAIL."""
import math
import os
import struct
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import mi2check as m

NU = 2.0             # Stokes heat in both
SUB = 32             # oracle: RK4 substeps per step of the run
HEADER = 'material group x y z u v w T d N'.split()   # the population's header; the group column is optional
TOL_SAME = 1e-12     # P0  ICE's drops vs IGLOO's parcels: diameter, speed, temperature
UNEQUAL = 0.25       # P0  |M_ICE/M_IGLOO - 1| at least: a solver's source in the other's slot of MOSE's residual shows
TOL_RATIO = 1e-10    # C0  each step: ICE's force over IGLOO's vs M_ICE/M_IGLOO
TOL_STEP = 1e-10     # A1  each step: the gas's momentum gain vs (F_ICE + F_IGLOO) dt of the report
TOL_OR = 1e-7        # A1, A2, A5  the run vs the oracle (RK3 at MOSE's step: 4.3e-9 in the model)
TOL_EN = 1e-11       # A2  the run's energy gain vs sum (Q_ICE + Q_IGLOO) dt (measured to 3.8e-14)
TOL_YZ = 1e-10       # A1  |dp_y|, |dp_z| relative to dp_x
TOL_UNI = 1e-10      # A4  spread of the gas speed over the cells
TOL_P = 1e-12        # B1  momentum of gas + ICE + IGLOO over the run, of (M_ICE + M_IGLOO) v0
TOL_E = 1e-11        # B2  energy of gas + ICE + IGLOO over the run, of the condensed change (measured to 9.3e-14)
TOL_ROW = 1e-9       # K   MOSE's and ICE's last residual rows vs the report's end
TOL_CLOCK = 1e-12    # K   IGLOO's population time vs the report's end
NON_VAC = 0.05       # A3  gas speed gained, fraction of v0
NON_VAC_T = 1.0      # A3  the gas cools by at least this [K]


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

    # IGLOO's parcels and ICE's drops at the start: the same particles
    lines = [l.split() for l in open(inp + 'part-population.txt').read().split('\n') if l.strip()]
    if lines[0] not in (HEADER, HEADER[:1] + HEADER[2:]):
        m.die('P0 population: the header is %s' % ' '.join(lines[0]))
    c = {name: i for i, name in enumerate(lines[0])}
    rows_p = lines[1:]
    mat = rows_p[0][0]
    Tp0, d, v0 = float(rows_p[0][c['T']]), float(rows_p[0][c['d']]), float(rows_p[0][c['u']])
    rho_p = m.at(m.zones(inp + 'part-properties.dat', 2)[mat], Tp0)
    cp = m.at(m.zones(inp + 'part-properties.dat', 1)[mat], Tp0)
    mp = rho_p * math.pi / 6.0 * d ** 3
    NL = sum(float(r[c['N']]) for r in rows_p)
    ML = NL * mp
    a, vol = m.ic_field(inp + 'drop-ic.tec')
    H = m.zones(inp + 'drop-properties.dat', 3)[mat]
    rho_m = m.at(m.zones(inp + 'drop-properties.dat', 2)[mat], Tp0)
    ice0 = m.family(a, vol, 1, H, 0.0)
    ME = ice0['M']
    dE = [2.0 * (3.0 * r / (4.0 * math.pi * q * rho_m)) ** (1.0 / 3.0) for r, q in zip(a['rho_p1'], a['n_p1'])]
    m.claim(abs(ME / ML - 1.0) >= UNEQUAL, 'P0 unequal loadings: M_ICE/M_IGLOO = %.6f (at least %g from 1)'
            % (ME / ML, UNEQUAL))
    m.judge('P0 same particles', max(dE), d, TOL_SAME, 'ICE\'s largest diameter vs IGLOO\'s')
    m.judge('P0 same particles', min(dE), d, TOL_SAME, 'ICE\'s smallest diameter vs IGLOO\'s')
    m.judge('P0 same particles', ice0['P'][0] / ME, v0, TOL_SAME, 'ICE\'s speed vs IGLOO\'s')
    m.judge('P0 same particles', sum(a['T_p1']) / len(a['T_p1']), Tp0, TOL_SAME, 'ICE\'s temperature vs IGLOO\'s')
    m.judge('P0 same particles', rho_m, rho_p, TOL_SAME, 'ICE\'s material density vs IGLOO\'s')
    M, N = ME + ML, ME / mp + NL

    g, _ = m.field(inp + 'gas-ic.tec')
    rho = [sum(x) for x in zip(*[v for k, v in g.items() if k.startswith('rho')])]
    mg = sum(r * v for r, v in zip(rho, vol))
    f, _ = m.field(run + '/OUTPUT/gas-field.tec')
    gas = Gas(inp, sum(f['R']) / len(f['R']))
    T0 = sum(g['p']) / len(g['p']) / (rho[0] * gas.R)
    u0 = sum(g['u']) / len(g['u'])
    print('      gas: m_g %.12e kg, T %.9f K; ICE M %.12e kg, IGLOO M %.12e kg, phi %.9f' % (mg, T0, ME, ML, M / mg))

    # the schedule and the report
    m.claim('MOSE, ICE and IGLOO share each time step, stage by stage (3 stages)' in txt,
            'R0 schedule: MOSE, ICE and IGLOO share each time step, stage by stage')
    m.claim('FROZEN' not in txt, 'R0 no frozen source')
    if len(st) != n or any(not all(k in s for k in ('F', 'tau', 'iceF', 'parcels0', 'p1')) for s in st):
        m.die('R1 report: %d steps with igloo-to-gas, ice-to-gas and igloo-parcels, %d expected' % (len(st), n))
    m.claim(all(b['t0'] == a_['t1'] for a_, b in zip(st, st[1:])), 'R1 report: %d steps, the clock continuous' % n)

    # the oracle at the ends of every step of the run
    def rhs(y, Tg):
        mu, k = gas.lin(gas.mu, Tg), gas.lin(gas.k, Tg)
        F = M * (y[0] - y[1]) * 18.0 * mu / (rho_p * d * d)
        Q = N * NU * k * math.pi * d * (Tg - y[3])
        return [-F / mg, F / M, (F * (y[0] - y[1]) - Q) / mg, Q / (M * cp)]

    y, Tg = [u0, v0, gas.e(T0), Tp0], T0
    for s in st:
        h = (s['t1'] - s['t0']) / SUB
        for _ in range(SUB):
            k1 = rhs(y, Tg)
            ya = [p + 0.5 * h * q for p, q in zip(y, k1)]
            k2 = rhs(ya, gas.T(ya[2], Tg))
            yb = [p + 0.5 * h * q for p, q in zip(y, k2)]
            k3 = rhs(yb, gas.T(yb[2], Tg))
            yc = [p + h * q for p, q in zip(y, k3)]
            k4 = rhs(yc, gas.T(yc[2], Tg))
            y = [p + h / 6.0 * (q1 + 2.0 * q2 + 2.0 * q3 + q4) for p, q1, q2, q3, q4 in zip(y, k1, k2, k3, k4)]
            Tg = gas.T(y[2], Tg)
    u, v, e, Tp = y
    t = st[-1]['t1'] - st[0]['t0']
    print('      oracle at t = %.9e s: u %.12e m/s, v %.12e m/s, T_g %.9f K, T_p %.9f K' % (t, u, v, Tg, Tp))

    # S0, S1 the signs, from both solvers
    s0 = st[0]
    m.claim(v0 > u0 and s0['p1'][0] - s0['p0'][0] > 0.0 and s0['F'][0] > 0.0 and s0['iceF'][0] > 0.0,
            'S0 sign: the first step gains %.6e kg m/s, IGLOO hands %.6e N, ICE %.6e N'
            % (s0['p1'][0] - s0['p0'][0], s0['F'][0], s0['iceF'][0]))
    m.claim(Tp0 < T0 and s0['E1'] - s0['E0'] < 0.0 and s0['Q'] < 0.0 and s0['iceQ'] < 0.0,
            'S1 sign: the first step changes the gas energy by %.6e J, IGLOO hands %.6e W, ICE %.6e W'
            % (s0['E1'] - s0['E0'], s0['Q'], s0['iceQ']))

    # C0 the two solvers on the same stage gas: ICE's force over IGLOO's in every step
    worst = max(abs(s['iceF'][0] / s['F'][0] / (ME / ML) - 1.0) for s in st)
    m.claim(worst <= TOL_RATIO, 'C0 each step: ICE\'s force over IGLOO\'s vs M_ICE/M_IGLOO, worst rel.err %.2e (tol %.0e)'
            % (worst, TOL_RATIO))

    # A1 momentum
    worst = max(abs((s['p1'][0] - s['p0'][0]) / ((s['F'][0] + s['iceF'][0]) * (s['t1'] - s['t0'])) - 1.0) for s in st)
    m.claim(worst <= TOL_STEP, 'A1 momentum: every step gains (F_ICE + F_IGLOO) dt, worst rel.err %.2e (tol %.0e)'
            % (worst, TOL_STEP))
    dP = [b - a_ for a_, b in zip(st[0]['p0'], st[-1]['p1'])]
    m.judge('A1 momentum', dP[0], mg * (u - u0), TOL_OR, 'the gas gained vs the oracle, t = %.9e s' % t)
    m.claim(max(abs(dP[1]), abs(dP[2])) <= TOL_YZ * abs(dP[0]), 'A1 momentum: |dp_y|, |dp_z| <= %.0e |dp_x|' % TOL_YZ)

    # A2 energy
    dE = st[-1]['E1'] - st[0]['E0']
    m.judge('A2 energy', dE, sum((s['Q'] + s['iceQ']) * (s['t1'] - s['t0']) for s in st), TOL_EN,
            'the gas gained vs sum (Q_ICE + Q_IGLOO) dt')
    m.judge('A2 energy', dE, mg * (e - gas.e(T0) + 0.5 * (u * u - u0 * u0)), TOL_OR, 'the gas gained vs the oracle')

    # B the books of the three solvers' own states
    b, _ = m.field(run + '/OUTPUT/drop-field.tec')
    ice1 = m.family(b, vol, 1, H, 0.0)
    pc0, pc1 = st[0]['parcels0'], st[-1]['parcels1']
    m.judge('B0 parcels', pc0[0], ML, TOL_SAME, 'IGLOO\'s mass in flight at the start vs the population file')
    m.judge('B1 momentum', dP[0] + (ice1['P'][0] - ice0['P'][0]) + (pc1[1] - pc0[1]), 0.0, TOL_P,
            'gas + ICE + IGLOO, the run\'s change', scale=M * v0)
    dEc = (ice1['E'] - ice0['E']) + (pc1[4] - pc0[4])
    m.judge('B2 energy', dE + dEc, 0.0, TOL_E, 'gas + ICE + IGLOO, the run\'s change', scale=dEc)

    # A5 the temperatures: the gas's (field), ICE's drops (field), IGLOO's parcels (igloo-parcels)
    Tf = sum(f['T']) / len(f['T'])
    m.judge('A5 gas temperature', Tf - T0, Tg - T0, TOL_OR, 'its change to the end vs the oracle [K]')
    TE = sum(b['T_p1']) / len(b['T_p1'])
    m.judge('A5 ICE\'s temperature', TE - Tp0, Tp - Tp0, TOL_OR, 'its change over the run vs the oracle [K]')
    dTp = ((pc1[4] - pc0[4]) - (pc1[1] ** 2 - pc0[1] ** 2) / (2.0 * pc0[0])) / (pc0[0] * cp)
    m.judge('A5 IGLOO\'s temperature', dTp, Tp - Tp0, TOL_OR, 'its change over the run vs the oracle [K]')

    # A3 non-vacuity, A4 uniform gas
    ug = f['u']
    m.claim(sum(ug) / len(ug) >= NON_VAC * v0, 'A3 non-vacuity: the gas gained %.6e m/s (>= %g v0)'
            % (sum(ug) / len(ug), NON_VAC))
    m.claim(T0 - Tf >= NON_VAC_T, 'A3 non-vacuity: the gas cooled by %.6f K (>= %g K)' % (T0 - Tf, NON_VAC_T))
    spread = (max(ug) - min(ug)) / abs(sum(ug) / len(ug))
    m.claim(spread <= TOL_UNI, 'A4 uniform: the gas speed spreads %.2e over the cells (tol %.0e)' % (spread, TOL_UNI))

    # K the clocks at the end: MOSE's and ICE's last residual rows, IGLOO's population
    t1 = st[-1]['t1']
    for who, name in (('MOSE', 'gas'), ('ICE', 'drop')):
        last = m.history_times('%s/OUTPUT/%s-residual-history.dat' % (run, name))[-1]
        m.judge('K clocks', last[1], t1, TOL_ROW, '%s\'s last residual row vs the report\'s end' % who)
    raw = open(run + '/OUTPUT/part-population.bin', 'rb').read()
    m.judge('K clocks', struct.unpack('<d', raw[12:20])[0], t1, TOL_CLOCK, 'IGLOO\'s population vs the report\'s end')
    m.done('three-exchange')


main()
