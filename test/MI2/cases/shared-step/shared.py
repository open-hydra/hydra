#!/usr/bin/env python3
"""shared.py <mode> ...: the decks and the checks of check.sh. A check prints one PASS or FAIL line per claim.

  cloud  <run> <phi> <d> [T]      ice-exchange's cloud with phi times the mass of the gas, in drops of diameter d [m]
                                  (at temperature T [K])
  half   <run>                    ice-exchange's cloud in the half x < L/2 of the box, the rest empty
  order  drag|both[-RK2|-RK3] <run> x3   three runs, the step halved twice: first order, or that of the RK scheme
                                  both solvers share stage by stage
  load   <run>                    the gas's momentum never passes its equilibrium, and ends at it
  heat   <run>                    the temperatures meet, and the gas passes the equilibrium by less than 1 %
  books  <run> <tolP> <tolE> <zone>   the momentum along x and the energy of gas and drops, one inert family
  burnout <run>                   all the cloud held is in the gas
  al     <run>                    aluminium and alumina
  same   <run> <run> <file>...    every byte of the files equal (same-as: the second run named in the claim)
  clocks <run>                    the times of both solvers' last rows
  end    <run> [t|-] [steps]      the end of both solvers, each row once
  ramp   <run> <n>                the steps of a CFL ramp of n iterations
MOSE and a time-accurate IGLOO (igloo-exchange: the parcels in INPUT/part-population.txt, the gas in OUTPUT/):
  perfect-gas <run> <cp> <T>      the gas tables of <run> with cp [J/(kg K)] at every row, h = cp T, and mu, k of row T
  igloo-order drag|both-<scheme> <run> x3   three runs, IGLOO's step halved twice: the scheme's order on the gas
  igloo-books <run> <tolP> <tolE>  the gas's momentum and energy gains vs what the report says IGLOO handed it, and
                                  vs what IGLOO's parcels lost (igloo-parcels)
  igloo-load  <run>               the first step is 1 - R(r1) of the way to the equilibrium, never past it, ends at it
  cross <run> <u> [s]             the gas at T(x) = T0 (1 + 0.1 sin(2 pi x/L)) at its pressure, the parcels in the band
                                  0.2 L < x < 0.4 L only, at u [m/s], moved by s cells along x and y (default 0)
  igloo-fields <scheme> <run> x3  three runs, IGLOO's step halved twice: the scheme's order on the gas's u and T fields
                                  (L2 over the cells)
  igloo-travel <run> <c>          the parcels travel more than c cells (c > 0), or less than -c (c < 0)
  igloo-lands <run>               one step: each cell's gas momentum gain, as a share of the box's, is the share of
                                  IGLOO's source (OUTPUT/part-source.tec) in that cell
  exits <run> <u> <lo> <hi>       the parcels in the band lo L < x < hi L only, at u [m/s]; the faces 1 and 2 of IGLOO's
                                  phase outlets (400) instead of periodic (201)
  igloo-clock <run> <c> <s>       IGLOO's first shared step follows step s of cycle c: its parcels start at MOSE's time
                                  then; the population's time is the run's end; every exit record's time is the end of
                                  a step IGLOO shared
MOSE, ICE and a time-accurate IGLOO (three-exchange: ICE's drops in INPUT/drop-ic.tec, IGLOO's parcels as above):
  three-cloud <run> <phi> <d>     ICE's drops with phi times the mass of the gas, of diameter d [m]
  three-order <scheme> <run> x3   three runs, MOSE's step halved twice: the scheme's order on the gas's speed and
                                  temperature
  three-bound <run>               the first step is 1/(1/relax + 1/offer) of ICE's relaxation step and IGLOO's offer on
                                  the deck's loads (drag alone, the same particles), or ICE's dt-max if shorter,
                                  1 - R(z) of the way to the equilibrium; the gas never passes it and ends at it
  three-cap <run> <n>             n steps, each ICE's dt-max, the last too; the run ends within 1e-12 of
                                  time-threshold
  clip-end <dt> <n>               prints the time-threshold n steps of dt from 0 reach short of it by half of 1e-12 of
                                  it: the n-th step ends the run, and is cut at its offer"""
import glob
import math
import os
import re
import struct
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import mi2check as m

mode, args = sys.argv[1], sys.argv[2:]
CELLS = (20, 20, 1)


def state(run):
    """The gas's density and speed, and the drops' bulk density, speed and temperature, at the start and at the end
    (means), and the final gas temperature."""
    g0, vol = m.field(run + '/INPUT/gas-ic.tec')
    g1, _ = m.field(run + '/OUTPUT/gas-field.tec')
    p0, _ = m.ic_field(run + '/INPUT/part-ic.tec')
    p1, _ = m.field(run + '/OUTPUT/part-field.tec')
    mean = lambda x: sum(x) / len(x)
    rho = lambda g: mean([sum(v) for v in zip(*[x for k, x in g.items() if k.startswith('rho')])])
    return {'rg': rho(g0), 'rp': mean(p0['rho_p1']), 'up0': mean(p0['u_p1']), 'Tp0': mean(p0['T_p1']),
            'ug': mean(g1['u']), 'up': mean(p1['u_p1']), 'Tp': mean(p1['T_p1']),
            'Tg': mean(g1['T']) if 'T' in g1 else None, 'vol': sum(vol)}


def set_cells(path, change):
    """Rewrite the cell values of ICB's initial field, change(name, i, value) -> value."""
    L = open(path).read().split('\n')
    head = max(i for i, l in enumerate(L) if re.match(r'\s*[A-Za-z]', l)) + 1
    names = L[0].split('=')[1].split()
    at = [i for i in range(head, len(L)) if L[i].strip()]
    nn = (CELLS[0] + 1) * (CELLS[1] + 1) * (CELLS[2] + 1)
    nc = CELLS[0] * CELLS[1] * CELLS[2]
    if len(at) != 3 * nn + (len(names) - 3) * nc:
        m.die(path + ' does not hold one value per line for the mesh')
    for v, name in enumerate(names[3:]):
        for c in range(nc):
            i = at[3 * nn + v * nc + c]
            L[i] = ' %.17E' % change(name, c % CELLS[0], float(L[i]))
    open(path, 'w').write('\n'.join(L))


if mode in ('cloud', 'half'):
    run = args[0]
    s0, _ = m.ic_field(run + '/INPUT/part-ic.tec')
    if mode == 'cloud':
        phi, d = float(args[1]), float(args[2])
        g, _ = m.field(run + '/INPUT/gas-ic.tec')
        rp = phi * sum(x[0] for k, x in g.items() if k.startswith('rho'))
        rho = float(m.read_ini(run + '/input.ini')['ICE-Phase']['density'])
        new = {'rp_11': rp, 'np_11': rp / (rho * math.pi / 6.0 * d ** 3)}
        if len(args) > 3:
            new['Tp_11'] = float(args[3])
        set_cells(run + '/INPUT/part-ic.tec', lambda name, i, x: new.get(name, x))
    else:
        # ICB's empty cell
        set_cells(run + '/INPUT/part-ic.tec', lambda name, i, x: x if i < CELLS[0] // 2 else 1e-20)
    sys.exit(0)

if mode == 'order':
    what, runs = args[0], args[1:]
    what, p = (what.split('-')[0], int(what[-1])) if '-RK' in what else (what, 1)
    err, slip, dT = [], [], []
    for r in runs:
        s, st = state(r), m.report(m.read_log(r + '/run.log'))
        m.judge('end', st[-1]['t1'], 3.2e-4, 1e-15, '%d steps to time-threshold' % len(st))
        P0, P1 = s['rp'] * s['up0'], s['rg'] * s['ug'] + s['rp'] * s['up']
        m.judge('momentum', P1, P0, 1e-13, 'gas and drops at the end vs at the start')
        slip.append(s['up'] - s['ug'])
        dT.append(s['Tp'])
        if what == 'drag' and p == 1:
            line = [l for l in m.read_log(r + '/run.log').split('\n') if '[MI2-report] ice-to-gas ' in l][-1]
            tau = float(line.split()[-1])
            err.append(slip[-1] / (s['up0'] * math.exp(-(1.0 + s['rp'] / s['rg']) * 3.2e-4 / tau)) - 1.0)
    if p > 1:
        # the slip's exact decay holds to ~3e-8 (the drag law and tau as printed), below what RK2 and RK3 reach: the
        # differences of successive runs, which shrink by 2^p
        lo, hi = {2: (3.8, 4.2), 3: (7.0, 9.0)}[p]
        for name, x in (('slip', slip), ('drop temperature', dT))[:1 if what == 'drag' else 2]:
            q = (x[0] - x[1]) / (x[1] - x[2])
            m.claim(lo < q < hi, 'RK%d stage by stage, the %s: differences of %.3e, and %.3e at half the step '
                    '(ratio %.4f, order %d: %g)' % (p, name, x[0] - x[1], x[1] - x[2], q, p, 2 ** p))
    elif what == 'drag':
        for a, b in ((0, 1), (1, 2)):
            q = err[a] / err[b]
            m.claim(1.95 < q < 2.05, 'the slip against exp(-(1 + phi) t/tau): error %.3e, and %.3e at half the step '
                    '(ratio %.4f)' % (err[a], err[b], q))
    else:
        for name, x in (('slip', slip), ('drop temperature', dT)):
            q = (x[0] - x[1]) / (x[1] - x[2])
            m.claim(1.9 < q < 2.1, 'the %s: differences of %.3e, and %.3e at half the step (ratio %.4f)'
                    % (name, x[0] - x[1], x[1] - x[2], q))

elif mode == 'load':
    run = args[0]
    s = state(run)
    phi = s['rp'] / s['rg']
    eq = s['rp'] * s['up0'] / (1.0 + phi) * s['vol']
    P = [x['p1'][0] for x in m.report(m.read_log(run + '/run.log'))]
    rise = [b - a for a, b in zip([0.0] + P, P)]
    m.claim(min(rise) >= -1e-9 * eq and max(P) <= eq * (1.0 + 1e-9),
            'the gas speeds up to %.4f of the equilibrium after 1 step and never passes it (%.10f at most)'
            % (P[0] / eq, max(P) / eq))
    m.judge('end', P[-1], eq, 1e-4, 'the gas\'s momentum vs the equilibrium')
    m.judge('momentum', s['rg'] * s['ug'] + s['rp'] * s['up'], s['rp'] * s['up0'], 1e-12, 'gas and drops')

elif mode == 'heat':
    run = args[0]
    b = m.shared_books(run, {1: ('A', 0.0)})
    steps = m.report(m.read_log(run + '/run.log'))
    total = steps[-1]['E1'] - steps[0]['E0']
    off = [abs((x['E1'] - steps[0]['E0']) / total - 1.0) for x in steps]
    # the properties of the gas change over its 100 K, so a step that would reach the equilibrium passes it a little
    m.claim(all((x['E1'] - steps[0]['E0']) / total < 1.01 for x in steps) and
            all(y <= max(0.1 * x, 1e-9) for x, y in zip(off, off[1:])),
            'the gas passes the equilibrium by less than 1 %% (after 1 step %.4f of the way) and ends there' % (1.0 - off[0]
            if (steps[0]['E1'] - steps[0]['E0']) / total < 1.0 else 1.0 + off[0]))
    m.judge('energy', b['gas_E'], b['drops0']['E'] - b['drops1']['E'], 1e-8, 'the gas gained vs the drops lost')

elif mode == 'books':
    run, tolP, tolE, zone = args[0], float(args[1]), float(args[2]), args[3]
    b = m.shared_books(run, {1: (zone, 0.0)})
    d0, d1 = b['drops0'], b['drops1']
    print('      %d steps; %d cells hold drops at the start' % (b['steps'], CELLS[0] * CELLS[1] // 2))
    m.judge('mass', d1['M'], d0['M'], 1e-12, 'the drops at the end vs at the start')
    m.judge('momentum', b['gas_P'], d0['P'][0] - d1['P'][0], tolP, 'the gas gained vs the drops lost', scale=d0['P'][0])
    m.judge('energy', b['gas_E'], d0['E'] - d1['E'], tolE, 'the gas gained vs the drops lost')
    g, _ = m.field(run + '/OUTPUT/gas-field.tec')
    m.claim(max(g['u']) - min(g['u']) > 1e-3, 'the gas is not uniform: u from %.4f to %.4f m/s' % (min(g['u']), max(g['u'])))

elif mode == 'burnout':
    run = args[0]
    txt = m.read_log(run + '/run.log')
    h298 = m.reactions(run + '/INPUT/part-coupling.txt', 'A')['combustion']['h298']
    b = m.shared_books(run, {1: ('A', h298)})
    d0, d1 = b['drops0'], b['drops1']
    m.claim(d1['M'] <= 1e-12 * d0['M'], 'the cloud has burnt out: %.2e of its mass is left' % (d1['M'] / d0['M']))
    m.claim('ice-removed-delivered' in txt, 'a removal was handed to the gas')
    m.judge('mass', b['gas_M'].get('N2', 0.0), d0['M'], 1e-6, 'the gas gained vs the cloud held (seven figures)')
    m.judge('momentum', b['gas_P'], d0['P'][0], 1e-10, 'the gas gained vs the cloud held')
    m.judge('energy', b['gas_E'], d0['E'], 1e-8, 'the gas gained vs the cloud held')

elif mode == 'al':
    run = args[0]
    comb = m.reactions(run + '/INPUT/part-coupling.txt', 'AL(L)')['combustion']
    prod, nu, hprod, _ = comb['product']
    b = m.shared_books(run, {1: ('AL(L)', comb['h298']), 2: (prod, hprod)})
    inp = run + '/INPUT/'
    H = m.zones(inp + 'part-properties.dat', 3)
    a, vol = m.ic_field(inp + 'part-ic.tec')
    c, _ = m.field(run + '/OUTPUT/part-field.tec')
    al = [m.family(x, vol, 1, H['AL(L)'], comb['h298'])['M'] for x in (a, c)]
    ox = [m.family(x, vol, 2, H[prod], hprod)['M'] for x in (a, c)]
    burnt = al[0] - al[1]
    m.claim(burnt > 1e-3 * al[0], 'the aluminium burns: %.3f %% of it' % (100.0 * burnt / al[0]))
    m.judge('alumina', ox[1] - ox[0], nu * burnt, 1e-9, 'born in family 2 vs nu x the aluminium burnt')
    for sp, g in comb['gas'].items():
        m.judge(sp, b['gas_M'].get(sp, 0.0), g * burnt, 1e-6, 'the gas gained vs its part of the reaction')
    d0, d1 = b['drops0'], b['drops1']
    m.judge('momentum', b['gas_P'], d0['P'][0] - d1['P'][0], 1e-9, 'the gas gained vs both families lost')
    m.judge('energy', b['gas_E'], d0['E'] - d1['E'], 1e-7, 'the gas gained vs both families lost')

elif mode in ('same', 'same-as'):
    other = 'the run in one go' if mode == 'same' else os.path.basename(args[1])
    for f in args[2:]:
        x, y = [open('%s/OUTPUT/%s' % (r, f), 'rb').read() for r in args[:2]]
        m.claim(x == y and len(x) > 0, '%s: the same bytes as %s (%d)' % (f, other, len(x)))

elif mode == 'perfect-gas':
    run, cp, T = args[0], float(args[1]), int(args[2])
    inp = run + '/INPUT/'
    for f, row in (('gas-thermo.dat', lambda x: '%s %.6f %.6f %s 0.000000' % (x[0], cp, cp * float(x[0]), x[3])),
                   ('gas-transport.dat', None)):
        if os.path.islink(inp + f):
            m.die('perfect-gas: %s is a link, the tables it names would change' % (inp + f))
        lines = open(inp + f).read().split('\n')
        head = [l for l in lines if l.strip() and not re.match(r'\s*[0-9]', l)]
        rows = [l.split() for l in lines if re.match(r'\s*[0-9]', l)]
        if row is None:
            at_T = [x for x in rows if float(x[0]) == T][0]
            row = lambda x: '%s %s %s' % (x[0], at_T[1], at_T[2])
        open(inp + f, 'w').write('\n'.join(head + [row(x) for x in rows]) + '\n')
    sys.exit(0)
elif mode == 'cross':
    run, up = args[0], float(args[1])
    s = float(args[2]) if len(args) > 2 else 0.0
    pop = run + '/INPUT/part-population.txt'
    lines = [l.split() for l in open(pop).read().split('\n') if l.strip()]
    c = {k: i for i, k in enumerate(lines[0])}
    xs = [float(x[c['x']]) for x in lines[1:]]
    L, dx = min(xs) + max(xs), 2.0 * min(xs)       # parcels at the cell centres, one per cell
    theta = lambda i: 1.0 + 0.1 * math.sin(2.0 * math.pi * (i + 0.5) * dx / L)
    set_cells(run + '/INPUT/gas-ic.tec', lambda name, i, v: v / theta(i) if name.startswith('rho') else v)
    rows = [x for x in lines[1:] if 0.2 * L < float(x[c['x']]) < 0.4 * L]
    for x in rows:
        x[c['u']] = repr(up)
        x[c['x']], x[c['y']] = repr(float(x[c['x']]) + s * dx), repr(float(x[c['y']]) + s * dx)
    open(pop, 'w').write('\n'.join(' '.join(x) for x in [lines[0]] + rows) + '\n')
    sys.exit(0)
elif mode == 'exits':
    run, up, lo, hi = args[0], float(args[1]), float(args[2]), float(args[3])
    pop = run + '/INPUT/part-population.txt'
    lines = [l.split() for l in open(pop).read().split('\n') if l.strip()]
    c = {k: i for i, k in enumerate(lines[0])}
    xs = [float(x[c['x']]) for x in lines[1:]]
    L = min(xs) + max(xs)                          # parcels at the cell centres, one per cell
    rows = [x for x in lines[1:] if lo * L < float(x[c['x']]) < hi * L]
    for x in rows:
        x[c['u']] = repr(up)
    open(pop, 'w').write('\n'.join(' '.join(x) for x in [lines[0]] + rows) + '\n')
    bc = run + '/INPUT/part-bc.txt'
    if os.path.islink(bc):
        m.die('exits: %s is a link' % bc)
    src, out, k, n = open(bc).read().split('\n'), [], 0, 0
    while k < len(src):
        f = src[k].split()
        if len(f) == 6 and f[5] == '201' and f[4] in ('1', '2'):
            out.append(' '.join('%7s' % v for v in f[:5] + ['400']))
            k, n = k + 2, n + 1                    # a periodic record holds its partner on the next line
            continue
        out.append(src[k])
        k += 1
    if n == 0:
        m.die('exits: no periodic record on the faces 1 and 2 of ' + bc)
    open(bc, 'w').write('\n'.join(out))
    sys.exit(0)
elif mode.startswith('igloo-'):
    def gas(r):
        """The gas's mean speed and temperature at the end of run r."""
        g, _ = m.field(r + '/OUTPUT/gas-field.tec')
        return sum(g['u']) / len(g['u']), sum(g['T']) / len(g['T'])

    def cloud(r):
        """phi, v0 and M v0 of the population of run r, from its parcels and the gas at the start."""
        lines = [l.split() for l in open(r + '/INPUT/part-population.txt').read().split('\n') if l.strip()]
        c = {k: i for i, k in enumerate(lines[0])}     # the header: with or without a group column
        rows = lines[1:]
        rho_p = m.at(m.zones(r + '/INPUT/part-properties.dat', 2)[rows[0][0]], float(rows[0][c['T']]))
        M = sum(float(x[c['N']]) * rho_p * math.pi / 6.0 * float(x[c['d']]) ** 3 for x in rows)
        g, vol = m.field(r + '/INPUT/gas-ic.tec')
        mg = sum(sum(q) * v for q, v in zip(zip(*[x for k, x in g.items() if k.startswith('rho')]), vol))
        return M / mg, float(rows[0][c['u']]), M * float(rows[0][c['u']])

    if mode == 'igloo-order':
        what, scheme = args[0].split('-')
        p = {'euler': 1, 'RK2': 2, 'RK3': 3}[scheme]
        u, T, err = [], [], []
        for r in args[1:]:
            st = m.report(m.read_log(r + '/run.log'))
            m.judge('end', st[-1]['t1'], 3.2e-4, 1e-15, '%d steps to time-threshold' % len(st))
            ug, Tg = gas(r)
            u.append(ug); T.append(Tg)
            phi, v0, _ = cloud(r)
            err.append(ug - phi * v0 * (1.0 - math.exp(-(1.0 + phi) * st[-1]['t1'] / st[-1]['tau'])) / (1.0 + phi))
        if what == 'drag' and p == 1:
            q = [err[0] / err[1], err[1] / err[2]]
            m.claim(all(1.95 < x < 2.05 for x in q), 'the gas speed against phi v0 (1 - exp(-(1 + phi) t/tau))/(1 + phi): '
                    'errors %.3e %.3e %.3e (ratios %.4f %.4f)' % (err[0], err[1], err[2], q[0], q[1]))
        else:
            lo, hi = {1: (1.9, 2.1), 2: (3.8, 4.2), 3: (7.0, 9.0)}[p]
            for name, x in (('gas speed', u), ('gas temperature', T))[:1 if what == 'drag' else 2]:
                q = (x[0] - x[1]) / (x[1] - x[2])
                m.claim(lo < q < hi, '%s, the %s: differences of %.3e, and %.3e at half the step (ratio %.4f, order %d)'
                        % (scheme, name, x[0] - x[1], x[1] - x[2], q, p))
    elif mode == 'igloo-fields':
        scheme = args[0]
        p = {'euler': 1, 'RK2': 2, 'RK3': 3}[scheme]
        F = []
        for r in args[1:]:
            st = m.report(m.read_log(r + '/run.log'))
            m.judge('end', st[-1]['t1'], 3.2e-4, 1e-15, '%d steps to time-threshold' % len(st))
            F.append(m.field(r + '/OUTPUT/gas-field.tec'))
        vol = F[0][1]
        lo, hi = {1: (1.9, 2.1), 2: (3.8, 4.2), 3: (7.0, 9.0)}[p]
        for name in ('u', 'T'):
            d = [math.sqrt(sum((a - b) ** 2 * v for a, b, v in zip(F[q][0][name], F[q + 1][0][name], vol)))
                 for q in (0, 1)]
            m.claim(lo < d[0] / d[1] < hi, '%s, the gas field %s: L2 differences %.3e, and %.3e at half the step '
                    '(ratio %.4f, order %d)' % (scheme, name, d[0], d[1], d[0] / d[1], p))
    elif mode == 'igloo-travel':
        run, lim = args[0], float(args[1])
        st = m.report(m.read_log(run + '/run.log'))
        x = sum(s['parcels0'][1] / s['parcels0'][0] * (s['t1'] - s['t0']) for s in st)
        dx = m.field(run + '/OUTPUT/gas-field.tec')[1][0] ** (1.0 / 3.0)       # cubic cells
        if lim > 0:
            m.claim(x > lim * dx, 'the parcels travel %.3e m, %.2f cells: each crosses a face' % (x, x / dx))
        else:
            m.claim(x < -lim * dx, 'the parcels travel %.3e m, %.2f cells: none leaves its dual cell' % (x, x / dx))
    elif mode == 'igloo-clock':
        run, c0, s0 = args[0], int(args[1]), int(args[2])
        txt = m.read_log(run + '/run.log')
        st = m.report(txt)
        t0 = [s['t1'] for s in st if s['cycle'] == c0 and s['step'] == s0]
        shared = [s for s in st if 'parcels0' in s]
        starts = re.findall(r"\[MI2\] IGLOO's parcels start at MOSE's time, +(\S+) s", txt)
        m.claim(len(t0) == 1 and t0[0] > 0.0 and len(starts) == 1 and abs(float(starts[0]) - t0[0]) <= 1e-6 * t0[0],
                'IGLOO\'s parcels start at MOSE\'s time %s s, the end of cycle %d step %d (%s s), once'
                % (starts, c0, s0, t0))
        raw = open(run + '/OUTPUT/part-population.bin', 'rb').read()
        tp = struct.unpack('<d', raw[12:20])[0]
        m.judge('population', tp, st[-1]['t1'], 1e-12, 'its time vs the end of the run\'s last step')
        ends = sorted(s['t1'] for s in shared)
        rec = []
        for f in glob.glob(run + '/OUTPUT/part-outloc-*.dat'):
            for line in open(f):
                v = line.split()
                if len(v) >= 12 and re.match(r'^[-+0-9.]', v[0]):
                    rec.append(v[9])
        bad = []
        for r in rec:
            t, d = float(r), len(re.sub(r'[^0-9]', '', r.split('E')[0].split('e')[0])) - 1
            if not any(abs(t - e) <= max(1e-12, 0.6 * 10.0 ** -d) * e for e in ends) or t <= t0[0]:
                bad.append(r)
        m.claim(len(rec) > 0 and not bad, '%d exit records, each at the end of a step IGLOO shared (%.6e to %.6e s), '
                'after its start%s' % (len(rec), ends[0], ends[-1], ('; not: %s' % bad[:3]) if bad else ''))
    elif mode == 'igloo-lands':
        run = args[0]
        g, vol = m.field(run + '/OUTPUT/gas-field.tec')
        s, _ = m.field(run + '/OUTPUT/part-source.tec')
        gain = [r * u * v for r, u, v in zip(g['rho(1)'], g['u'], vol)]     # the gas at rest at the start
        f = [x / sum(gain) for x in gain]
        h = [x / sum(s['Fx']) for x in s['Fx']]
        c = max(range(len(f)), key=lambda q: abs(f[q] - h[q]))
        m.claim(abs(f[c] - h[c]) <= 0.05 * max(h), 'the gas gains in each cell the share of IGLOO\'s source there: '
                'worst cell %d (i %d, j %d), %.4e vs %.4e (%.2e of the largest share); %d cells with a source'
                % (c, c % CELLS[0] + 1, c // CELLS[0] + 1, f[c], h[c], abs(f[c] - h[c]) / max(h),
                   sum(1 for x in h if x != 0.0)))
    elif mode == 'igloo-books':
        run, tolP, tolE = args[0], float(args[1]), float(args[2])
        st = m.report(m.read_log(run + '/run.log'))
        _, _, P = cloud(run)
        gain = sum(s['p1'][0] - s['p0'][0] for s in st)
        m.judge('momentum', gain, sum(s['F'][0] * (s['t1'] - s['t0']) for s in st), tolP,
                'the gas gained vs sum over the steps of IGLOO\'s F dt', scale=P)
        Q = sum(s['Q'] * (s['t1'] - s['t0']) for s in st)
        m.judge('energy', st[-1]['E1'] - st[0]['E0'], Q, tolE, 'the gas gained vs sum over the steps of IGLOO\'s Q dt')
        pc0, pc1 = st[0]['parcels0'], st[-1]['parcels1']
        m.judge('momentum', gain + pc1[1] - pc0[1], 0.0, tolP, 'gas + IGLOO\'s parcels, the run\'s change', scale=P)
        m.judge('energy', st[-1]['E1'] - st[0]['E0'] + pc1[4] - pc0[4], 0.0, tolE,
                'gas + IGLOO\'s parcels, the run\'s change', scale=pc1[4] - pc0[4])
    else:
        run = args[0]
        ini = m.read_ini(run + '/input.ini')
        p = {'euler': 1, 'RK2': 2, 'RK3': 3}[ini['MOSE-Numerics']['time-scheme']]
        eps = float(ini.get('IGLOO-Numerics', {}).get('step-tolerance', 1e-3))
        r1 = min(1.0, (math.factorial(p + 1) * eps) ** (1.0 / (p + 1)))
        first = 1.0 - sum((-r1) ** j / math.factorial(j) for j in range(p + 1))
        phi, v0, P0 = cloud(run)
        eq = P0 / (1.0 + phi)
        P = [x['p1'][0] for x in m.report(m.read_log(run + '/run.log'))]
        m.judge('first step', P[0] / eq, first, 1e-4, 'of the way to the equilibrium vs 1 - R(r1), r1 = %.6f' % r1)
        rise = [b - a for a, b in zip([0.0] + P, P)]
        m.claim(min(rise) >= -1e-9 * eq and max(P) <= eq * (1.0 + 1e-9),
                'the gas speeds up to the equilibrium and never passes it (%.10f at most)' % (max(P) / eq))
        m.judge('end', P[-1], eq, 1e-4, 'the gas\'s momentum vs the equilibrium')

elif mode.startswith('three-') and mode != 'three-cap':
    if mode == 'three-cloud':
        run, phi, d = args[0], float(args[1]), float(args[2])
        g, _ = m.field(run + '/INPUT/gas-ic.tec')
        rp = phi * sum(x[0] for k, x in g.items() if k.startswith('rho'))
        rho = float(m.read_ini(run + '/input.ini')['ICE-Phase']['density'])
        new = {'rp_11': rp, 'np_11': rp / (rho * math.pi / 6.0 * d ** 3)}
        set_cells(run + '/INPUT/drop-ic.tec', lambda name, i, x: new.get(name, x))
        sys.exit(0)
    if mode == 'three-order':
        p = {'euler': 1, 'RK2': 2, 'RK3': 3}[args[0]]
        u, T = [], []
        for r in args[1:]:
            st = m.report(m.read_log(r + '/run.log'))
            m.judge('end', st[-1]['t1'], 3.2e-4, 1e-15, '%d steps to time-threshold' % len(st))
            g, _ = m.field(r + '/OUTPUT/gas-field.tec')
            u.append(sum(g['u']) / len(g['u']))
            T.append(sum(g['T']) / len(g['T']))
        lo, hi = {1: (1.9, 2.1), 2: (3.8, 4.2), 3: (7.0, 9.0)}[p]
        for name, x in (('gas speed', u), ('gas temperature', T)):
            q = (x[0] - x[1]) / (x[1] - x[2])
            m.claim(lo < q < hi, '%s, the %s: differences of %.3e, and %.3e at half the step (ratio %.4f, order %d)'
                    % (args[0], name, x[0] - x[1], x[1] - x[2], q, p))
    else:
        run = args[0]
        ini = m.read_ini(run + '/input.ini')
        p = {'euler': 1, 'RK2': 2, 'RK3': 3}[ini['MOSE-Numerics']['time-scheme']]
        eps = float(ini.get('IGLOO-Numerics', {}).get('step-tolerance', 1e-3))
        tauf = float(ini.get('ICE-Numerics', {}).get('tau-factor', 1.0))
        dtmax = float(ini.get('ICE-Numerics', {}).get('dt-max', 'inf'))
        r1 = min([0.1, 0.4472135954999579, 0.4631302700374247][p - 1], (math.factorial(p + 1) * eps) ** (1.0 / (p + 1)))
        g, vol = m.field(run + '/INPUT/gas-ic.tec')
        rg = [sum(x) for x in zip(*[v for k, v in g.items() if k.startswith('rho')])]
        f, _ = m.field(run + '/OUTPUT/gas-field.tec')
        T0 = g['p'][0] / (rg[0] * sum(f['R']) / len(f['R']))
        tr = [[float(x) for x in l.split()[:3]] for l in open(run + '/INPUT/gas-transport.dat')
              if re.match(r'\s*[0-9]', l)]
        i = int(T0) - int(tr[0][0])
        mu = tr[i][1] + (tr[i + 1][1] - tr[i][1]) * (T0 - int(T0))
        a, _ = m.ic_field(run + '/INPUT/drop-ic.tec')
        rho_m = float(ini['ICE-Phase']['density'])
        dE = 2.0 * (3.0 * a['rho_p1'][0] / (4.0 * math.pi * a['n_p1'][0] * rho_m)) ** (1.0 / 3.0)
        phiE = a['rho_p1'][0] / rg[0]
        lines = [l.split() for l in open(run + '/INPUT/part-population.txt').read().split('\n') if l.strip()]
        c = {k: q for q, k in enumerate(lines[0])}
        x0 = lines[1]
        rho_L = m.at(m.zones(run + '/INPUT/part-properties.dat', 2)[x0[0]], float(x0[c['T']]))
        dL = float(x0[c['d']])
        phiL = float(x0[c['N']]) * rho_L * math.pi / 6.0 * dL ** 3 / (rg[0] * vol[0])
        aE, aL = 18.0 * mu / (rho_m * dE * dE), 18.0 * mu / (rho_L * dL * dL)
        relax, offer = tauf / (aE * (1.0 + phiE)), r1 / (aL * (1.0 + phiL))
        both = 1.0 / (1.0 / relax + 1.0 / offer)
        step = min(both, dtmax)
        st = m.report(m.read_log(run + '/run.log'))
        bound = 'ICE\'s dt-max' if dtmax < both else '1/(1/relax + 1/offer)'
        m.judge('step', st[0]['t1'] - st[0]['t0'], step, 1e-9, 'the first step vs %s, relax %.6e s, offer %.6e s, '
                'the least %.6e s, ICE\'s dt-max %.6e s' % (bound, relax, offer, min(relax, offer), dtmax))
        z = step * aE * (1.0 + phiE + phiL)
        first = 1.0 - sum((-z) ** j / math.factorial(j) for j in range(p + 1))
        v0 = float(x0[c['u']])
        eq = (phiE + phiL) * v0 / (1.0 + phiE + phiL) * sum(r * v for r, v in zip(rg, vol))
        P = [s['p1'][0] for s in st]
        m.judge('first step', P[0] / eq, first, 1e-4, 'of the way to the equilibrium vs 1 - R(z), z = %.6f' % z)
        rise = [y - x for x, y in zip([0.0] + P, P)]
        m.claim(min(rise) >= -1e-9 * eq and max(P) <= eq * (1.0 + 1e-9),
                'the gas speeds up to the equilibrium and never passes it (%.10f at most)' % (max(P) / eq))
        m.judge('end', P[-1], eq, 1e-4, 'the gas\'s momentum vs the equilibrium')

elif mode == 'three-cap':
    run, n = args[0], int(args[1])
    ini = m.read_ini(run + '/input.ini')
    dtmax, tend = float(ini['ICE-Numerics']['dt-max']), float(ini['HYDRA-Parameters']['time-threshold'])
    st = m.report(m.read_log(run + '/run.log'))
    m.claim(len(st) == n, '%d steps (%d expected)' % (len(st), n))
    worst = max(abs((s['t1'] - s['t0']) / dtmax - 1.0) for s in st)
    m.claim(worst <= 1e-9, 'every step ICE\'s dt-max, the last too: worst rel.err %.2e' % worst)
    m.claim(tend * (1.0 - 1e-12) <= st[-1]['t1'] <= tend, 'the run ends %.3e s short of time-threshold (1e-12 of it: '
            '%.3e s)' % (tend - st[-1]['t1'], 1e-12 * tend))

elif mode == 'clip-end':
    dt, n = float(args[0]), int(args[1])
    t = 0.0
    for _ in range(n - 1):
        t = t + dt
    end = float(repr((t + dt) * (1.0 + 0.5e-12)))
    # the n-th step ends the run, the one before does not, and the rest to time-threshold is dt and 1000 ulp or more
    if not (t + dt >= end * (1.0 - 1e-12) > t and (end - t) - dt > 1e3 * 2.0 ** -52 * end):
        m.die('no time-threshold for %d steps of %r s' % (n, dt))
    print(repr(end))
    sys.exit(0)

elif mode in ('clocks', 'end'):
    run = args[0]
    st = m.report(m.read_log(run + '/run.log'))
    last = {}
    for who, name in (('MOSE', 'gas'), ('ICE', 'part')):
        rows = m.history_times('%s/OUTPUT/%s-residual-history.dat' % (run, name))
        last[who] = rows[-1]
        m.claim(len({r[0] for r in rows}) == len(rows), '%s: %d rows, each once' % (who, len(rows)))
    t = st[-1]['t1']
    for who in last:
        m.claim(abs(last[who][1] - t) <= 1e-9 * t, '%s ends at %.9e s, the report at %.9e s' % (who, last[who][1], t))
    if mode == 'end':
        m.claim(last['MOSE'][0] == last['ICE'][0] == len(st), 'both make %d steps (MOSE %d, ICE %d)'
                % (len(st), last['MOSE'][0], last['ICE'][0]))
        if len(args) > 1 and args[1] != '-':
            m.judge('end', t, float(args[1]), 1e-15, 'the time of the last step vs the end time')
        if len(args) > 2:
            m.claim(len(st) == int(args[2]), '%d steps, as asked' % len(st))
        for f in ('gas-field.tec', 'part-field.tec', 'part-coupling.tec'):
            m.claim(os.path.exists('%s/OUTPUT/%s' % (run, f)), 'OUTPUT/%s is written' % f)

elif mode == 'ramp':
    run, n = args[0], int(args[1])
    dt = [s['t1'] - s['t0'] for s in m.report(m.read_log(run + '/run.log'))]
    full = dt[n + 2]
    m.claim(all(abs(dt[i] / full - (i + 1) / n) < 0.02 for i in range(n - 1)),
            'the first %d steps rise from %.3f to %.3f of the full one' % (n - 1, dt[0] / full, dt[n - 2] / full))

else:
    m.die('unknown mode ' + mode)
m.done(mode)
