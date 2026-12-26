#!/usr/bin/env python3
"""injection.py <mode> ...: the deck and the claims of check.sh. A check prints one PASS or FAIL line per claim.

  deck <run>                 igloo-exchange's box made a channel ([igloo-injection] of <run>/input.ini): the gas
                             uniform at u along x; gas face 1 a 403 inlet of mass flux g = rho u and the stagnation
                             temperature T0 = T + u^2/(2 cp) of the tables (constant cp: shared.py perfect-gas first),
                             face 2 a 400 outlet; IGLOO's face 1 a 401 inlet (krho, kV, kT, rp, Dirac, G = Gg g), face 2
                             a 400 outlet
  train <run>                the releases against the rule replayed on the run's clock (cadence tau/(N+1) with tau the
                             chord ahead of the point over kV u, the own-born count <= N (never binding here: N at
                             every release), MOSE's step from the deck, the first ID 1, the parcel mass the site's
                             inflow since its last release, the IDs consecutive in site order, the rest of each row),
                             the exits,
                             books of every step (igloo-injected, igloo-parcels), the gas uniform
  zero <run>                 parcels-per-cell = 0, no sites: igloo-injected zero at every step, nothing in flight, no
                             release record
  slip <run>                 kV /= 1: the books of every step, releases and exits, the gas no longer uniform
  crossings <run> [n]        the crossings of faces between blocks (cut along x) of the run's parcels, counted from its
                             records: a released parcel's X at its release against its X at its exit or in the snapshot
                             (each parcel moves along +x: every face between the two crossed once); printed as
                             'CROSSINGS <count>', with n the claim that the count is n (a closed form)
  continued <one> <two>      the report lines igloo-injected and igloo-parcels of the restart's run (run2.log) are those
                             of the same steps of the run in one go; released + pending = the inflow since the first
                             run's start at every step of the restart; no release at the restart's first step
  walls <run>                IGLOO's inlet records of face 1 made walls (301, no payload line)
  same <run> <run> <file>... every byte of the files equal
  by-id <one> <run>          the release and exit records, the snapshot and the population's live slots of the two runs
                             matched by (group, ID), none held twice, every field equal and finite (the runs' parcels
                             never share a cell across ranks)
  same-tree <run> <run>      the same files in both OUTPUT/, every byte equal
  version <file> sites|plain the population file holds the sites' state (layout 3, or 4 with its injection section)
                             or nothing after the slots (layout 1, or 4 without a section)
  twin <one> <run> <K> --floor <twin>,... --roundoff <list> --leg <name> [--rule leg|column] [--log <name>] [--pop]
                             |  twin <one> <twin> --measure [--pop]
                             <run> (several MPI ranks) against <one> (one rank): the release and exit records and the
                             snapshot, rows matched by (group, ID), the IDs, none held twice, X Y Z d_p m_p of a release
                             and an exit's bc exactly; the report's steps (t0, t1,
                             igloo-injected, igloo-parcels), with --log those of <run>/<name> against the same last steps
                             of <one>/run.log (a restart); with --pop the live slots of OUTPUT/part-population.bin by
                             (group, ID), none held twice, their IDs, cells and random states exactly. Every other column against the floor
                             of <one> and its twins (<one> with the step that binds raised by a few ulps, at least three):
                             per column D, the largest |a - b| over the twins, and S its largest |value|; D above 1e-3 of S
                             in any twin: round-off; at most 1e-8 of S: resolved; in between: neither, a failure. F the
                             largest D/S of the resolved columns. Bound of a value, --rule leg (the default): K D in a
                             round-off column, K F S in a resolved one; column: K max(D, 4 ulp of S) (it fails on correct
                             code: IGLOO sums its parcels' totals per rank, then over the ranks, an association a change
                             of the step does not reproduce: the parcels' energy of the report moves 69 ulp on 2 ranks,
                             at most 6 ulp in three twins, train leg of mpi-injection). A NaN or an infinity on either
                             side, in a twin
                             too, fails; so does a report line with a value missing. The lines print the worst ratio
                             under both rules and, over the columns whose floor sets their bound, the largest ratio of
                             the largest to the smallest difference over the twins. The closed list (--roundoff, the
                             format of rank_compare.py's read_roundoff; parts: a record file, report, population): a
                             round-off column it does not name fails, and so does that ratio above 10 (or a twin that
                             leaves the column unmoved) where it does not allow a spread.
                             --measure prints F and the counts of round-off and in-between columns of <one>, <twin>
The box may be cut into blocks along x (zones of MESH/mesh.tec in order, block 1 at the inlet, the last at the outlet)
or along y (every block from inlet to outlet: the sites block by block).
The files: OUTPUT/part-injection-A.bin (release record: X Y Z U V W T d_p m_p M N ID time), OUTPUT/part-outloc-A.bin
(exit record: X Y Z T |u_p| alpha M Af ID time bc d_p), OUTPUT/part-snapshot-A.bin (the parcels in flight at the end, the
columns its header names), binary ([IGLOO-IO] particle-format = binary): the columns
by the names and types of the IGLOOPRT header, by position where the header names none of them."""
import bisect
import math
import os
import re
import struct
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import mi2check as m
from rank_compare import read_roundoff

RUNIV = 8314.46261815324   # FLINT's universal gas constant [J/(kmol K)]
EPS = 1.0e-8               # the pinned point lies EPS inside the inlet face, along its normal (pin_particles_bc_center)
RULE = 1.0e-12             # the release test's slack: t - tLast >= tau/(N+1) (1 - RULE)
TOL_MASS = 1e-12           # the books and each parcel's mass (sums of a few hundred terms in slot or site order)
TOL_CLOCK = 1e-12          # a record's time vs the report's clock
TOL_UNI = 1e-10            # the gas uniform at the end (round-off, not bit for bit)
TOL_V = 1e-9               # a released parcel's velocity vs kV u (the face state of a gas uniform to TOL_UNI)
TOL_POS = 1e-15            # a released parcel's position vs its pinned point [m]
TOL_DT = 1e-9              # each step vs MOSE's CFL step of the uniform gas (the gas uniform to TOL_UNI)
SLIP_SPREAD = 1e-3         # a tenth of the spread the slip leg measured, rounded down
MARGIN = 0.05              # every replayed test lies this many steps from its tie, or the deck is refused as a gate
REC = ['X', 'Y', 'Z', 'U', 'V', 'W', 'T', 'd_p', 'm_p', 'M', 'N', 'ID', 'time']
EXIT = ['X', 'Y', 'Z', 'T', '|u_p|', 'alpha', 'M', 'Af', 'ID', 'time', 'bc', 'd_p']

mode, args = sys.argv[1], sys.argv[2:]


# --- readers ---------------------------------------------------------------------------------------------------------

def params(run):
    ini = m.read_ini(os.path.join(run, 'input.ini'))
    p = {k: float(v) for k, v in ini['igloo-injection'].items()}
    p['N'] = int(ini.get('IGLOO-BC', {}).get('parcels-per-cell', -1))
    return p


def nodes(run, zone=0):
    """The nodal x, y, z of zone `zone` of MESH/mesh.tec (BLOCK; -1 the last) and its I, J, K."""
    L = open(os.path.join(run, 'MESH', 'mesh.tec')).read().split('\n')
    heads = [n for n, l in enumerate(L) if l.lstrip().startswith('ZONE')] + [len(L)]
    h = heads[:-1][zone]
    I, J, K = [int(re.search(r'\b%s=(\d+)' % c, L[h]).group(1)) for c in 'IJK']
    v = [float(x) for l in L[h + 1:heads[heads.index(h) + 1]] for x in l.split()]
    nn = I * J * K
    return [v[q * nn:(q + 1) * nn] for q in range(3)], (I, J, K)


def inlet(run):
    """The sites of the inlet, face 1 of every block whose face 1 lies at block 1's (one per face cell, j = 1 .. J-1,
    k = 1, block by block): their pinned points (the face centre, EPS inside along x) and areas, the widths of block
    1's first cell along x and y and the channel's length (to the last block's face 2)."""
    nz = sum(1 for l in open(os.path.join(run, 'MESH', 'mesh.tec')) if l.lstrip().startswith('ZONE'))
    sites, x0 = [], None
    for z in range(nz):
        X, (I, J, K) = nodes(run, z)
        at = lambda i, j, k: i + j * I + k * I * J
        if K != 2:
            m.die('%s: a mesh of one cell layer expected (K = %d)' % (run, K))
        if z == 0:
            x0, dx, dy = X[0][at(0, 0, 0)], X[0][at(1, 0, 0)] - X[0][at(0, 0, 0)], X[1][at(0, 1, 0)] - X[1][at(0, 0, 0)]
        elif abs(X[0][at(0, 0, 0)] - x0) > 1e-9 * dx:
            continue
        for j in range(J - 1):
            y0, y1 = X[1][at(0, j, 0)], X[1][at(0, j + 1, 0)]
            z0, z1 = X[2][at(0, j, 0)], X[2][at(0, j, 1)]
            xc = 0.25 * sum(X[0][at(0, j + a, b)] for a in (0, 1) for b in (0, 1))
            sites.append({'p': (xc + EPS, 0.5 * (y0 + y1), 0.5 * (z0 + z1)), 'A': (y1 - y0) * (z1 - z0)})
    XL, (IL, _, _) = nodes(run, -1)
    return sites, dx, XL[0][IL - 1] - x0, dy


def records(path, face, block=None):
    """The records of a boundary file on face `face` (of block `block`, else of every block): [(code, payload line or
    None)] in file order."""
    src, out, k = open(path).read().split('\n'), [], 0
    while k < len(src):
        f = src[k].split()
        if len(f) == 6 and all(re.match(r'^-?\d+$', x) for x in f):
            code = int(f[5])
            pay = src[k + 1] if code in (101, 201, 401, 402, 403, 411, 413) else None
            if int(f[4]) == face and (block is None or int(f[0]) == block):
                out.append((code, pay))
            k += 2 if pay is not None else 1
            continue
        k += 1
    return out


def deck_values(run):
    """g of the gas 403 records (field 2) and krho, kV, kT, rp, G of IGLOO's 401 records (fields 1, 2, 5, 6, 10) of
    block 1's face 1, every record alike."""
    gas = records(os.path.join(run, 'INPUT', 'gas-bc.txt'), 1, 1)
    part = records(os.path.join(run, 'INPUT', 'part-bc.txt'), 1, 1)
    if not gas or any(c != 403 for c, _ in gas) or not part or any(c != 401 for c, _ in part):
        m.die('%s: face 1 is not a 403 inlet of the gas and a 401 inlet of IGLOO\'s phase' % run)
    g = {float(p.replace(',', ' ').split()[1]) for _, p in gas}
    f = {tuple(p.split()) for _, p in part}
    if len(g) != 1 or len(f) != 1:
        m.die('%s: the inlet records of face 1 differ from one another' % run)
    t = next(iter(f))
    return next(iter(g)), {'krho': float(t[0]), 'kV': float(t[1]), 'kT': float(t[4]), 'rp': float(t[5]),
                           'G': float(t[9])}


def particles(path, group=False):
    """The column names and rows of an IGLOO binary particle file (IGLOOPRT): each column by the type its header gives
    (<i8 or <f8); the group column, which leads every row, dropped unless group."""
    b = open(path, 'rb').read()
    if b[:8] != b'IGLOOPRT':
        m.die('%s: no IGLOOPRT header' % path)
    H, R = struct.unpack_from('<qq', b, 16)
    C, = struct.unpack_from('<i', b, 32)
    names = [b[56 + 32 * i:72 + 32 * i].decode().strip('\x00 ') for i in range(C)]
    kinds = [b[72 + 32 * i:80 + 32 * i].decode().strip('\x00 ') for i in range(C)]
    if R != 8 * C or (len(b) - H) % R:
        m.die('%s: not whole rows of %d columns' % (path, C))
    rows = [[struct.unpack_from('<q' if kd == '<i8' else '<d', b, o + 8 * i)[0] for i, kd in enumerate(kinds)]
            for o in range(H, len(b), R)]
    if names and names[0] == 'group' and not group:
        names, rows = names[1:], [r[1:] for r in rows]
    return names, rows


def keyed(path, cols=None):
    """The rows of a particle file by (group, ID) as dicts of cols (every column of the header without cols), the
    count of rows whose key another row holds too, and the column names: ({key: row}, repeated, names)."""
    names, rows = particles(path, group=True)
    if 'group' not in names or 'ID' not in names:
        m.die('%s: no group or ID column' % path)
    if cols is not None:
        t = table(path, cols)
        rows = [dict(r, group=g[names.index('group')]) for r, g in zip(t, rows)]
        names = list(cols)
    else:
        rows = [dict(zip(names, r)) for r in rows]
        names = [c for c in names if c != 'group']
    out = {}
    for r in rows:
        out.setdefault((int(r['group']), int(r['ID'])), r)
    return out, len(rows) - len(out), names


def table(path, cols):
    """The rows of a particle file as dicts of cols: by the header's names (IGLOO's Tecplot names made plain,
    records.f90 clean_name), by position when the header names none of cols."""
    names, rows = particles(path)
    if all(c in names for c in cols) and len(names) == len(cols):
        at = [names.index(c) for c in cols]
    elif not any(c in names for c in cols) and len(names) == len(cols):
        print('      %s: the header names none of the columns: taken by position' % os.path.basename(path))
        at = list(range(len(cols)))
    else:
        m.die('%s: columns %s, %s expected' % (path, ' '.join(names), ' '.join(cols)))
    return [{c: r[k] for c, k in zip(cols, at)} for r in rows]


def cells(path):
    """The cell columns of a Tecplot BLOCK field (nodes, then cell-centred variables), every zone's in zone order."""
    L = open(path).read().split('\n')
    names = L[0].split('=')[1].split()
    heads = [n for n, l in enumerate(L) if l.lstrip().startswith('ZONE')] + [len(L)]
    cols = {n: [] for n in names[3:]}
    for z in range(len(heads) - 1):
        I, J, K = [int(re.search(r'\b%s=(\d+)' % c, L[heads[z]]).group(1)) for c in 'IJK']
        vals = [float(x) for l in L[heads[z] + 1:heads[z + 1]] if not re.match(r'\s*[A-Za-z]', l) for x in l.split()]
        nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
        off = 3 * nn
        for n in names[3:]:
            cols[n] += vals[off:off + nc]
            off += nc
    return cols


def steps(run, log='run.log'):
    """The report's coupling steps (mi2check.report), each with 'inj', the values of its igloo-injected line."""
    txt = m.read_log(os.path.join(run, log))
    st = m.report(txt)
    inj = [[float(x) for x in l.split()[2:]] for l in txt.split('\n') if l.startswith(' [MI2-report] igloo-injected')]
    if not st or len(inj) != len(st) or any('parcels1' not in s for s in st):
        m.die('%s/%s: %d coupling steps, %d igloo-injected lines (one per step IGLOO shares expected)'
              % (run, log, len(st), len(inj)))
    for s, v in zip(st, inj):
        if len(v) != 2:
            m.die('%s/%s: igloo-injected holds %d values, 2 expected (one material)' % (run, log, len(v)))
        if len(s['parcels0']) != 5 or len(s['parcels1']) != 5:
            m.die('%s/%s: igloo-parcels holds %d values, 10 expected' % (run, log, len(s['parcels0']) +
                                                                       len(s['parcels1'])))
        s['inj'] = v
    return st, txt


def gas_state(run):
    """p, rho, T [K] of the initial gas (uniform) and R [J/(kg K)] of INPUT/gas-phase.txt's species."""
    g = cells(os.path.join(run, 'INPUT', 'gas-ic.tec'))
    rho = [sum(v) for v in zip(*[x for k, x in g.items() if k.startswith('rho')])]
    if max(rho) != min(rho) or max(g['p']) != min(g['p']):
        m.die('%s: the initial gas is not uniform' % run)
    W = float(open(os.path.join(run, 'INPUT', 'gas-phase.txt')).read().split('\n')[1].split()[1])
    R = RUNIV / W
    return g['p'][0], rho[0], g['p'][0] / (rho[0] * R), R


def releases(sites, st, p, dx, cad):
    """The rule replayed on the run's clock: per site its release times, [(t, j)] in release order (site order within a
    step), and the worst distance in steps of a test from its tie. A test at step n (clock t0): pending > 0 (from step
    2 on), the own-born count (the site's parcels whose position EPS + v (t - t_r) is short of dx) <= N, and
    t - tLast >= cad (1 - RULE)."""
    v = p['kV'] * p['u']
    t_start = st[0]['t0']
    last = [t_start] * len(sites)
    born = [[] for _ in sites]
    out, worst = [], float('inf')
    for n, s in enumerate(st):
        t, dt = s['t0'], s['t1'] - s['t0']
        if n == 0 or p['N'] <= 0:
            continue
        for j in range(len(sites)):
            near = born[j][-(p['N'] + 2):]           # the older ones left the cell steps ago
            inside = sum(1 for r in near if EPS + v * (t - r) < dx)
            for r in near:
                worst = min(worst, abs(EPS + v * (t - r) - dx) / (v * dt))
            worst = min(worst, abs(t - last[j] - cad) / dt)
            if inside <= p['N'] and t - last[j] >= cad * (1.0 - RULE):
                born[j].append(t)
                last[j] = t
                out.append((t, j))
    return born, out, worst


def site_of(sites, row):
    """The site whose pinned point is nearest the row (in y and z), and the row's distance from it."""
    j = min(range(len(sites)), key=lambda q: abs(row['Y'] - sites[q]['p'][1]) + abs(row['Z'] - sites[q]['p'][2]))
    return j, max(abs(row[c] - sites[j]['p'][q]) for q, c in enumerate('XYZ'))


def uniform(run, U0):
    g = cells(os.path.join(run, 'OUTPUT', 'gas-field.tec'))
    rho = [sum(v) for v in zip(*[x for k, x in g.items() if k.startswith('rho')])]
    spread = max((max(x) - min(x)) / abs(sum(x) / len(x)) for x in (rho, g['u'], g['p'], g['T']))
    return spread, max(abs(u - U0) for u in g['u']) / U0


def cumulative(rows):
    """The times of rows in order and the sum of their masses M up to each."""
    rows = sorted(rows, key=lambda r: r['time'])
    t = [r['time'] for r in rows]
    c = [0.0]
    for r in rows:
        c.append(c[-1] + r['M'])
    return t, c


def upto(tc, t):
    """The mass of the rows of time t or earlier (the clock's last digits aside)."""
    return tc[1][bisect.bisect_right(tc[0], t * (1.0 + TOL_CLOCK))]


def books(st, Rtot, rel, ext, label):
    """Every step: released + pending = the inflow since the start; released = the record's masses up to the step;
    in flight = released - exited; in flight changes by the step's releases less its exits."""
    t_start = st[0]['t0']
    w = [0.0] * 4
    R_ = cumulative(rel) if rel is not None else None
    E_ = cumulative(ext)
    prev = None
    for s in st:
        mass, pend = s['inj']
        inflow = Rtot * (s['t1'] - t_start)
        w[0] = max(w[0], abs(mass + pend - inflow) / inflow)
        if R_ is not None:
            got = upto(R_, s['t0'])
            w[1] = max(w[1], abs(mass - got) / max(mass, got) if max(mass, got) > 0.0 else 0.0)
        out = upto(E_, s['t1'])
        if mass > 0.0:
            w[2] = max(w[2], abs(s['parcels1'][0] - (mass - out)) / mass)
        if prev is not None and mass > 0.0:
            out0 = upto(E_, prev['t1'])
            w[3] = max(w[3], abs((s['parcels1'][0] - s['parcels0'][0]) - ((mass - prev['inj'][0]) - (out - out0))) / mass)
        prev = s
    m.claim(w[0] <= TOL_MASS, '%s: every step, released + pending vs the sites\' inflow since the start, '
            'R (t1 - t0): worst %.2e (tol %.0e, %d steps)' % (label, w[0], TOL_MASS, len(st)))
    if R_ is not None:
        m.claim(w[1] <= TOL_MASS, '%s: every step, released (igloo-injected) vs the masses of the release record up to '
                'the step: worst %.2e (tol %.0e)' % (label, w[1], TOL_MASS))
    m.claim(w[2] <= TOL_MASS, '%s: every step, in flight (igloo-parcels) vs released - exited (exit record): worst '
            '%.2e of released (tol %.0e)' % (label, w[2], TOL_MASS))
    m.claim(w[3] <= TOL_MASS, '%s: every step, the change in flight vs the step\'s releases less its exits: worst %.2e '
            'of released (tol %.0e)' % (label, w[3], TOL_MASS))


# --- modes -----------------------------------------------------------------------------------------------------------

def slots(path):
    """The population file's time and its live slots, each (group, ID, the cell's four integers, the random state,
    the twelve reals); layouts 1 to 4 (igloo-outputs' outputs.py reads the same layouts)."""
    b = open(path, 'rb').read()
    ver = struct.unpack_from('<i', b, 8)[0] if b[:8] == b'IGLOOPOP' else None
    if ver not in (1, 2, 3, 4):
        m.die('%s: not a population file of layout 1 to 4' % path)
    size = {1: 124, 2: 124, 3: 144, 4: 148}[ver]
    t, nmat = struct.unpack_from('<di', b, 12)
    o = 24 + (4 if ver == 4 else 0)
    live = []
    for _ in range(nmat):
        n, = struct.unpack_from('<i', b, o)
        o += 4 + n
        ng, = struct.unpack_from('<i', b, o)
        o += 4
        for g in range(1, ng + 1):
            _, ns = struct.unpack_from('<qi' if ver == 4 else '<ii', b, o)
            o += 12 if ver == 4 else 8
            for _ in range(ns):
                v = struct.unpack_from('<q4iq12d' if ver == 4 else '<5iq12d', b, o)
                o += size
                if v[6] >= 0.0:
                    live.append((g,) + v)
    return t, live


if mode == 'deck':
    run = args[0]
    p = params(run)
    inp = os.path.join(run, 'INPUT')
    P, rho, T, R = gas_state(run)
    rows = [l.split() for l in open(os.path.join(inp, 'gas-thermo.dat')) if re.match(r'\s*[0-9]', l)]
    U0 = p['u']
    cps = {float(x[1]) for x in rows if int(T) <= float(x[0]) <= int(T + U0 ** 2 / 1000.0) + 2}
    if len(cps) != 1:
        m.die('deck: the gas tables are not of one cp between %d K and the stagnation temperature (%d values): run '
              'shared.py perfect-gas first' % (int(T), len(cps)))
    cp = cps.pop()
    T0, g = T + U0 ** 2 / (2.0 * cp), rho * U0
    # the gas at u along x
    L = open(os.path.join(inp, 'gas-ic.tec')).read().split('\n')
    names = L[0].split('=')[1].split()
    heads = [i for i, l in enumerate(L) if l.lstrip().startswith('ZONE')] + [len(L)]
    for z in range(len(heads) - 1):
        I, J, K = [int(re.search(r'\b%s=(\d+)' % c, L[heads[z]]).group(1)) for c in 'IJK']
        at = [i for i in range(heads[z] + 1, heads[z + 1]) if L[i].strip() and not re.match(r'\s*[A-Za-z]', L[i])]
        nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
        if len(at) != 3 * nn + (len(names) - 3) * nc:
            m.die('deck: %s zone %d does not hold one value per line for its mesh' % (os.path.join(inp, 'gas-ic.tec'),
                                                                                    z + 1))
        u0 = 3 * nn + (names.index('u') - 3) * nc
        for c in range(nc):
            L[at[u0 + c]] = ' %.17E' % U0
    open(os.path.join(inp, 'gas-ic.tec'), 'w').write('\n'.join(L))
    # faces 1 and 2: inlet and outlet in place of the periodic pair
    gas403 = '  %.16E,  %.16E,         normal,         normal,  %.16E,  %.16E,' % (T0, g, 1.0, 1.0)
    part401 = '  %.16E  %.16E         normal         normal  %.16E  %.16E  %.16E Dirac  %.16E  %.16E' % (
        p['krho'], p['kV'], p['kT'], p['rp'], 0.0, 0.0, p['Gg'] * g)
    for name, inl in (('gas-bc.txt', (403, gas403)), ('part-bc.txt', (401, part401))):
        path = os.path.join(inp, name)
        if os.path.islink(path):
            m.die('deck: %s is a link' % path)
        src, out, k, n = open(path).read().split('\n'), [], 0, [0, 0]
        while k < len(src):
            f = src[k].split()
            if len(f) == 6 and f[5] == '201' and f[4] in ('1', '2'):
                face = int(f[4])
                out.append(''.join('%8s' % x for x in f[:5] + [str(inl[0] if face == 1 else 400)]))
                if face == 1:
                    out.append(inl[1])
                k, n[face - 1] = k + 2, n[face - 1] + 1     # a periodic record holds its partner on the next line
                continue
            out.append(src[k])
            k += 1
        if n[0] == 0 or n[0] != n[1]:
            m.die('deck: %s: %d periodic records on face 1, %d on face 2' % (path, n[0], n[1]))
        open(path, 'w').write('\n'.join(out))
        print('[deck] %s: %d records of face 1 -> %d, %d of face 2 -> 400' % (name, n[0], inl[0], n[1]))
    print('[deck] gas: u %.17g m/s, T %.17g K, p %.17g Pa, rho %.17g kg/m3, R %.17g J/(kg K), cp %.17g J/(kg K)'
          % (U0, T, P, rho, R, cp))
    print('[deck] 403: T0 %.17g K, g %.17g kg/(s m2); 401: krho %g, kV %g, kT %g, rp %g m, G %.17g kg/(s m2)'
          % (T0, g, p['krho'], p['kV'], p['kT'], p['rp'], p['Gg'] * g))
    sys.exit(0)

if mode == 'by-id':
    # two runs whose parcels never share a cell with another rank's: every record, snapshot row and slot equal, by
    # (group, ID), no key held twice
    one, two = args
    for name, names in (('part-injection-A.bin', REC), ('part-outloc-A.bin', EXIT), ('part-snapshot-A.bin', None)):
        (A, ra, cols), (B, rb, _) = [keyed(os.path.join(d, 'OUTPUT', name), names) for d in (one, two)]
        bad = [i for i in A if i in B and any(A[i][c] != B[i][c] or not math.isfinite(A[i][c]) for c in cols)]
        m.claim(sorted(A) == sorted(B) and len(A) > 0 and not bad and ra == rb == 0, '%s: the same %d IDs (%d in %s), '
                'none held twice (%d, %d rows repeat one), every column of each row equal and finite (%d rows differ%s)'
                % (name, len(A), len(B), os.path.basename(two), ra, rb, len(bad),
                   ', the first %s' % (min(bad),) if bad else ''))
    (ta, A), (tb, B) = [slots(os.path.join(d, 'OUTPUT', 'part-population.bin')) for d in (one, two)]
    ra, rb = len(A) - len({(s[0], s[1]) for s in A}), len(B) - len({(s[0], s[1]) for s in B})
    A, B = {(s[0], s[1]): s for s in A}, {(s[0], s[1]): s for s in B}
    bad = [k for k in A if k in B and (A[k] != B[k] or not all(math.isfinite(v) for v in A[k][7:]))]
    m.claim(ta == tb and sorted(A) == sorted(B) and len(A) > 0 and not bad and ra == rb == 0, 'part-population.bin: '
            'the time (%.17g, %.17g), the same %d live slots by (group, ID) (%d in %s), none held twice (%d, %d slots '
            'repeat one), every field of each equal and finite (%d differ%s)'
            % (ta, tb, len(A), len(B), os.path.basename(two), ra, rb, len(bad),
               ', the first %s' % (min(bad),) if bad else ''))
    m.done('igloo-injection')

if mode in ('same', 'same-as'):
    for f in args[2:]:
        x, y = [open(os.path.join(r, 'OUTPUT', f), 'rb').read() for r in args[:2]]
        m.claim(x == y and len(x) > 0, '%s: the same bytes as the run in one go (%d)' % (f, len(x)))
    m.done('igloo-injection')

if mode == 'walls':
    path = os.path.join(args[0], 'INPUT', 'part-bc.txt')
    src, out, k, n = open(path).read().split('\n'), [], 0, 0
    while k < len(src):
        f = src[k].split()
        if len(f) == 6 and f[5] == '401' and f[4] == '1':
            out.append(''.join('%8s' % x for x in f[:5] + ['301']))
            k, n = k + 2, n + 1
            continue
        out.append(src[k])
        k += 1
    if n == 0:
        m.die('walls: %s holds no 401 record on face 1' % path)
    open(path, 'w').write('\n'.join(out))
    print('[walls] part-bc.txt: %d records of face 1 401 -> 301' % n)
    sys.exit(0)

if mode == 'same-tree':
    a, b = [os.path.join(r, 'OUTPUT') for r in args[:2]]
    fa, fb = sorted(os.listdir(a)), sorted(os.listdir(b))
    diff = [f for f in fa if f in fb and open(os.path.join(a, f), 'rb').read() != open(os.path.join(b, f), 'rb').read()]
    m.claim(fa == fb and not diff and len(fa) > 0, 'the same %d files in OUTPUT/, every byte (other names: %s; '
            'differing: %s)' % (len(fa), sorted(set(fa) ^ set(fb)), diff))
    m.done('igloo-injection')

if mode == 'version':
    # layouts 1 and 3 (IGLOO 2.3): 3 the sites' state; 4 (IGLOO 2.4: 64-bit IDs): its parts word after the material
    # count, bit 1 the injection section, bit 2 the wall window
    path, want = args[0], args[1]
    if want not in ('sites', 'plain'):
        m.die('version <file> sites|plain')
    b = open(path, 'rb').read()
    v = struct.unpack_from('<i', b, 8)[0] if b[:8] == b'IGLOOPOP' else None
    parts = struct.unpack_from('<i', b, 24)[0] if v == 4 else None
    ok = v in (3, 4) and (v == 3 or parts & 1) if want == 'sites' else v in (1, 4) and (v == 1 or parts == 0)
    m.claim(ok, '%s: population layout %s, sections %s (%s expected: %s)' % (os.path.basename(path), v, parts, want,
            'the sites\' state' if want == 'sites' else 'nothing after the slots'))
    m.done('igloo-injection')

if mode == 'continued':
    one, two = args
    a = [l for l in m.read_log(os.path.join(one, 'run.log')).split('\n')
         if l.startswith((' [MI2-report] igloo-injected', ' [MI2-report] igloo-parcels'))]
    b = [l for l in m.read_log(os.path.join(two, 'run2.log')).split('\n')
         if l.startswith((' [MI2-report] igloo-injected', ' [MI2-report] igloo-parcels'))]
    m.claim(0 < len(b) < len(a) and a[len(a) - len(b):] == b, 'the restart\'s %d lines igloo-injected and '
            'igloo-parcels are the text of those of the same steps of the run in one go' % len(b))
    st1, _ = steps(two)
    st2, _ = steps(two, 'run2.log')
    sites, _, _, _ = inlet(two)
    g, rec = deck_values(two)
    Rtot = math.fsum(rec['krho'] * (g + rec['G']) * s['A'] for s in sites)
    w = max(abs(s['inj'][0] + s['inj'][1] - Rtot * (s['t1'] - st1[0]['t0'])) / (Rtot * (s['t1'] - st1[0]['t0']))
            for s in st2)
    m.claim(w <= TOL_MASS, 'every step of the restart, released + pending vs the inflow since the first run\'s start: '
            'worst %.2e (tol %.0e)' % (w, TOL_MASS))
    rel = table(os.path.join(one, 'OUTPUT', 'part-injection-A.bin'), REC)
    t = st2[0]['t0']
    hit = [r for r in rel if abs(r['time'] - t) <= TOL_CLOCK * t]
    m.claim(len(hit) == 0 and abs(t - st1[-1]['t1']) <= TOL_CLOCK * t, 'the restart\'s first step starts at %.12e s, '
            'the first part\'s end, and the run in one go releases nothing then (%d rows): the face records the restart '
            'evaluates on the restored gas enter no parcel' % (t, len(hit)))
    m.done('igloo-injection')

if mode == 'twin':
    ROUNDOFF = 1e-3

    RESOLVED, ULPS = 1e-8, 4
    one, two, opt = args[0], args[1], args[2:]
    log = opt[opt.index('--log') + 1] if '--log' in opt[:-1] else 'run.log'
    flo = opt[opt.index('--floor') + 1] if '--floor' in opt[:-1] else None
    rule = opt[opt.index('--rule') + 1] if '--rule' in opt[:-1] else 'leg'
    rlist = opt[opt.index('--roundoff') + 1] if '--roundoff' in opt[:-1] else None
    leg = opt[opt.index('--leg') + 1] if '--leg' in opt[:-1] else None
    pop = '--pop' in opt
    rest = [x for x in opt if x not in ('--log', log, '--floor', flo, '--rule', rule, '--pop', '--roundoff', rlist,
                                        '--leg', leg)]
    measure = rest == ['--measure'] and flo is None and log == 'run.log' and rlist is None
    K = float(rest[0]) if len(rest) == 1 and flo is not None and re.match(r'[0-9.eE+-]+$', rest[0]) else None
    if not measure and (K is None or rlist is None or leg is None) or rule not in ('leg', 'column'):
        m.die('twin <one> <run> <K> --floor <twin>,... --roundoff <list> --leg <name> [--rule leg|column] [--log <name>] '
              '[--pop] | twin <one> <twin> --measure [--pop]')

    def collect(a, b, logb):
        """The exact checks (ok, text) and the compared columns {column: [(x, y)]} of runs a and b."""
        checks, cols = [], {}
        for name, names, exact in (('part-injection-A.bin', REC, ('X', 'Y', 'Z', 'd_p', 'm_p')),
                                   ('part-outloc-A.bin', EXIT, ('bc', 'd_p')), ('part-snapshot-A.bin', None, ())):
            (A, ra, names), (B, rb, _) = [keyed(os.path.join(d, 'OUTPUT', name), names) for d in (a, b)]
            checks.append((sorted(A) == sorted(B) and len(A) > 0 and ra == rb == 0, '%s: the same %d IDs (%d in the '
                           'run on ranks), none held twice (%d, %d rows repeat one)' % (name, len(A), len(B), ra, rb)))
            both = [i for i in A if i in B]
            if exact:
                checks.append((all(A[i][c] == B[i][c] for i in both for c in exact),
                               '%s: %s equal, row by row' % (name, ' '.join(exact))))
            for c in names:
                if c not in exact and c != 'ID':
                    cols[(name, c)] = [(A[i][c], B[i][c]) for i in both]
        sa, sb = steps(a)[0], steps(b, logb)[0]
        sa = sa[len(sa) - len(sb):] if 0 < len(sb) <= len(sa) else sa
        checks.append((len(sa) == len(sb) > 0, 'the report: %d steps of %s, the same steps of one rank\'s run (%d)'
                       % (len(sb), logb, len(sa))))
        for key, n in (('t0', 1), ('t1', 1), ('inj', 2), ('parcels0', 5), ('parcels1', 5)):
            for q in range(n):
                get = (lambda s: s[key]) if n == 1 else (lambda s: s[key][q])
                cols[('report', key, q)] = [(get(x), get(y)) for x, y in zip(sa, sb)]
        if pop:
            (ta, A), (tb, B) = [slots(os.path.join(d, 'OUTPUT', 'part-population.bin')) for d in (a, b)]
            ra, rb = len(A) - len({(s[0], s[1]) for s in A}), len(B) - len({(s[0], s[1]) for s in B})
            A, B = {(s[0], s[1]): s for s in A}, {(s[0], s[1]): s for s in B}
            checks.append((sorted(A) == sorted(B) and len(A) > 0 and ra == rb == 0, 'part-population.bin: the same %d '
                           'live slots by (group, ID) (%d in the run on ranks), none held twice (%d, %d slots repeat '
                           'one)' % (len(A), len(B), ra, rb)))
            both = [k for k in A if k in B]
            checks.append((all(A[k][2:7] == B[k][2:7] for k in both), 'part-population.bin: each slot\'s cell and '
                           'random state equal'))
            cols[('population', 'time')] = [(ta, tb)]
            for w in range(7, 19):
                cols[('population', w - 7)] = [(A[k][w], B[k][w]) for k in both]
        return checks, cols

    def ulp(x):
        return 2.0 ** (math.frexp(abs(x))[1] - 53) if x else 0.0

    def nonfinite(cols):
        """The columns holding a NaN or an infinity on either side, and how many such values."""
        bad = {c: sum(1 for x, y in xy for v in (x, y) if not math.isfinite(v)) for c, xy in cols.items()}
        return {c: n for c, n in bad.items() if n}

    def floor(draws):
        """{column: (S, D, dmin)} over the floor runs (S the largest |value|, D and dmin the largest and the smallest
        over the runs of the largest |a - b|), and {column: 'resolved' | 'roundoff' | 'ambiguous'}."""
        fl = {}
        for cols in draws:
            for c, xy in cols.items():
                xy = [(x, y) for x, y in xy if math.isfinite(x) and math.isfinite(y)]
                S = max([abs(v) for x, y in xy for v in (x, y)] + [0.0])
                D = max([abs(x - y) for x, y in xy] + [0.0])
                s0, d0, n0 = fl.get(c, (0.0, 0.0, float('inf')))
                fl[c] = (max(s0, S), max(d0, D), min(n0, D))
        cls = {c: 'roundoff' if S > 0 and D > ROUNDOFF * S else 'ambiguous' if S > 0 and D > RESOLVED * S else
               'resolved' for c, (S, D, _) in fl.items()}
        return fl, cls

    def worst_resolved(fl, cls):
        F, where = 0.0, None
        for c, (S, D, _) in fl.items():
            if cls[c] == 'resolved' and S > 0 and D / S > F:
                F, where = D / S, c
        return F, where

    name = lambda c: ' '.join(str(x) for x in c)
    if measure:
        cols = collect(one, two, 'run.log')[1]
        fl, cls = floor([cols])
        F, where = worst_resolved(fl, cls)
        print('[measure] worst %.3e (%s); %d round-off columns, %d between the classes, %d with a NaN or an infinity'
              % (F, name(where) if where else '-', sum(1 for v in cls.values() if v == 'roundoff'),
                 sum(1 for v in cls.values() if v == 'ambiguous'), len(nonfinite(cols))))
        sys.exit(0)
    draws = []
    for P in flo.split(','):
        cols = collect(one, P, 'run.log')[1]
        for c, n in sorted(nonfinite(cols).items(), key=str):
            m.claim(False, 'the floor run %s: %s holds %d NaN or infinite values' % (os.path.basename(P), name(c), n))
        draws.append(cols)
    fl, cls = floor(draws)
    for c in sorted((c for c, v in cls.items() if v == 'ambiguous'), key=str):
        S, D, _ = fl[c]
        m.claim(False, 'the floor: %s moves by %.3e of its scale, between %g (resolved) and %g (round-off): neither'
                % (name(c), D / S, RESOLVED, ROUNDOFF))
    F, where = worst_resolved(fl, cls)
    # the closed list: a round-off column, and a spread above 10, only where the leg's list names them
    listed = read_roundoff(rlist, leg)
    lname = lambda c: (str(c[0]), ' '.join(str(x) for x in c[1:]))
    for c in sorted((c for c, v in cls.items() if v == 'roundoff'), key=str):
        if lname(c) not in listed:
            m.claim(False, 'the floor: %s | %s holds round-off (a floor run moves it by %.3e of its scale) and the list '
                    'of leg %s does not name it' % (lname(c) + (fl[c][1] / fl[c][0], leg)))
    if rule == 'leg':
        own = [c for c, v in cls.items() if v == 'roundoff'] + ([where] if where else [])
    else:
        own = [c for c, (S, D, _) in fl.items() if D > ULPS * ulp(S) and cls[c] != 'ambiguous']
    spread = [(fl[c][1] / fl[c][2], c) for c in own if fl[c][2] > 0]
    sp, sat = max(spread) if spread else (0.0, None)
    for s, c in sorted([(float('inf'), c) for c in own if fl[c][2] <= 0] + [x for x in spread if x[0] > 10.0], key=str):
        if not listed.get(lname(c), False):
            m.claim(False, 'the floor: %s | %s: the largest over the smallest floor difference is %.3g, above 10, and the '
                    'list of leg %s does not allow it (more floor runs, or a reason)' % (lname(c) + (s, leg)))
    n10, n0 = sum(1 for s, _ in spread if s > 10.0), sum(1 for c in own if fl[c][2] <= 0)
    print('      floor of %s and %s: F %.3e (%s), %d round-off columns, %d resolved; %s rule' % (
        os.path.basename(one), ', '.join(os.path.basename(P) for P in flo.split(',')), F, name(where) if where else '-',
        sum(1 for v in cls.values() if v == 'roundoff'), sum(1 for v in cls.values() if v == 'resolved'), rule))
    print('      draws: largest/smallest floor difference over the %d floor runs, over the %d columns whose floor sets '
          'their bound: worst %.3g (%s); %d above 10; %d left unmoved by a floor run; list of leg %s: %d columns named'
          % (len(draws), len(own), sp, name(sat) if sat else '-', n10, n0, leg, len(listed)))
    checks, cols = collect(one, two, log)
    for ok, text in checks:
        m.claim(ok, text)
    for c, n in sorted(nonfinite(cols).items(), key=str):
        m.claim(False, '%s holds %d NaN or infinite values' % (name(c), n))
    worst, wc, bad = {'leg': 0.0, 'column': 0.0}, '-', 0
    for c, xy in cols.items():
        S, D, _ = fl.get(c, (0.0, 0.0, 0.0))
        S = max([S] + [abs(v) for x, y in xy for v in (x, y) if math.isfinite(v)])
        b = {'leg': K * D if cls.get(c) == 'roundoff' else K * F * S, 'column': K * max(D, ULPS * ulp(S))}
        for x, y in xy:
            if x != y and math.isfinite(x) and math.isfinite(y):
                for rl in b:
                    r = abs(x - y) / b[rl] if b[rl] > 0 else float('inf')
                    if r > worst[rl]:
                        worst[rl] = r
                        wc = name(c) if rl == rule else wc
                bad += abs(x - y) > b[rule]
    other = 'column' if rule == 'leg' else 'leg'
    m.claim(bad == 0, 'every other value within its bound (K = %g, %s rule: %s): worst %.3e of the bound (%s), %d values '
            'off; %.3e under the %s rule' % (K, rule, 'K D in a round-off column, K F S in a resolved one' if rule == 'leg'
                                             else 'K max(D, %d ulp of S)' % ULPS, worst[rule], wc, bad, worst[other],
                                             other))
    m.done('igloo-injection')

run = args[0]
p = params(run)
sites, dx, Lx, dy = inlet(run)
g, rec = deck_values(run)
P, rho, T, R = gas_state(run)
st, txt = steps(run)
Rs = [rec['krho'] * (g + rec['G']) * s['A'] for s in sites]
Rtot = math.fsum(Rs)
v = rec['kV'] * p['u']
cad = (dx - EPS) / (v * (p['N'] + 1)) if p['N'] >= 0 else float('nan')
ext_path = os.path.join(run, 'OUTPUT', 'part-outloc-A.bin')
rel_path = os.path.join(run, 'OUTPUT', 'part-injection-A.bin')
ext = table(ext_path, EXIT) if os.path.exists(ext_path) else []
print('      deck: %d sites, N %d, u %.6g m/s, g %.12e kg/(s m2), G %.12e, krho %g, kV %g; site rate %.12e kg/s; '
      'cadence %.12e s; %d steps of %.6e s' % (len(sites), p['N'], p['u'], g, rec['G'], rec['krho'], rec['kV'], Rs[0],
                                              cad, len(st), st[0]['t1'] - st[0]['t0']))

if mode == 'crossings':
    nz = sum(1 for l in open(os.path.join(run, 'MESH', 'mesh.tec')) if l.lstrip().startswith('ZONE'))
    lo = [min(nodes(run, z)[0][0]) for z in range(nz)]
    faces = sorted(set(lo) - {min(lo)})
    start = keyed(rel_path)[0]
    end, rep_end = {}, 0
    for f in ('part-outloc-A.bin', 'part-snapshot-A.bin'):
        q = os.path.join(run, 'OUTPUT', f)
        rows = keyed(q)[0] if os.path.exists(q) else {}
        rep_end += sum(1 for k in rows if k in end)
        end.update({k: r['X'] for k, r in rows.items()})
    gone = [k for k in start if k not in end]
    back = [k for k in start if k in end and end[k] < start[k]['X']]
    n = sum(sum(1 for f in faces if start[k]['X'] < f <= end[k]) for k in start if k in end)
    m.claim(len(start) > 0 and not gone and not back and rep_end == 0 and len(end) == len(start),
            'crossings: %d released parcels, each with one end (an exit or the snapshot: %d without, %d in both, %d '
            'more ends than releases), none moved back along x (%d)' % (len(start), len(gone), rep_end,
                                                                      len(end) - len(start), len(back)))
    if len(args) > 1:
        m.claim(n == int(args[1]), 'crossings: %d of the faces x = %s, the closed form %s' % (n, ', '.join('%g' % f for
                                                                                                    f in faces), args[1]))
    print('CROSSINGS %d' % n)
    m.done('igloo-injection')

if mode == 'zero':
    m.claim(p['N'] == 0, 'the deck: parcels-per-cell = 0 (%d)' % p['N'])
    m.claim(all(s['inj'] == [0.0, 0.0] for s in st), 'no sites: igloo-injected 0 released, 0 pending at every step')
    m.claim(all(s['parcels1'][0] == 0.0 for s in st), 'nothing in flight at every step (igloo-parcels)')
    m.claim(not os.path.exists(rel_path) and not os.path.exists(rel_path[:-4] + '.dat'), 'no release record')
    m.done('igloo-injection')

rel = table(rel_path, REC)

if mode == 'slip':
    m.claim(rec['kV'] != 1.0, 'the deck: kV = %g' % rec['kV'])
    books(st, Rtot, rel, ext, 'slip')
    m.claim(len(rel) >= len(sites) and len(ext) > 0, '%d releases, %d exits' % (len(rel), len(ext)))
    spread, _ = uniform(run, p['u'])
    m.claim(spread > SLIP_SPREAD, 'the parcels\' slip moved the gas: its spread over the cells %.2e (floor %.0e)'
            % (spread, SLIP_SPREAD))
    m.done('igloo-injection')

# --- train ---------------------------------------------------------------------------------------------------------
m.claim(rec['kV'] == 1.0 and rec['kT'] == 1.0 and p['N'] > 0, 'the deck: kV %g, kT %g, parcels-per-cell %d'
        % (rec['kV'], rec['kT'], p['N']))
spread, du = uniform(run, p['u'])
m.claim(spread <= TOL_UNI and du <= TOL_UNI, 'the gas uniform at the end: spread of rho, u, p, T %.2e, u vs u0 %.2e '
        '(tol %.0e)' % (spread, du, TOL_UNI))
# MOSE's CFL step of the uniform gas, two directions of a one-layer box, no CFL ramp: IGLOO's offer never binds here
cp = float([l.split() for l in open(os.path.join(run, 'INPUT', 'gas-thermo.dat')) if re.match(r'\s*400(\.0)?\s', l)][0][1])
c = math.sqrt(cp / (cp - R) * R * T)
dt0 = 0.6 / ((p['u'] + c) / dx + c / dy)
wdt = max(abs((s['t1'] - s['t0']) - dt0) / dt0 for s in st)
m.claim(wdt <= TOL_DT, 'every step MOSE\'s step 0.6/((u + c)/dx + c/dy) = %.12e s: worst %.2e (tol %.0e)'
        % (dt0, wdt, TOL_DT))
born, want, worst = releases(sites, st, {'N': p['N'], 'u': p['u'], 'kV': rec['kV']}, dx, cad)
m.claim(worst >= MARGIN, 'every replayed test lies %.3f steps or more from its tie (at least %.2f)' % (worst, MARGIN))
got = [[] for _ in sites]
near = 0.25 * abs(sites[1]['p'][1] - sites[0]['p'][1])
lost = 0
for r in rel:
    j, dist = site_of(sites, r)
    lost += dist > near
    got[j].append(r)
m.claim(lost == 0, 'every row of the release record within a quarter of the site spacing (%.2e m) of a pinned point '
        'of the inlet (%d rows farther)' % (near, lost))
bad = [j for j in range(len(sites)) if len(got[j]) != len(born[j]) or
       any(abs(a['time'] - b) > TOL_CLOCK * b for a, b in zip(sorted(got[j], key=lambda r: r['time']), born[j]))]
m.claim(not bad and min(len(b) for b in born) >= 20, 'each site\'s release times are the rule\'s on the run\'s clock '
        '(%d to %d releases a site; sites off: %s)' % (min(len(b) for b in born), max(len(b) for b in born), bad[:4]))
w = 0.0
for j in range(len(sites)):
    t_prev = st[0]['t0']
    for r in sorted(got[j], key=lambda r: r['time']):
        w = max(w, abs(r['M'] - Rs[j] * (r['time'] - t_prev)) / (Rs[j] * (r['time'] - t_prev)))
        t_prev = r['time']
m.claim(w <= TOL_MASS, 'each parcel\'s mass M is its site\'s inflow krho (g + G) A since the site\'s last release: '
        'worst %.2e (tol %.0e)' % (w, TOL_MASS))
order = sorted(rel, key=lambda r: (r['time'], site_of(sites, r)[0]))
ids = [r['ID'] == n + 1 for n, r in enumerate(order)]
m.claim(all(ids) and len({r['ID'] for r in rel}) == len(rel), 'the IDs: 1 to %d (lastID 0 after a time-accurate set-up '
        'with sites), a step\'s in site order after the last given (%d off; first %d)'
        % (len(rel), ids.count(False), int(min(r['ID'] for r in rel))))
rho_p = m.at(m.zones(os.path.join(run, 'INPUT', 'part-properties.dat'), 2)['A'], T)
d = 2.0 * rec['rp']
mp = rho_p * math.pi / 6.0 * d ** 3
e = {'pos': 0.0, 'U': 0.0, 'VW': 0.0, 'T': 0.0, 'd': 0.0, 'm': 0.0, 'N': 0.0}
for r in rel:
    j = site_of(sites, r)[0]
    e['pos'] = max(e['pos'], *(abs(r[c] - sites[j]['p'][q]) for q, c in enumerate('XYZ')))
    e['U'] = max(e['U'], abs(r['U'] - v) / v)
    e['VW'] = max(e['VW'], abs(r['V']) / v, abs(r['W']) / v)
    e['T'] = max(e['T'], abs(r['T'] - rec['kT'] * T) / T)
    e['d'] = max(e['d'], abs(r['d_p'] - d) / d)
    e['m'] = max(e['m'], abs(r['m_p'] - mp) / mp)
    e['N'] = max(e['N'], abs(r['N'] * r['m_p'] - r['M']) / r['M'])
m.claim(e['pos'] <= TOL_POS, 'each row at its pinned point, EPS inside the face: worst %.2e m (tol %.0e)'
        % (e['pos'], TOL_POS))
m.claim(e['U'] <= TOL_V and e['VW'] <= TOL_V, 'each row\'s velocity kV u along x: worst %.2e, across %.2e (tol %.0e)'
        % (e['U'], e['VW'], TOL_V))
m.claim(e['T'] <= TOL_V, 'each row\'s temperature kT T of the gas: worst %.2e (tol %.0e)' % (e['T'], TOL_V))
m.claim(e['d'] <= 1e-14 and e['m'] <= TOL_MASS and e['N'] <= TOL_MASS, 'each row: d_p = 2 rp (%.1e), m_p = rho_p pi '
        'd^3/6 (%.1e), N m_p = M (%.1e)' % (e['d'], e['m'], e['N']))
# the exits: a parcel leaves through face 2 at the end of the step its path EPS + v (t - t_r) passes the length there
when = {r['ID']: r for r in rel}
ends = [s['t1'] for s in st]
exits = {e['ID']: e for e in ext}
miss, late, margin_x, want_x = 0, 0, float('inf'), 0
for i, r in when.items():
    k = bisect.bisect_left(ends, r['time'] + (Lx - EPS) / v)
    for n in (k - 1, k):                          # the crossing lies in step k: test both ends for their tie
        if 0 <= n < len(ends):
            margin_x = min(margin_x, abs(EPS + v * (ends[n] - r['time']) - Lx) / (v * (ends[n] - st[n]['t0'])))
    n = next((q for q in (k - 1, k, k + 1) if 0 <= q < len(ends) and EPS + v * (ends[q] - r['time']) > Lx), None)
    x = exits.get(i)
    if n is None:
        late += x is not None
    else:
        want_x += 1
        if x is None or abs(x['time'] - ends[n]) > TOL_CLOCK * ends[n] or x['M'] != r['M'] or int(x['bc']) != 400:
            miss += 1
m.claim(miss == 0 and late == 0 and len(ext) == want_x and want_x >= 100 and margin_x >= MARGIN,
        '%d exits through face 2 (bc 400), each at the end of the step its path passes the channel\'s length, with '
        'its release mass (%d off, %d early; %d expected; the closest %.3f steps from its tie)'
        % (len(ext), miss, late, want_x, margin_x))
books(st, Rtot, rel, ext, 'train')
m.claim(rec['G'] / (g + rec['G']) >= 0.25 and st[-1]['inj'][1] > 0.0,
        'non-vacuity: the fixed flux G carries %.3f of each site\'s inflow; the sites hold %.6e kg at the end'
        % (rec['G'] / (g + rec['G']), st[-1]['inj'][1]))
m.done('igloo-injection')
