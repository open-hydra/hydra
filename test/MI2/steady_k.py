#!/usr/bin/env python3
"""steady_k.py <run> <owners>[:<owners>...]: K of a steady rank deck, the most hand-overs of one parcel's path.

A steady IGLOO on several ranks stops a parcel where it enters a block of another rank and hands it over at the end of
the sweep, one hand-over per sweep: on a frozen gas the sweeps from K + 1 on are the one-rank sweep. <owners>: the rank
of each block, in block order, comma-separated (MOSE's partition of equal blocks: block b on rank (b - 1) mod r; a
decomposition map: its ranks). The deck: blocks of MESH/mesh.tec cut along x and equal, the x pair periodic, the gas
frozen at INPUT/gas-ic.tec, the parcels the streams of [IGLOO-BC] (lists x, y, up, diam), which IGLOO integrates first
on rank 0 (a stream has no injection cell): a stream that starts in a block of another rank is handed over at time 0.

Two derivations, one line per <owners>:
  closed : each stream moved along x through gas at rest by Stokes drag, cell by cell along its row of cells: in a
           cell of viscosity mu its velocity decays as exp(-t/tau), tau = rho_p d^2 / (18 mu) (rho_p: [GPB-Phase2] rho),
           until [IGLOO-Parameters] time-end; mu of the cell's temperature p / (rho R) (R of INPUT/gas-phase.txt's
           molar mass), linear in INPUT/gas-transport.dat. This is gas order 1's gas (the cell's value); at gas order 2
           the value varies inside a cell, so the line prints margin, the smallest distance from the stop of a parcel
           with K hand-overs to the next face between ranks ahead of it, in cells: a change of the travel smaller than
           that leaves K as it is;
  rows   : the one-rank run's text trajectories of its last sweep (OUTPUT/*-trajectories-*.dat, untagged; a row at each
           cell crossing, [IGLOO-IO] print-dcell): each piece between two rows in the block of its midpoint (a jump of
           more than half the box is the periodic wrap: no piece), starting on rank 0, the changes of rank counted.
Line: K owners=<o> closed=<K> rows=<K> parcels=<n> trajectories=<m> at-K=<parcels with K> margin=<cells>
crossed=<C> crossed-rows=<C>: C the most faces between ranks one path crosses (the hand-overs but the one at time 0,
whose parcel goes on from its injection state: after the gas moves, the sweeps from C + 1 on are the one-rank sweep).
Exit 1 when the two derivations differ for one <owners> (K or C), or when the trajectories do not name the parcels of
the streams."""
import bisect
import math
import os
import re
import sys

RUNIV = 8314.462618
run, layouts = sys.argv[1], [[int(r) for r in o.split(',')] for o in sys.argv[2].split(':')]


def ini(path):
    sec, out = None, {}
    for ln in open(path):
        ln = ln.split(';')[0].rstrip()
        m = re.match(r'^\[([^\]]+)\]', ln)
        if m:
            sec = m.group(1)
        elif '=' in ln and sec:
            k, v = ln.split('=', 1)
            out[(sec, k.strip())] = v.split()
    return out


def zones(path):
    L = open(path).read().split('\n')
    names = re.sub(r'^\s*VARIABLES\s*=\s*', '', L[0]).replace('"', '').replace(',', ' ').split()
    heads = [i for i, ln in enumerate(L) if ln.lstrip().startswith('ZONE')] + [len(L)]
    zs = []
    for z in range(len(heads) - 1):
        I, J, K = [int(re.search(r'\b%s\s*=\s*(\d+)' % c, L[heads[z]]).group(1)) for c in 'IJK']
        v = [float(x) for ln in L[heads[z] + 1:heads[z + 1]] if ln.strip() and not re.match(r'\s*[A-Za-z]', ln)
             for x in ln.split()]
        zs.append((I, J, K, v))
    return names, zs


cfg = ini(os.path.join(run, 'input.ini'))
tend = float(cfg[('IGLOO-Parameters', 'time-end')][0])
rhop = float(cfg[('GPB-Phase2', 'rho')][0])
xs, ys, us, ds = [[float(x) for x in cfg[('IGLOO-BC', k)]] for k in ('x', 'y', 'up', 'diam')]
W = float(open(os.path.join(run, 'INPUT', 'gas-phase.txt')).read().split('\n')[1].split()[1])
R = RUNIV / W
tab = [[float(x) for x in ln.split()[:2]] for ln in open(os.path.join(run, 'INPUT', 'gas-transport.dat'))
       if re.match(r'^\s*[0-9]', ln)]
Ts = [t[0] for t in tab]


def visc(T):
    k = bisect.bisect(Ts, T) - 1
    (t0, m0), (t1, m1) = tab[k], tab[k + 1]
    return m0 + (m1 - m0) * (T - t0) / (t1 - t0)


_, mz = zones(os.path.join(run, 'MESH', 'mesh.tec'))
I, J, Kz, v = mz[0]
nn = I * J * Kz
dx = v[1] - v[0]
x0b = v[0]
yn = [v[nn + j * I] for j in range(J)]
nb, ncb = len(mz), I - 1
if any(z[0] != I or z[1] != J for z in mz):
    sys.exit('steady_k: %s: blocks of unequal size' % run)
length = nb * ncb * dx
names, gz = zones(os.path.join(run, 'INPUT', 'gas-ic.tec'))
rho = [q for q, n in enumerate(names) if n.lower().startswith('rho')]
qp = names.index('p')
mu = {}                                    # (cell column over the box, row) -> mu
for b, (Ib, Jb, Kb, vb) in enumerate(gz):
    nnb, ncell = Ib * Jb * Kb, (Ib - 1) * (Jb - 1) * max(Kb - 1, 1)
    for c in range(ncell):
        r = sum(vb[3 * nnb + (q - 3) * ncell + c] for q in rho)
        p = vb[3 * nnb + (qp - 3) * ncell + c]
        mu[(b * ncb + c % (Ib - 1), (c // (Ib - 1)) % (Jb - 1))] = visc(p / (r * R))


def blk(xc):
    return min(int(xc // (ncb * dx)), nb - 1)


def closed(x, y, u, d):
    """the blocks the path runs through, in order, the stop (from the box's start) and the direction"""
    j = max(k for k in range(J - 1) if yn[k] <= y)
    xc, t = (x - x0b) % length, 0.0
    path, up = [blk(xc)], u > 0
    while t < tend and u != 0.0:
        c = min(int(xc // dx), nb * ncb - 1)
        tau = rhop * d * d / (18.0 * mu[(c, j)])
        edge = (c + 1) * dx if u > 0 else c * dx
        dist = abs(edge - xc)
        reach = abs(u) * tau * (1.0 - math.exp(-(tend - t) / tau))
        if reach < dist:
            xc += math.copysign(reach, u)
            break
        dt = -tau * math.log(1.0 - dist / (abs(u) * tau))
        t += dt
        u *= math.exp(-dt / tau)
        xc = (edge + (1e-9 * dx if u > 0 else -1e-9 * dx)) % length
        if blk(xc) != path[-1]:
            path.append(blk(xc))
    return path, xc, up


def trajectories():
    out = {}
    for f in sorted(os.listdir(os.path.join(run, 'OUTPUT'))):
        if not re.match(r'^.*-trajectories-[A-Za-z0-9]+\.dat$', f):
            continue
        key = None
        for ln in open(os.path.join(run, 'OUTPUT', f)):
            if ln.lstrip().startswith('ZONE'):
                m = re.search(r'ID\s+(\d+)', ln)
                if not m:
                    sys.exit('steady_k: %s: a zone title without an ID: %s' % (f, ln.strip()))
                key = (f, int(m.group(1)))
                out.setdefault(key, [])            # a later image of the parcel goes on its rows
            elif key is not None and re.match(r'^\s*-?[0-9.]', ln):
                out[key].append((float(ln.split()[0]) - x0b) % length)
    paths = {}
    for k, p in out.items():
        bl = []
        for a, b in zip(p, p[1:]):
            if abs(b - a) > 0.5 * length:
                continue
            m = blk(0.5 * (a + b))
            if not bl or bl[-1] != m:
                bl.append(m)
        paths[k] = bl or [blk(p[0])]
    return paths


def hops(path, own, start=0):
    """hand-overs of a path started on rank `start` (None: on the rank of its first block)"""
    r, h = (own[path[0]] if start is None else start), 0
    for b in path:
        if own[b] != r:
            h, r = h + 1, own[b]
    return h


cl = [closed(x, y, u, d) for x, y, u, d in zip(xs, ys, us, ds)]
rp = trajectories()
bad = len(rp) != len(cl)
for own in layouts:
    if len(own) != nb:
        sys.exit('steady_k: %d owners for %d blocks' % (len(own), nb))
    hc = [hops(p, own) for p, _, _ in cl]
    K = max(hc)
    faces = [k * ncb * dx for k in range(nb) if own[k] != own[k - 1]]
    ahead = [min(((f - xc) if up else (xc - f)) % length for f in faces) if faces else float('inf')
             for (p, xc, up), h in zip(cl, hc) if h == K]
    hr = max(hops(p, own) for p in rp.values()) if rp else -1
    C = max(hops(p, own, None) for p, _, _ in cl)
    cr = max(hops(p, own, None) for p in rp.values()) if rp else -1
    print('K owners=%s closed=%d rows=%d parcels=%d trajectories=%d at-K=%d margin=%.3f crossed=%d crossed-rows=%d' % (
        ','.join(map(str, own)), K, hr, len(cl), len(rp), hc.count(K), min(ahead) / dx, C, cr))
    bad |= K != hr or C != cr
sys.exit(1 if bad else 0)
