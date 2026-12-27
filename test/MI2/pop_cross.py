#!/usr/bin/env python3
"""pop_cross.py <run> <igloo-tools>: the crossings of a rank deck's population (make_blocks.py population: one parcel
per row and column, blocks that are boxes along x and y, the cells' rows straight along y), from the run's own files.

Parcel n is the n-th line of <run>/INPUT/part-population.txt (ID n). Its start block is the first zone of MESH/mesh.tec
whose box (its nodes' least and largest x and y) holds its x and y (lower bound in, upper out), its end block the cell
of its live slot in <run>/OUTPUT/part-population.bin (IGLOO's tests/tools/step_tools.py reads it), its end position and
velocity its row of <run>/OUTPUT/part-snapshot-A.dat. Travel: the end x less the start x along the parcel's motion (sign
of u), through the periodic pair (the box's length, the largest x of the mesh less its least, added where the end lies
behind the start). Rows: floor(y / dy) of the mesh's first cell height. Prints one line:
CROSS n=<parcels in another block> live=<live slots> parcels=<lines> up=<travel min> <max> down=<travel min> <max>
rows=<parcels in another row> reflected=<parcels whose v changed sign> (lengths in m; a direction without parcels: -)."""
import math
import os
import re
import sys

run, tools = sys.argv[1:3]
sys.path.insert(0, tools)
from step_tools import decode_pop  # noqa: E402


def mesh(path):
    L = open(path).read().split('\n')
    heads = [i for i, l in enumerate(L) if l.lstrip().startswith('ZONE')] + [len(L)]
    zs = []
    for z in range(len(heads) - 1):
        I, J, K = [int(re.search(r'\b%s\s*=\s*(\d+)' % c, L[heads[z]]).group(1)) for c in 'IJK']
        v = [float(x) for l in L[heads[z] + 1:heads[z + 1]] if not re.match(r'\s*[A-Za-z]', l) for x in l.split()]
        nn = I * J * K
        zs.append((v[:nn], v[nn:2 * nn], I))
    return zs


def block_of(x, y):
    for b, (xa, xb, ya, yb) in enumerate(boxes, 1):
        if xa <= x < xb and ya <= y < yb:
            return b
    sys.exit('pop_cross: a parcel at %g %g in no block' % (x, y))


zs = mesh(os.path.join(run, 'MESH', 'mesh.tec'))
X0, Y0, NI = zs[0]
y0, dy = Y0[0], Y0[NI] - Y0[0]
boxes = [(min(X), max(X), min(Y), max(Y)) for X, Y, _ in zs]
length = max(b[1] for b in boxes) - min(b[0] for b in boxes)
L = open(os.path.join(run, 'INPUT', 'part-population.txt')).read().split('\n')
head = L[0].split()
cx, cy, cu, cv = [head.index(k) for k in ('x', 'y', 'u', 'v')]
pop = [[float(x) for x in l.split()[1:]] for l in L[1:] if l.strip()]
pop = [[None] + r for r in pop]
if not dy > 0 or not length > 0:
    sys.exit('pop_cross: the first cell height or the box length is not > 0')
start = {n + 1: block_of(r[cx], r[cy]) for n, r in enumerate(pop)}
_, _, mats = decode_pop(os.path.join(run, 'OUTPUT', 'part-population.bin'))[:3]
live = {s['ID']: s['i'][0] for _, groups in mats for _, slots in groups for s in slots if s['time'] >= 0.0}
snap = {}
for l in open(os.path.join(run, 'OUTPUT', 'part-snapshot-A.dat')):
    w = l.split()
    if len(w) >= 11 and re.match(r'^-?[0-9.]', w[0]):
        snap[int(float(w[9]))] = (float(w[0]), float(w[1]), float(w[4]))
n = sum(1 for k, b in start.items() if k in live and live[k] != b)
trav = {1: [], -1: []}
rows = refl = 0
for k, r in enumerate(pop, 1):
    if k not in snap:
        continue
    X, Y, V = snap[k]
    s = 1 if r[cu] > 0 else -1
    d = s * (X - r[cx])
    if d < 0:
        d += length
    trav[s].append(d)
    rows += math.floor((Y - y0) / dy) != math.floor((r[cy] - y0) / dy)
    refl += r[cv] != 0.0 and V * r[cv] < 0
rng = lambda v: '%.6e %.6e' % (min(v), max(v)) if v else '- -'
print('CROSS n=%d live=%d parcels=%d up=%s down=%s rows=%d reflected=%d' % (n, len(live), len(pop), rng(trav[1]),
                                                                          rng(trav[-1]), rows, refl))
