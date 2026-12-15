#!/usr/bin/env python3
"""make_population.py <case-dir> [loading dp]: IGLOO's initial population of igloo-exchange, one parcel per cell at its
centre, into <case-dir>/INPUT/part-population.txt.

The parcel of a cell holds `loading` times the gas mass of the cell (INPUT/gas-ic.tec) in particles of diameter dp at
the material density of INPUT/part-properties.dat; velocity up along x and temperature Tp. Defaults: [igloo-exchange] of
<case-dir>/input.ini. Line format (brief 4.5): material x y z u v w T d N."""
import math
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import mi2check as m


def centres(path):
    """Cell centres and volumes of a BLOCK mesh file (nodal x y z)."""
    L = open(path).read().split('\n')
    I, J, K = [int(re.search(r'\b%s=(\d+)' % c, L[1]).group(1)) for c in 'IJK']
    v = [float(x) for l in L[2:] for x in l.split()]
    nn = I * J * K
    X = [v[q * nn:(q + 1) * nn] for q in range(3)]
    out = []
    for k in range(K - 1):
        for j in range(J - 1):
            for i in range(I - 1):
                a = i + j * I + k * I * J
                corner = [a, a + 1, a + I, a + I + 1, a + I * J, a + I * J + 1, a + I * J + I, a + I * J + I + 1]
                c = [sum(X[q][n] for n in corner) / 8.0 for q in range(3)]
                vol = (X[0][a + 1] - X[0][a]) * (X[1][a + I] - X[1][a]) * (X[2][a + I * J] - X[2][a])
                out.append((c, vol))
    return out


def main():
    case = sys.argv[1]
    sec = m.read_ini(case + '/input.ini')['igloo-exchange']
    load = float(sys.argv[2]) if len(sys.argv) > 2 else float(sec['loading'])
    dp = float(sys.argv[3]) if len(sys.argv) > 3 else float(sec['dp'])
    up, Tp, mat = float(sec['up']), float(sec['Tp']), sec['material']
    rho_p = m.at(m.zones(case + '/INPUT/part-properties.dat', 2)[mat], Tp)
    g, _ = m.field(case + '/INPUT/gas-ic.tec')
    rho_g = [sum(x) for x in zip(*[v for k, v in g.items() if k.startswith('rho')])]
    cells = centres(case + '/MESH/mesh.tec')
    if len(cells) != len(rho_g):
        m.die('the mesh has %d cells, the gas field %d' % (len(cells), len(rho_g)))
    mp = rho_p * math.pi / 6.0 * dp ** 3
    with open(case + '/INPUT/part-population.txt', 'w') as f:
        f.write('material x y z u v w T d N\n')
        for (c, vol), rg in zip(cells, rho_g):
            f.write('%s %r %r %r %r 0.0 0.0 %r %r %r\n' % (mat, c[0], c[1], c[2], up, Tp, dp, load * rg * vol / mp))


main()
