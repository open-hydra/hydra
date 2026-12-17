#!/usr/bin/env python3
"""MESH/mesh.tec of pyrolysis-wall-inlet: one block, NX x NY x 1 cells, LX x LY x LZ, planar (one layer in z).
Face 3 (j = 1) is the pyrolysing wall, face 4 (j = NY) the outflow, faces 1 and 2 symmetry planes: a column blown
from below, one-dimensional in y. usage: make_mesh.py [path] (default MESH/mesh.tec)"""
import sys

NX, NY = 8, 12
LX, LY, LZ = 2.0e-3, 6.0e-3, 5.0e-4      # [m]


def main(path):
    ni, nj, nk = NX + 1, NY + 1, 2
    pts = [(LX * i / NX, LY * j / NY, LZ * k) for k in range(nk) for j in range(nj) for i in range(ni)]
    with open(path, 'w') as f:
        f.write(' VARIABLES ="x" "y" "z"\n')
        f.write(f' ZONE  T = Block1, I={ni}, J={nj}, K={nk}, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL)\n')
        for c in range(3):
            for p in pts:
                f.write(f' {p[c]: .15E}\n')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'MESH/mesh.tec')
