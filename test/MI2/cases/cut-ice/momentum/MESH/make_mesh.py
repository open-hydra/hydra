#!/usr/bin/env python3
"""Write MESH/mesh.tec of the momentum deck: ice-exchange's box (0.1 x 0.1 x 0.005 m, one cell layer in z) with an
interior owner, so that the box can stay periodic in x: the cut region never reaches the periodic faces.

  Block1 (the owner): a box of 12 x 10 cells of 4 mm (0.048 x 0.04 m) centred at (0.05137, 0.04871), rotated by
          20 degrees about z (the plane of MOSE's cut-overlap deck T, at this scale)
  Block2 (the cut block): ice-exchange's mesh, x in [0, 0.1] and y in [0, 0.1] in 20 cells of 5 mm (the same
          expression, the same digits)
  both:   z in [0, 0.005], 1 cell

Block1, the finer block, owns the overlap: Block2's cells inside it are retired, those its faces cut are cut cells,
merged with a neighbour where less than half of them is open. Block1 lies 17 mm or more from every face of the box.
Nodes in the format of ice-exchange's file (ORION tecplot ascii, BLOCK packing, one value per line).

    make_mesh.py [out]  default: mesh.tec beside this script"""
import math
import os
import sys

LZ = 0.005
H = (12, 10, 0.004, (0.05137, 0.04871), 20.0)


def owner():
    ni, nj, h, (cx, cy), deg = H
    a = deg * math.pi / 180.0
    ca, sa = math.cos(a), math.sin(a)
    x0, y0 = cx - ni * h / 2.0, cy - nj * h / 2.0
    X, Y = [], []
    for j in range(nj + 1):
        for i in range(ni + 1):
            x, y = x0 + i * h - cx, y0 + j * h - cy
            X.append(cx + ca * x - sa * y)
            Y.append(cy + sa * x + ca * y)
    return ni + 1, nj + 1, X, Y


def box():
    xs = [i * 0.1 / 20 for i in range(21)]
    ys = [j * 0.1 / 20 for j in range(21)]
    return 21, 21, [x for _ in ys for x in xs], [y for y in ys for _ in xs]


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'mesh.tec')
    lines = [' VARIABLES ="x" "y" "z"']
    for name, (ni, nj, X, Y) in (('Block1', owner()), ('Block2', box())):
        lines.append(' ZONE  T = %s, I=%d, J=%d, K=2, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL)' % (name, ni, nj))
        for comp in (X, Y):
            lines += [' %.15E' % v for _ in range(2) for v in comp]
        lines += [' %.15E' % z for z in (0.0, LZ) for _ in range(ni * nj)]
    with open(out, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('wrote %s: Block1 12x10x1 cells (rotated owner), Block2 20x20x1 cells' % out)


if __name__ == '__main__':
    main()
