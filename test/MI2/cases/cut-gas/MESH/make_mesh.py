#!/usr/bin/env python3
"""Write MESH/mesh.tec of the cut-overlap box: the domain of igloo-evap (0.1 x 0.1 x 0.005 m, one cell layer in z)
covered by two blocks that overlap in y, with cells that do not coincide in the overlap.

  Block1: x in [0, 0.1], 20 cells of 5 mm; y in [0, 0.06], 12 cells of 5 mm
  Block2: x in [0, 0.1], 20 cells of 5 mm; y in [0.0375, 0.1], 10 cells of 6.25 mm
  both:   z in [0, 0.005], 1 cell

The overlap y in [0.0375, 0.06] is 4.5 cells of Block1 and 3.6 cells of Block2. Block1, the finer block, owns it:
Block2's rows 1-3 lie wholly inside Block1 (retired), its row 4 is cut at y = 0.06 with an open fraction of 0.4 and
merged with row 5. Block1's nodes are those of igloo-evap's mesh.tec (the same expression, the same digits), so its
cells are the one-block twin's. Nodes in the format of that file (ORION tecplot ascii, BLOCK packing, one value per
line).

With a second argument n, Block1 has n rows of 5 mm (the case: 12). n = 13 puts its edge at y = 0.065, inside
Block2's row 5, whose open part above it is 0.6 of the cell: a cut cell left in no group (Block2's rows 1-4 retired).

    make_mesh.py [out [n]]  default: mesh.tec beside this script, n = 12"""
import os
import sys

LZ = 0.005


def blocks(n):
    """name, x nodes, y nodes of each block; n rows of Block1"""
    return [
        ('Block1', [i * 0.1 / 20 for i in range(21)], [j * 0.1 / 20 for j in range(n + 1)]),
        ('Block2', [i * 0.1 / 20 for i in range(21)], [0.0375 + j * 0.0625 / 10 for j in range(11)]),
    ]


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'mesh.tec')
    blks = blocks(int(sys.argv[2]) if len(sys.argv) > 2 else 12)
    lines = [' VARIABLES ="x" "y" "z"']
    for name, xs, ys in blks:
        zs = [0.0, LZ]
        ni, nj, nk = len(xs), len(ys), len(zs)
        lines.append(' ZONE  T = %s, I=%d, J=%d, K=%d, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL)' % (name, ni, nj, nk))
        for comp in range(3):
            for k in range(nk):
                for j in range(nj):
                    for i in range(ni):
                        v = (xs[i], ys[j], zs[k])[comp]
                        lines.append(' %.15E' % v)
    with open(out, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('wrote %s: %s' % (out, ', '.join('%s %dx%dx1 cells' % (n, len(x) - 1, len(y) - 1) for n, x, y in blks)))


if __name__ == '__main__':
    main()
