#!/usr/bin/env python3
"""relax-restart: the helpers of check.sh.

  fields.py <a.tec> <b.tec>     the largest difference between two Tecplot ASCII fields of one layout, as a fraction
                                of each variable's range in <a> (its largest magnitude where the range is below 1e-12
                                of it); one number
  fields.py --empty <store>     rewrites OUTPUT/<gas>igloo-relaxation.bin in place with the same iteration and mesh and
                                no variable held: a store that holds no source
"""
import re
import struct
import sys


def tec(f):
    """{variable: [values of every zone]} of a Tecplot BLOCK file (nodal coordinates, cell-centred variables)."""
    ls = open(f).read().split('\n')
    names = [t.strip('"') for t in re.findall(r'"[^"]+"|[^\s,]+', re.search(r'VARIABLES\s*=\s*(.*)', ls[0]).group(1))]
    num = re.compile(r'^\s*[-+]?(\d|\.\d)')
    zones = []
    for x in ls:
        if x.lstrip().startswith('ZONE'):
            I, J, K = (int(g) for g in re.search(r'I\s*=\s*(\d+).*?J\s*=\s*(\d+).*?K\s*=\s*(\d+)', x).groups())
            zones.append((I, J, K, []))
        elif zones and num.match(x):
            zones[-1][3].extend(float(t) for t in x.split())
    per = dict((n, []) for n in names)
    for I, J, K, tok in zones:
        nn, nc, p = I * J * K, (I - 1) * (J - 1) * max(1, K - 1), 0
        for n in names:
            cnt = nn if n.lower() in ('x', 'y', 'z') else nc
            per[n].extend(tok[p:p + cnt])
            p += cnt
        if p != len(tok):
            sys.exit('%s: the values do not fill its zones' % f)
    return per


def distance(a, b):
    ta, tb = tec(a), tec(b)
    if list(ta) != list(tb):
        sys.exit('the variables differ')
    worst = 0.0
    for n in ta:
        x, y = ta[n], tb[n]
        if len(x) != len(y):
            sys.exit('%s: the lengths differ' % n)
        scale = max(max(x) - min(x), 1e-12 * max(abs(v) for v in x), 1e-300)
        worst = max(worst, max(abs(u - v) for u, v in zip(x, y)) / scale)
    print('%.3e' % worst)


def empty(f):
    """Header (8 characters, iteration), blocks and variables, 3 cell counts per block, one logical per variable."""
    raw = open(f, 'rb').read()
    nb, nv = struct.unpack('<2i', raw[12:20])
    keep = 20 + 12 * nb
    open(f, 'wb').write(raw[:keep] + struct.pack('<%di' % nv, *([0] * nv)) + b'MI2RELXE')


if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == '--empty':
        empty(sys.argv[2])
    elif len(sys.argv) == 3:
        distance(sys.argv[1], sys.argv[2])
    else:
        sys.exit(__doc__)
