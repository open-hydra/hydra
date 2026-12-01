#!/usr/bin/env python3
"""Put a pressure pulse into the gas of a copy of this case: p = p0 (1 + A exp(-r^2 / w^2)) in every cell of every
zone of INPUT/gas-ic.tec, r the distance of the cell's centre (the mean of its eight nodes) from (XC, YC) in the x-y
plane; the densities and the velocity are kept, so the pulse is warmer gas. Used by check.sh on its deck bump: the
pulse starts inside the overlap and crosses the cut, and the energy the coupler sums must not move.

    make_case.py <case-dir>

Every other line of the file is kept byte for byte; the new values are written in the file's own number format (ATLAS
ICB's, its digits read from the first value line). Prints the pulse's range."""
import math
import os
import re
import sys

A, W, XC, YC = 0.1, 0.01, 0.05, 0.05


def fmt(v, nd):
    """ATLAS ICB's number format: ' 0.' + nd significant digits + 'E' + signed 3-digit exponent."""
    if v == 0.0:
        return ' 0.' + '0' * nd + 'E+000'
    s = '%.*E' % (nd - 1, abs(v))
    mant, ex = s.split('E')
    digits = mant[0] + mant[2:]
    return ('-' if v < 0 else ' ') + '0.' + digits + 'E%+04d' % (int(ex) + 1)


def main():
    tec = os.path.join(os.path.abspath(sys.argv[1]), 'INPUT', 'gas-ic.tec')
    lines = open(tec).read().split('\n')
    names = re.findall(r'"[^"]+"|\S+', lines[0].split('=', 1)[1])
    nd = len(re.match(r'^[ -]0\.(\d+)E[+-]\d{3}$', lines[2]).group(1))
    lo, hi, n = float('inf'), -float('inf'), 0
    z = 1
    while z < len(lines) and lines[z].startswith(' ZONE'):
        I, J, K = (int(x) for x in re.search(r'I\s*=\s*(\d+).*?J\s*=\s*(\d+).*?K\s*=\s*(\d+)', lines[z]).groups())
        nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
        first = z + 1
        X = [[float(lines[first + q * nn + m]) for m in range(nn)] for q in range(2)]
        p0 = first + 3 * nn + (names.index('p') - 3) * nc
        c = 0
        for k in range(K - 1):
            for j in range(J - 1):
                for i in range(I - 1):
                    nodes = [(i + a) + (j + b) * I + (k + e) * I * J for a in (0, 1) for b in (0, 1) for e in (0, 1)]
                    x = sum(X[0][m] for m in nodes) / 8.0
                    y = sum(X[1][m] for m in nodes) / 8.0
                    f = 1.0 + A * math.exp(-((x - XC) ** 2 + (y - YC) ** 2) / W ** 2)
                    p = float(lines[p0 + c]) * f
                    lines[p0 + c] = fmt(p, nd)
                    lo, hi, n = min(lo, p), max(hi, p), n + 1
                    c += 1
        z = first + 3 * nn + (len(names) - 3) * nc
    open(tec, 'w').write('\n'.join(lines))
    print('[make_case] %s: pressure pulse in %d cells, p %.6e .. %.6e Pa' % (tec, n, lo, hi))


if __name__ == '__main__':
    main()
