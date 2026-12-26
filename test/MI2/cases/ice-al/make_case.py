#!/usr/bin/env python3
"""Rewrite the columns of INPUT/part-ic.tec that ATLAS ICB cannot set for this case.

ICB writes the condensed velocity equal to the gas velocity, the number density with pi rounded to 3.14
(ATLAS src/ICB/builder_dp.f90), and zeros for family 2, the alumina, empty at the start. This case wants the velocity
of [ice-exchange] up and an exact number density for family 1, the aluminium (the first value of [GPB-Phase2] rho),
and 1e-25 in every column of family 2 (ICE divides by its density). Run it after every regeneration (ICB's file then
becomes the stored one byte for byte):

    make_case.py [case-dir]        default: the directory of this script

It reads <case-dir>/input.ini ([GPB-Phase2] rho, [ICB-Block1] dp, [ice-exchange] up), rewrites the up_11 and np_11
columns and the six columns of family 2 of <case-dir>/INPUT/part-ic.tec in the number format of the file (ATLAS's, its
digits read from the first value line; every other line is kept byte for byte), and prints what it wrote. Idempotent."""
import configparser
import math
import os
import re
import sys


def read_ini(path):
    cfg = configparser.ConfigParser(inline_comment_prefixes=(';',), interpolation=None, strict=False)
    cfg.optionxform = str
    cfg.read(path)
    return cfg


def fmt(v, nd):
    """ATLAS ICB's number format: ' 0.' + nd significant digits + 'E' + signed 3-digit exponent."""
    if v == 0.0:
        return ' 0.' + '0' * nd + 'E+000'
    s = '%.*E' % (nd - 1, abs(v))              # d.ddd...E+ee, nd significant digits
    mant, ex = s.split('E')
    digits = mant[0] + mant[2:]
    return ('-' if v < 0 else ' ') + '0.' + digits + 'E%+04d' % (int(ex) + 1)


def digits_of(line):
    """Significant digits of a value line written by ATLAS (' 0.ddd...E+eee', the sign in place of the blank)."""
    m = re.match(r'^[ -]0\.(\d+)E[+-]\d{3}$', line)
    if not m:
        sys.exit('[make_case] not an ATLAS value line: %r' % line)
    return len(m.group(1))


def main():
    case = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(__file__))
    ini = os.path.join(case, 'input.ini')
    tec = os.path.join(case, 'INPUT', 'part-ic.tec')
    cfg = read_ini(ini)
    rho_mat = float(cfg['GPB-Phase2']['rho'].split()[0])
    dp = float(cfg['ICB-Block1']['dp'])
    up = float(cfg['ice-exchange']['up'])

    lines = open(tec).read().split('\n')
    names = [t.strip('"') for t in re.findall(r'"[^"]+"|\S+', lines[0].split('=', 1)[1])]
    I, J, K = (int(x) for x in re.search(r'I\s*=\s*(\d+).*?J\s*=\s*(\d+).*?K\s*=\s*(\d+)', lines[1]).groups())
    nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
    start, first = {}, 2
    for n in names:
        cnt = nn if n in ('x', 'y', 'z') else nc
        start[n] = first
        first += cnt
    empty = ['%sp_21' % c for c in 'ruvwTn']
    for key in ['rp_11', 'up_11', 'np_11'] + empty:
        if key not in start:
            sys.exit('[make_case] %s: no column %s (columns: %s)' % (tec, key, ' '.join(names)))
    if len(lines) < first:
        sys.exit('[make_case] %s: %d lines, %d expected' % (tec, len(lines), first))

    nd = digits_of(lines[2])
    rho_p = [float(lines[start['rp_11'] + c]) for c in range(nc)]
    rp = 0.5 * dp
    vol = 4.0 / 3.0 * math.pi * rp ** 3
    n_p = [r / (rho_mat * vol) for r in rho_p]
    for c in range(nc):
        lines[start['up_11'] + c] = fmt(up, nd)
        lines[start['np_11'] + c] = fmt(n_p[c], nd)
        for key in empty:
            lines[start[key] + c] = fmt(1e-25, nd)
    open(tec, 'w').write('\n'.join(lines))

    # what ICE will see: its radius from (rho_p, n_p, rho_mat) against dp/2
    rp_ice = [(0.75 * r / (n * math.pi * rho_mat)) ** (1.0 / 3.0) for r, n in zip(rho_p, n_p)]
    err = max(abs(x - rp) / rp for x in rp_ice)
    print('[make_case] %s: %d cells' % (os.path.relpath(tec, case), nc))
    print('[make_case]   rho_p %.15e .. %.15e kg/m3 (ATLAS, kept)' % (min(rho_p), max(rho_p)))
    print('[make_case]   up_11 set to %s m/s' % fmt(up, nd).strip())
    print('[make_case]   np_11 set to rho_p / (rho_mat 4/3 pi rp^3): %s .. %s 1/m3  (rho_mat %g, rp %g)'
          % (fmt(min(n_p), nd).strip(), fmt(max(n_p), nd).strip(), rho_mat, rp))
    print('[make_case]   ICE radius from (rho_p, n_p, rho_mat): worst |R_p - dp/2| / (dp/2) = %.2e' % err)
    print('[make_case]   family 2 (%s) set to %s' % (' '.join(empty), fmt(1e-25, nd).strip()))


if __name__ == '__main__':
    main()
