#!/usr/bin/env python3
"""Rewrite the columns of a deck's initial conditions that ATLAS ICB cannot set for this case, in every zone.

ICB writes the condensed velocity equal to the gas velocity and the number density with pi rounded to 3.14 (ATLAS
src/ICB/builder_dp.f90). A deck of this case wants the drops at [cut-ice] up of its input.ini, along x, and an exact
number density, so that ICE's particle radius is exactly [ICB-Block1] dp / 2. With [cut-ice] steam, the gas also holds
that density of H2O [kg/m3] (the donor of the channel deck); with [cut-ice] retired-np, the retired cells of
INPUT/part-cut.txt hold that many times the number of drops, of the same mass (the retired deck). Run it after every
regeneration and on every copy whose keys change:

    make_case.py <deck-dir>

It reads <deck-dir>/input.ini ([GPB-Phase2] rho, [ICB-Block1] dp, [cut-ice] up, steam and retired-np), rewrites the
up_11 and np_11 columns of <deck-dir>/INPUT/part-ic.tec and, with steam, the H2O column of
<deck-dir>/INPUT/gas-ic.tec (its position in INPUT/gas-phase.txt) in ATLAS's number format (its digits read from the
first value line); every other line is kept byte for byte. Idempotent."""
import configparser
import math
import os
import re
import sys


def fmt(v, nd):
    """ATLAS ICB's number format: ' 0.' + nd significant digits + 'E' + signed 3-digit exponent."""
    if v == 0.0:
        return ' 0.' + '0' * nd + 'E+000'
    s = '%.*E' % (nd - 1, abs(v))
    mant, ex = s.split('E')
    return ('-' if v < 0 else ' ') + '0.' + mant[0] + mant[2:] + 'E%+04d' % (int(ex) + 1)


def zones(lines):
    """The column names, and per zone the line of each column's first value and the cell count."""
    names = [t.strip('"') for t in re.findall(r'"[^"]+"|\S+', lines[0].split('=', 1)[1])]
    out, i = [], 1
    while i < len(lines) and lines[i].lstrip().startswith('ZONE'):
        I, J, K = (int(x) for x in re.search(r'I\s*=\s*(\d+).*?J\s*=\s*(\d+).*?K\s*=\s*(\d+)', lines[i]).groups())
        nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
        start, first = {}, i + 1
        for n in names:
            start[n] = first
            first += nn if n in ('x', 'y', 'z') else nc
        out.append((start, nc, I, J))
        i = first
    return names, out


def digits(path, line):
    m = re.match(r'^[ -]0\.(\d+)E[+-]\d{3}$', line)
    if not m:
        sys.exit('[make_case] %s: not an ATLAS value line: %r' % (path, line))
    return len(m.group(1))


def main():
    deck = os.path.abspath(sys.argv[1])
    cfg = configparser.ConfigParser(inline_comment_prefixes=(';',), interpolation=None, strict=False)
    cfg.optionxform = str
    cfg.read(os.path.join(deck, 'input.ini'))
    rho_mat = float(cfg['GPB-Phase2']['rho'])
    dp = float(cfg['ICB-Block1']['dp'])
    up = float(cfg['cut-ice']['up'])
    steam = cfg['cut-ice'].get('steam')
    load = float(cfg['cut-ice'].get('retired-np', '1'))
    retired = set()
    if load != 1.0:
        L = open(os.path.join(deck, 'INPUT', 'part-cut.txt')).read().split('\n')
        s = next(q for q, l in enumerate(L) if l.startswith('CELLS'))
        for l in L[s + 1:s + 1 + int(L[s].split()[1])]:
            f = [int(x) for x in l.split()[:5]]
            if f[4] == 2:
                retired.add(tuple(f[:4]))

    tec = os.path.join(deck, 'INPUT', 'part-ic.tec')
    lines = open(tec).read().split('\n')
    names, zs = zones(lines)
    for key in ('rp_11', 'up_11', 'np_11'):
        if key not in names:
            sys.exit('[make_case] %s: no column %s (columns: %s)' % (tec, key, ' '.join(names)))
    nd = digits(tec, lines[2])
    vol = 4.0 / 3.0 * math.pi * (0.5 * dp) ** 3
    n_p = []
    for b, (start, nc, I, J) in enumerate(zs, 1):
        for c in range(nc):
            n = float(lines[start['rp_11'] + c]) / (rho_mat * vol)
            if (b, c % (I - 1) + 1, c // (I - 1) % (J - 1) + 1, c // ((I - 1) * (J - 1)) + 1) in retired:
                n *= load
            lines[start['up_11'] + c] = fmt(up, nd)
            lines[start['np_11'] + c] = fmt(n, nd)
            n_p.append(n)
    open(tec, 'w').write('\n'.join(lines))
    print('[make_case] INPUT/part-ic.tec: %d zones, %d cells: up_11 %s m/s, np_11 rho_p / (rho_mat 4/3 pi (dp/2)^3) '
          '%s .. %s 1/m3' % (len(zs), sum(z[1] for z in zs), fmt(up, nd).strip(), fmt(min(n_p), nd).strip(),
                             fmt(max(n_p), nd).strip()))
    if retired:
        print('[make_case] INPUT/part-ic.tec: np_11 times %g in the %d retired cells' % (load, len(retired)))

    if steam is not None:
        species = [l.split()[0] for l in open(os.path.join(deck, 'INPUT', 'gas-phase.txt')).read().split('\n')[1:]
                   if l.strip()]
        col = 'rho%d' % (species.index('H2O') + 1)
        tec = os.path.join(deck, 'INPUT', 'gas-ic.tec')
        lines = open(tec).read().split('\n')
        names, zs = zones(lines)
        nd = digits(tec, lines[2])
        for start, nc, _, _ in zs:
            for c in range(nc):
                lines[start[col] + c] = fmt(float(steam), nd)
        open(tec, 'w').write('\n'.join(lines))
        print('[make_case] INPUT/gas-ic.tec: %s (H2O) = %s kg/m3 in every cell' % (col, fmt(float(steam), nd).strip()))


if __name__ == '__main__':
    main()
