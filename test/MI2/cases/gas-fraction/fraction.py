#!/usr/bin/env python3
"""Edits for the variants of gas-fraction/check.sh, on a copy of a case.

  fraction.py ysat <dir> <T> <p>                   the mass fraction of the vapour of the case's material over its
                                                   liquid at T, in a gas of N2 at pressure p (the Psat and Mv columns of
                                                   INPUT/part-properties.dat, the molar mass of N2 of INPUT/gas-phase.txt)
  fraction.py gas <dir> <T> <species>=<Y> ...       the initial gas of INPUT/gas-ic.tec: every cell at its pressure, at
                                                   temperature T, of the mass fractions given (the others 0)
  fraction.py part-T <dir> <T>                     the drops of INPUT/part-ic.tec at temperature T
"""
import sys

RU = 8314.46261815324   # FLINT's universal gas constant [J/(kmol K)]


def molar_masses(d):
    """{species: kg/kmol} of INPUT/gas-phase.txt, in the order of the gas."""
    out = {}
    for line in open(d + '/INPUT/gas-phase.txt').read().splitlines()[1:]:
        w = line.split()
        if len(w) >= 2:
            out[w[0]] = float(w[1])
    return out


def read_block(path):
    """The header lines, the variable names and the values of each variable of a one-zone BLOCK Tecplot file."""
    lines = open(path).read().splitlines()
    head = lines[:2]
    names = head[0].split('=', 1)[1].split()
    nums = [float(x.replace('D', 'E')) for line in lines[2:] for x in line.split()]
    z = head[1]
    I, J, K = (int(z.split(c + '=')[1].split(',')[0]) for c in ('I', 'J', 'K'))
    nn, nc = I * J * K, max(I - 1, 1) * max(J - 1, 1) * max(K - 1, 1)
    sizes = [nn if k < 3 else nc for k in range(len(names))]
    vals, k0 = [], 0
    for n in sizes:
        vals.append(nums[k0:k0 + n]); k0 += n
    if k0 != len(nums):
        raise SystemExit('%s: %d values for %d expected' % (path, len(nums), k0))
    return head, names, vals


def write_block(path, head, vals):
    with open(path, 'w') as f:
        f.write('\n'.join(head) + '\n')
        for v in vals:
            f.write('\n'.join(' %.17E' % x for x in v) + '\n')


def ysat(d, T, p):
    def number(w):
        try:
            return float(w) == float(w)
        except ValueError:
            return False
    rows = [l.split() for l in open(d + '/INPUT/part-properties.dat').read().splitlines()
            if l.split() and number(l.split()[0])]
    cols = open(d + '/INPUT/part-properties.dat').read().splitlines()[1].split('=', 1)[1].replace('"', '').split(',')
    cols = [c.strip() for c in cols]
    row = [r for r in rows if float(r[0]) == T][0]
    psat, mv = float(row[cols.index('Psat')]), float(row[cols.index('Mv')])
    x = psat / p
    return x * mv / (x * mv + (1.0 - x) * molar_masses(d)['N2'])


def gas(d, T, fractions):
    W = molar_masses(d)
    species = list(W)
    head, names, vals = read_block(d + '/INPUT/gas-ic.tec')
    rho_i = [names.index('rho%d' % (k + 1)) for k in range(len(species))]
    ip = names.index('p')
    Y = [fractions.get(s, 0.0) for s in species]
    if abs(sum(Y) - 1.0) > 1e-12:
        raise SystemExit('the mass fractions sum to %r' % sum(Y))
    R = RU * sum(y / W[s] for y, s in zip(Y, species))
    for c in range(len(vals[ip])):
        rho = vals[ip][c] / (R * T)
        for k, i in enumerate(rho_i):
            vals[i][c] = Y[k] * rho
    write_block(d + '/INPUT/gas-ic.tec', head, vals)


def part_T(d, T):
    head, names, vals = read_block(d + '/INPUT/part-ic.tec')
    for i, n in enumerate(names):
        if n.startswith('Tp_'):
            vals[i] = [T] * len(vals[i])
    write_block(d + '/INPUT/part-ic.tec', head, vals)


if __name__ == '__main__':
    what, d = sys.argv[1], sys.argv[2]
    if what == 'ysat':
        print('%.17g' % ysat(d, float(sys.argv[3]), float(sys.argv[4])))
    elif what == 'gas':
        gas(d, float(sys.argv[3]), {k: float(v) for k, v in (a.split('=') for a in sys.argv[4:])})
    elif what == 'part-T':
        part_T(d, float(sys.argv[3]))
    else:
        raise SystemExit(__doc__)
