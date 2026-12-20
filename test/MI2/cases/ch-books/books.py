#!/usr/bin/env python3
"""The claims of ch-books on the runs of its check.sh (the decks are described there).

  books.py <run-dir>

  B1  absorb, remove: the two halves move, block by block, what the one channel moves, half each
  B2  frozen: ICE, empty at the start, ends with the sum over its blocks of (generated + x1 - x2) times their time; x1
      and x2 are those of IGLOO's last sweep, and both move mass
  B3  limit-ice: ICE's alumina is that of the run without the channel; the run says that the gas limited it
  B4  limit-born, limit-two: the gas gains, species by species, what the books handed it (closed-domain balance), and
      the run says that the gas limited the channels. limit-two: b, absorbed, is a mass IGLOO holds already, so the gas
      gives it first and a only what b leaves: where b gets less than it asked, a gets nothing. This holds per
      (species, cell, iteration), not per block, whose totals mix the iterations a cell was short in with those it was
      not (the most of b short in a block after the first goes from 0.02 to 0.98 when MOSE's cfl moves by a few 1e-12;
      0.02 to 0.82 with FLINT 2.1.0): the run counts them
  B5  limit-born, limit-two: the part the gas gave of what each channel asked, over a block, lies in [0, 1] in every
      cell and step (the report's least and most), and is below 1 somewhere
"""
import os
import re
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import mi2check as m

run = sys.argv[1]
LIMITED = 'the gas could not give all that the laws asked for'


def log(name):
    return m.read_log(os.path.join(run, name, 'run.log'))


def rel(a, b):
    return abs(a - b) / abs(b)


# B1: one channel against its two halves
for what in ('absorb', 'remove'):
    one = [s['moved'] for s in m.report(log(what + '-1'))]
    two = [s['moved'] for s in m.report(log(what + '-2'))]
    pairs = [(o['a'], t['a'], t['b']) for o, t in zip(one, two) if o['a'] > 0.0]
    ok = len(one) == len(two) and len(pairs) > 0
    m.claim(ok, 'B1 %s: the same number of blocks (%d), %d of which move mass' % (what, len(one), len(pairs)))
    if ok:
        worst = max(rel(a + b, o) for o, a, b in pairs)
        m.claim(worst <= 1e-5, 'B1 %s: the halves add up to the one channel, worst rel.err %.2e' % (what, worst))
        worst = max(rel(a, b) for o, a, b in pairs)
        m.claim(worst <= 1e-12, 'B1 %s: each half moves as much, worst rel.err %.2e' % (what, worst))

# B2: what ICE holds against what the report says went in and out
moved, want, gen, steps = {}, 0.0, 0.0, 0
for line in log('frozen').split('\n'):
    f = line.split()
    if '[MI2-report] igloo-gen-rate' in line:
        gen = float(f[2])
    elif '[MI2-report] channel ' in line:
        moved[f[2]] = float(f[-1])
    elif '[MI2-report] ice-time' in line:
        want += (gen + moved['x1'] - moved['x2']) * (float(f[3]) - float(f[2]))
        steps += 1
cols, vol = m.field(os.path.join(run, 'frozen', 'OUTPUT', 'partE-field.tec'))
held = sum(r * v for r, v in zip(cols['rho_p1'], vol))
m.claim(steps == 2, 'B2 ICE steps in two blocks, both without a sweep of IGLOO (%d)' % steps)
m.claim(moved['x1'] > 0.0 and moved['x2'] > 0.0, 'B2 x1 and x2 move mass in the last block: %.3e, %.3e kg/s'
        % (moved['x1'], moved['x2']))
m.judge('B2 ICE mass', held, want, 1e-9, 'held vs generated + x1 - x2')

# B3: a gas that holds nothing of the species
a, b = [m.field(os.path.join(run, d, 'OUTPUT', 'part-field.tec'))[0]['rho_p2'] for d in ('no-channel', 'limit-ice')]
m.claim(max(rel(x, y) for x, y in zip(b, a)) <= 1e-12, 'B3 ICE holds %.6e kg/m3 of alumina, %.6e without the channel'
        % (max(b), max(a)))
m.claim(LIMITED in log('limit-ice'), 'B3 the run says that the gas limited the channel')

# B4: the gas's books when the laws ask for more than there is
for name in ('limit-born', 'limit-two'):
    txt = log(name)
    rows = [r for r in m.books(txt).get('mass', {}).values() if r is not None]
    worst = max([r[3] for r in rows] or [float('inf')])
    m.claim(len(rows) >= 2 and worst <= 1e-9, 'B4 %s: the gas gains what the books handed it, %d species, worst rel.err '
            '%.2e' % (name, len(rows), worst))
    m.claim(LIMITED in txt, 'B4 %s: the run says that the gas limited the channels' % name)
x = re.search(r'IGLOO already holds were short in (\d+) .* those took mass in (\d+) of them', log('limit-two'))
short, served = (int(x.group(1)), int(x.group(2))) if x else (0, -1)
m.claim(short > 0 and served == 0, 'B4 limit-two: b was short in %d (species, cell, iteration) in which a asked too; a '
        'took mass in %d of them' % (short, served))

# B5: the part the gas gave lies in [0, 1]
for name in ('limit-born', 'limit-two'):
    parts = [l.split()[-2:] for l in log(name).split('\n') if '[MI2-report] channel-part ' in l]
    least = min([float(p[0]) for p in parts] or [float('nan')])
    most = max([float(p[1]) for p in parts] or [float('nan')])
    m.claim(0.0 <= least < 1.0 and most <= 1.0, 'B5 %s: the part the gas gave of what the channels asked is in [0, 1], '
            '%d report lines, least %.3e, most - 1 = %.3e' % (name, len(parts), least, most - 1.0))
m.done('books')
