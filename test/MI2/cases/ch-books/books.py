#!/usr/bin/env python3
"""The claims of ch-books on the runs of its check.sh (the decks are described there).

  books.py <run-dir>

  B1  absorb, remove: the two halves move, block by block, what the one channel moves, half each
  B2  frozen: ICE, empty at the start, ends with the sum over its blocks of (generated + x1 - x2) times their time; x1
      and x2 are those of IGLOO's last sweep, and both move mass
  B3  limit-ice: ICE's alumina is that of the run without the channel; the run says that the gas limited it
  B4  limit-born, limit-two: the gas gains, species by species, what the books handed it (closed-domain balance), and
      the run says that the gas limited the channels. limit-two: the absorbed mass, which IGLOO holds already, comes
      first: after the first blocks, less than 1/4 of it is short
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
    rows = re.search(r'closed-domain mass balance.*?\n.*?\n((?:\s+\d+\s+.*\n)+)', txt).group(1).split('\n')
    rows = [r.split() for r in rows if len(r.split()) == 4]
    worst = max(float(r[3]) for r in rows)
    m.claim(len(rows) >= 2 and worst <= 1e-9, 'B4 %s: the gas gains what the books handed it, %d species, worst rel.err '
            '%.2e' % (name, len(rows), worst))
    m.claim(LIMITED in txt, 'B4 %s: the run says that the gas limited the channels' % name)
blocks, short = [], {}
for line in log('limit-two').split('\n'):
    f = line.split()
    if '[MI2-report] cycle' in line:
        blocks.append([0.0, 0.0])
    elif '[MI2-report] channel b ' in line:
        blocks[-1][0] = float(f[-1])
    elif '[MI2-report] channel-short b ' in line:
        blocks[-1][1] = float(f[-1])
late = [x for x in blocks if x[0] > 0.0][1:]
m.claim(len(late) > 0 and all(s < 0.25 * (g + s) for g, s in late), 'B4 limit-two: of what IGLOO absorbed, the gas '
        'cannot give %s' % ', '.join('%.1e' % (s / (g + s)) for g, s in late))

m.done('books')
