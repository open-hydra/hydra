#!/usr/bin/env python3
"""outputs.py <mode> ...: the deck and the claims of check.sh. A check prints one PASS or FAIL line per claim.

  walls <run>                        the parcels of the first row of cells only, toward the face y = 0, at speeds that
                                     space their arrivals about GAP of MOSE's steps apart; that face of IGLOO's phase a
                                     wall (301) instead of a symmetry plane (300)
  names <run> <tag:step,...> <fmt>   IGLOO's files in OUTPUT/: per tag a source, a wall and a snapshot file, no other
                                     tag; one exit file, untagged; the population; MOSE's field <n> beside tag -<n>;
                                     every row of a snapshot at the time of its step (fmt: text or binary)
  snapshot <run> <snap> <pop> <s>    the snapshot holds the parcels in flight of the population file, in slot order, at
                                     its time, the time of step s
  windows <run> <s>,...              the exit records at the wall (bc 301) fall in each window the steps s cut the run
                                     into: the gate that compares wall files sees the window before a restart
  mass <run> <tag:step,...>          each wall file's incident flux of A over the face's cells, times the cells' areas
                                     and the window's duration, is the mass of the exit records at the wall in that
                                     window (the run's own steps), and it is not 0
  same <run> <run> <file>...         the same bytes
  frozen <run> <tag:step,...> <s>    names (text); IGLOO frozen after step s: the snapshots of the outputs after s are
                                     the bytes of the first of them, at the time of step s; so are the wall files, the
                                     log holds one notice for each but the first; the wall window that ends at s holds
                                     an arrival
The steps are those of the run, counted over its cycles: the coupling steps of the report ([MI2-Coupling] report)."""
import glob
import os
import re
import struct
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import mi2check as m

mode, args = sys.argv[1], sys.argv[2:]
CELLS = (20, 20, 1)
DT = 3.7e-6         # about MOSE's step on igloo-exchange's gas (its README): it spaces the arrivals, no claim uses it
GAP = 15            # MOSE steps between two arrivals at the wall
NOTICE = ' [IGLOO] wall window without a step: wall'
TOL_MASS = 1e-12    # the wall's mass of a window vs the exit records' (binary: measured to 6.6e-15);
#                     a text exit file adds half a unit of each M's last printed digit
STREAM = {'snapshot': 4, 'outloc': 2}


def steps(run, log='run.log'):
    """t0 of the run's first coupling step and t1 of each, in order: the run's step s ends at t1[s - 1]."""
    st = m.report(m.read_log(os.path.join(run, log)))
    if not st:
        m.die('%s/%s: no [MI2-report] line' % (run, log))
    return st[0]['t0'], [s['t1'] for s in st]


def tag_steps(spec):
    """'-1:50,:150' -> [('-1', 50), ('', 150)]."""
    out = []
    for p in spec.split(','):
        t, s = p.rsplit(':', 1)
        out.append((t, int(s)))
    return out


def binary_head(path):
    """The header of an IGLOO binary particle file: (stream, H, R, column names)."""
    b = open(path, 'rb').read()
    if b[:8] != b'IGLOOPRT':
        m.die('%s: no IGLOOPRT header' % path)
    stream, = struct.unpack_from('<i', b, 12)
    H, R = struct.unpack_from('<qq', b, 16)
    C, = struct.unpack_from('<i', b, 32)
    names = [b[56 + 32 * i:56 + 32 * i + 16].decode().strip() for i in range(C)]
    return stream, H, R, names, b


def binary_rows(path):
    """The rows of an IGLOO binary particle file: one dict a row by its column names (integer columns as int)."""
    stream, H, R, names, b = binary_head(path)
    if (len(b) - H) % R:
        m.die('%s: not whole rows' % path)
    ints = ('group', 'parent', 'image', 'ID', 'bc', 'plane', 'dir')
    rows = []
    for o in range(H, len(b), R):
        v = struct.unpack_from('<%dd' % len(names), b, o)
        w = struct.unpack_from('<%dq' % len(names), b, o)
        rows.append({n: (w[i] if n in ints else v[i]) for i, n in enumerate(names)})
    return rows


def snapshot_rows(path):
    """The parcels of a snapshot file, text or binary: [{'group', 'X', 'Y', 'Z', 'ID', 'time', 'tok'}] in file order;
    tok: the text file's tokens (None for a binary file), whose last printed digit gives the tolerance."""
    if path.endswith('.bin'):
        return [dict(r, tok=None) for r in binary_rows(path)]
    rows, names, g = [], None, 0
    for line in open(path):
        if 'variables=' in line:
            names = [n.strip('"').replace('<sub>', '').replace('</sub>', '') for n in
                     line.split('=', 1)[1].strip().split(',')]
            continue
        z = re.match(r'\s*Zone T="Mat \S+ Group\s*(\d+)"', line)
        if z:
            g = int(z.group(1))
            continue
        f = line.split()
        if names and len(f) == len(names):
            r = {n: float(x) for n, x in zip(names, f)}
            r['ID'], r['group'], r['tok'] = int(f[names.index('ID')]), g, dict(zip(names, f))
            rows.append(r)
    if names is None:
        m.die('%s: no variables= line' % path)
    return rows


def half_unit(tok):
    """Half a unit of the last printed digit of a number token."""
    mant = re.split(r'[eE]', tok)[0]
    dec = len(mant.split('.')[1]) if '.' in mant else 0
    exp = int(re.split(r'[eE]', tok)[1]) if re.search(r'[eE]', tok) else 0
    return 0.5 * 10.0 ** (exp - dec)


#: IGLOO's population layouts: per version the bytes of a slot and what follows the slots (1: nothing; 2: the wall
#  window; 3: a slot carries its birth record too, iInj(1:4) and fInj, and the injection sites follow; 4: 64-bit IDs
#  and last IDs, and after the material count a parts word that says what follows, in this order: bit 1 the sites,
#  bit 2 the window, bit 4 the record section, the file's last 8 + 32 x (number of materials) bytes)
POP_LAYOUT = {1: (124, b''), 2: (124, b'IGLOOWIN'), 3: (144, b'IGLOOINJ'), 4: (148, None)}


def population(path):
    """The binary population file: (time, [(group, ID, x, y, z, slot time)] of the slots in flight, in slot order).
    Layout versions 1 to 4; of the sections after the slots only the magic of the first is read, and with bit 4 that
    of the record section, which must end the file."""
    b = open(path, 'rb').read()
    if b[:8] != b'IGLOOPOP':
        m.die('%s: no IGLOOPOP magic' % path)
    ver, = struct.unpack_from('<i', b, 8)
    if ver not in POP_LAYOUT:
        m.die('%s: population file layout version %d, this check reads versions %s'
              % (path, ver, ', '.join(str(v) for v in sorted(POP_LAYOUT))))
    size, after = POP_LAYOUT[ver]
    o = 12
    t, = struct.unpack_from('<d', b, o)
    o += 8
    nmat, = struct.unpack_from('<i', b, o)
    o += 4
    if ver == 4:
        parts, = struct.unpack_from('<i', b, o)
        o += 4
        if parts & ~7:
            m.die('%s: version 4, sections word %d: a bit other than 1 (sites), 2 (wall window) and 4 (records)'
                  % (path, parts))
        after = b'IGLOOINJ' if parts & 1 else b'IGLOOWIN' if parts & 2 else b'IGLOOREC' if parts & 4 else b''
    live = []
    try:
        for _ in range(nmat):
            n, = struct.unpack_from('<i', b, o)
            o += 4 + n
            ng, = struct.unpack_from('<i', b, o)
            o += 4
            for g in range(1, ng + 1):
                _, ns = struct.unpack_from('<qi' if ver == 4 else '<ii', b, o)
                o += 12 if ver == 4 else 8
                for _ in range(ns):
                    v = struct.unpack_from('<q4iq12d' if ver == 4 else '<5iq12d', b, o)
                    o += size
                    if v[6] >= 0.0:
                        live.append((g, v[0], v[11], v[12], v[13], v[6]))
    except struct.error:
        m.die('%s: version %d, the file ends inside its slots (not that layout)' % (path, ver))
    if after and b[o:o + len(after)] != after:
        m.die('%s: version %d, no %s after the slots' % (path, ver, after.decode()))
    if not after and o != len(b):
        m.die('%s: version %d, %d bytes after the slots' % (path, ver, len(b) - o))
    if ver == 4 and parts & 4:
        r = len(b) - (8 + 32 * nmat)
        if r < o or b[r:r + 8] != b'IGLOOREC' or (after == b'IGLOOREC' and r != o):
            m.die('%s: version 4, sections word %d, %d bytes after the slots: its last %d are not the record section '
                  '(IGLOOREC, then 32 bytes per material)' % (path, parts, len(b) - o, 8 + 32 * nmat))
    return t, live


def exits(run):
    """The times of the exit records at the wall (bc 301), from the run's exit file, text or binary."""
    out = os.path.join(run, 'OUTPUT')
    found = glob.glob(os.path.join(out, 'part-outloc-A.dat')) + glob.glob(os.path.join(out, 'part-outloc-A.bin'))
    if len(found) != 1:
        m.die('%s: %d exit files of material A' % (out, len(found)))
    if found[0].endswith('.bin'):
        return [r['time'] for r in binary_rows(found[0]) if r['bc'] == 301]
    t = []
    for line in open(found[0]):
        f = line.split()
        if len(f) == 12 and re.match(r'^[-+0-9.]', f[0]) and f[10] == '301':
            t.append(float(f[9]))
    return t


def exit_mass(run):
    """(time, M, half a unit of M's last printed digit: 0 in a binary file) of the exit records at the wall (bc 301)."""
    out = os.path.join(run, 'OUTPUT')
    found = glob.glob(os.path.join(out, 'part-outloc-A.dat')) + glob.glob(os.path.join(out, 'part-outloc-A.bin'))
    if len(found) != 1:
        m.die('%s: %d exit files of material A' % (out, len(found)))
    if found[0].endswith('.bin'):
        return [(r['time'], r['M'], 0.0) for r in binary_rows(found[0]) if r['bc'] == 301]
    t = []
    for line in open(found[0]):
        f = line.split()
        if len(f) == 12 and re.match(r'^[-+0-9.]', f[0]) and f[10] == '301':
            t.append((float(f[9]), float(f[6]), half_unit(f[6])))
    return t


def wall_mass_rate(path):
    """Sum over the cells of every zone of a wall file of g-A times the cell's area [kg/s] (BLOCK: nodes, cells)."""
    L = open(path).read().split('\n')
    names = L[0].split('=', 1)[1].split()
    total, i = 0.0, 1
    while i < len(L) and L[i].strip():
        z = L[i]
        I, J, K = [int(re.search(r'\b%s=(\d+)' % c, z).group(1)) for c in 'IJK']
        nn = I * J * K
        dims = [n - 1 for n in (I, J, K) if n > 1]
        nc = 1
        for n in dims:
            nc *= n
        v = [float(x) for x in L[i + 1:i + 1 + 3 * nn + (len(names) - 3) * nc]]
        X = [v[q * nn:(q + 1) * nn] for q in range(3)]
        g = v[3 * nn + (names.index('g-A') - 3) * nc:3 * nn + (names.index('g-A') - 2) * nc]
        if J != 1 or K != 2:
            m.die('%s: a wall zone of I=%d J=%d K=%d, not a face y = const (J = 1, K = 2)' % (path, I, J, K))
        for c in range(I - 1):
            area = (X[0][c + 1] - X[0][c]) * (X[2][c + I] - X[2][c])
            total += g[c] * area
        i += 1 + 3 * nn + (len(names) - 3) * nc
    return total


def names(run, spec, fmt, frozen=None):
    """The claims of mode names: the file set, MOSE's field beside each numbered set, the snapshots' times (those of a
    frozen IGLOO after step frozen: the time of that step)."""
    out = os.path.join(run, 'OUTPUT')
    want = tag_steps(spec)
    ext = '.bin' if fmt == 'binary' else '.dat'
    pat = re.compile(r'^part-(source|wall|snapshot-A|outloc-A)(-[0-9]+|-step[0-9]+)?(\.tec|\.dat|\.bin)$')
    found = {}
    for f in sorted(os.listdir(out)):
        p = pat.match(f)
        if p:
            found.setdefault(p.group(1), []).append((p.group(2) or '', p.group(3)))
    tags = sorted(t for t, _ in want)
    for kind, e in (('source', '.tec'), ('wall', '.tec'), ('snapshot-A', ext)):
        got = sorted(found.get(kind, []))
        m.claim(got == sorted((t, e) for t in tags), '%s: files %s, expected the tags %s with %s'
                % (kind, ['part-%s%s%s' % (kind, t, x) for t, x in got], tags, e))
    m.claim(found.get('outloc-A', []) == [('', ext)], 'exit records: %s, expected one untagged %s file'
            % (found.get('outloc-A', []), ext))
    m.claim(os.path.exists(os.path.join(out, 'part-population.bin')), 'the population file is written')
    for t, _ in want:
        if t.startswith('-') and t[1:].isdigit():
            m.claim(os.path.exists(os.path.join(out, 'gas-field%s.tec' % t[1:])),
                    'tag %s: MOSE\'s field gas-field%s.tec of the same output beside it' % (t, t[1:]))
    _, t1 = steps(run)
    for t, s in want:
        s = min(s, frozen) if frozen else s
        p = os.path.join(out, 'part-snapshot-A%s%s' % (t, ext))
        if not os.path.exists(p):
            continue
        rows = snapshot_rows(p)
        bad = [r['time'] for r in rows if abs(r['time'] - t1[s - 1]) >
               (half_unit(r['tok']['time']) if r['tok'] else 0.0) + 1e-12 * t1[s - 1]]
        m.claim(len(rows) > 0 and not bad, 'part-snapshot-A%s%s: %d parcels, each at the time of step %d (%.9e s)%s'
                % (t, ext, len(rows), s, t1[s - 1], ('; not: %s' % bad[:3]) if bad else ''))
    if fmt == 'binary':
        for f in sorted(glob.glob(os.path.join(out, 'part-snapshot-A*.bin')) +
                        glob.glob(os.path.join(out, 'part-outloc-A*.bin'))):
            stream, H, R, _, b = binary_head(f)
            k = 'snapshot' if 'snapshot' in os.path.basename(f) else 'outloc'
            m.claim(stream == STREAM[k] and (len(b) - H) % R == 0, '%s: stream %d (%s is %d), %d bytes of rows of %d'
                    % (os.path.basename(f), stream, k, STREAM[k], len(b) - H, R))


if mode == 'walls':
    run = args[0]
    pop = run + '/INPUT/part-population.txt'
    lines = [l.split() for l in open(pop).read().split('\n') if l.strip()]
    c = {k: i for i, k in enumerate(lines[0])}
    dy = 2.0 * min(float(x[c['y']]) for x in lines[1:])          # parcels at the cell centres, one per cell
    rows = sorted([x for x in lines[1:] if float(x[c['y']]) < dy], key=lambda x: float(x[c['x']]))
    if len(rows) != CELLS[0]:
        m.die('walls: %d parcels in the first row of %s, not %d' % (len(rows), pop, CELLS[0]))
    for i, x in enumerate(rows):
        x[c['u']], x[c['w']] = '0.0', '0.0'
        x[c['v']] = repr(-float(x[c['y']]) / ((i + 0.5) * GAP * DT))
    open(pop, 'w').write('\n'.join(' '.join(x) for x in [lines[0]] + rows) + '\n')
    bc = run + '/INPUT/part-bc.txt'
    if os.path.islink(bc):
        m.die('walls: %s is a link' % bc)
    src, n = open(bc).read().split('\n'), 0
    for k, line in enumerate(src):
        f = line.split()
        if len(f) == 6 and f[4] == '3' and f[5] == '300':
            src[k] = ' '.join('%7s' % v for v in f[:5] + ['301'])
            n += 1
    if n != CELLS[0]:
        m.die('walls: %d records of the face 3 coded 300 in %s, not %d' % (n, bc, CELLS[0]))
    open(bc, 'w').write('\n'.join(src))
    sys.exit(0)

elif mode == 'names':
    names(args[0], args[1], args[2])

elif mode == 'snapshot':
    run, snap, pop, s = args[0], os.path.join(args[0], args[1]), os.path.join(args[0], args[2]), int(args[3])
    _, t1 = steps(run)
    tp, live = population(pop)
    rows = snapshot_rows(snap)
    m.judge('population time', tp, t1[s - 1], 1e-12, 'the population\'s time vs the time of step %d' % s)
    m.claim([(r['group'], r['ID']) for r in rows] == [(g, i) for g, i, _, _, _, _ in live],
            '%s: %d parcels in the population\'s slot order (%d in flight there)'
            % (args[1], len(rows), len(live)))
    bad = []
    for r, (g, i, x, y, z, t) in zip(rows, live):
        for k, ref in (('X', x), ('Y', y), ('Z', z), ('time', t)):
            tol = (half_unit(r['tok'][k]) if r['tok'] else 0.0) + 1e-12 * abs(ref)
            if abs(r[k] - ref) > tol:
                bad.append('%s ID %d: %s %r vs %r' % (args[1], i, k, r[k], ref))
    m.claim(len(rows) > 0 and not bad, 'positions and times as the population\'s%s' % (('; ' + bad[0]) if bad else ''))

elif mode == 'windows':
    run, cuts = args[0], [int(s) for s in args[1].split(',')]
    t0, t1 = steps(run)
    ends = [t0] + [t1[s - 1] for s in cuts] + [t1[-1]]
    hits = exits(run)
    for a, b, k in zip(ends[:-1], ends[1:], range(len(ends) - 1)):
        n = sum(1 for t in hits if a < t <= b * (1.0 + 1e-12))
        m.claim(n > 0, 'window %d (%.6e, %.6e] s: %d exit records at the wall' % (k + 1, a, b, n))

elif mode == 'mass':
    run, spec = args[0], tag_steps(args[1])
    t0, t1 = steps(run)
    hits = exit_mass(run)
    a = t0
    for tag, s in spec:
        b = t1[s - 1]
        wall = wall_mass_rate(os.path.join(run, 'OUTPUT', 'part-wall%s.tec' % tag)) * (b - a)
        win = [(M, h) for t, M, h in hits if a * (1.0 + 1e-12) < t <= b * (1.0 + 1e-12)]
        ref = sum(M for M, _ in win)
        tol = TOL_MASS + (sum(h for _, h in win) / ref if ref > 0.0 else 0.0)
        m.judge('mass', wall, ref, tol, 'part-wall%s.tec: the wall\'s mass of the window (%.6e, %.6e] s vs the '
                'exit records\' there (their printed digits)' % (tag, a, b))
        m.claim(ref > 0.0, 'part-wall%s.tec: the window holds %.6e kg of impacts' % (tag, ref))
        a = b

elif mode == 'same':
    for f in args[2:]:
        x, y = [open('%s/OUTPUT/%s' % (r, f), 'rb').read() for r in args[:2]]
        m.claim(x == y and len(x) > 0, '%s: the same bytes as the run in one go (%d)' % (f, len(x)))

elif mode == 'frozen':
    run, spec, s0 = args[0], args[1], int(args[2])
    names(run, spec, 'text', s0)
    _, t1 = steps(run)
    out = os.path.join(run, 'OUTPUT')
    after = [t for t, s in tag_steps(spec) if s > s0]
    before = [s for _, s in tag_steps(spec) if s <= s0]
    for kind, ext in (('snapshot-A', '.dat'), ('wall', '.tec')):
        b = [open(os.path.join(out, 'part-%s%s%s' % (kind, t, ext)), 'rb').read() for t in after]
        m.claim(len(b) > 1 and all(x == b[0] for x in b), 'part-%s: the outputs %s after step %d hold the same bytes'
                % (kind, after, s0))
    n = m.read_log(os.path.join(run, 'run.log')).count(NOTICE)
    m.claim(n == len(after) - 1, '%d notices of a wall window without a step, expected %d' % (n, len(after) - 1))
    a = t1[max(before) - 1] if before else steps(run)[0]
    k = sum(1 for t in exits(run) if a < t <= t1[s0 - 1] * (1.0 + 1e-12))
    m.claim(k > 0, 'the window that ends at step %d holds %d exit records at the wall' % (s0, k))

else:
    m.die('unknown mode ' + mode)
m.done(mode)
