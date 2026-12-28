#!/usr/bin/env python3
"""make_blocks.py: a one-block box case of test/MI2/cases cut into n blocks along i, for the rank gates.

    make_blocks.py mesh <src-mesh.tec> <n> <dst-mesh.tec> [j]
        the single BLOCK zone of src cut into n zones Block1..Blockn of equal cell count along i (along j with j), or,
        n a comma-separated list of cell counts (48,47,48,47), into blocks of those counts; every node line is copied
        from src as it is, so the faces between the blocks match node for node (ATLAS BCB connection)
    make_blocks.py ini <src-input.ini> <n> <dst-input.ini> [T1,...,Tn] [j]
        [BCB-Block1] and [ICB-Block1] repeated for blocks 1..n (the faces [BCB-Block1] names): faces 1 and 2 (3 and 4
        with j) between blocks are connections, the first block's lower face and the last block's upper one keep their
        kind (a periodic pair on
        those faces gets blocks = 1 n; one on other faces pairs each block with itself); with T1..Tn, [ICB-Block<b>]
        T = Tb (equal pressure). Every other line is copied
    make_blocks.py ic-columns <case-dir> <src-case-dir>
        <src-case-dir>/make_case.py on every zone of <case-dir>/INPUT/part-ic.tec (ICE's velocity and number density)
    make_blocks.py population <src-population.txt> <u> <dst-population.txt> [--alternate] [--v V] [--dy F] [--dx F]
                          [--n A,K,NB] [--speed A,K,NB]
        the population with velocity u along x for every parcel (column u); the parcels lie on rows (y) and columns (x)
        evenly spaced, j the row and c the column from 0, the faces y = const of the box half a row beyond the first and
        the last row. --alternate: u on the rows of even j, -u on the others; --v V: v = V toward the nearer face
        y = const; --dy F: y moved by F dy toward that face; --dx F: x moved by F dx along the parcel's own motion (dy,
        dx the spacings: off the cells' centre lines, the lines of the nodes of gas order 2's dual cells); --n A,K,NB:
        N times 1 + A sin(K j + b), b = 1 + c // (columns / NB) the block of the column, NB blocks of equal columns
        along x; --speed A,K,NB: u times 1 + A sin(K j + b) (the same blocks). One parcel per line as in src, in its
        order; every other column copied as text
    make_blocks.py streams <population.txt> <input.ini> <mdot>
        in place: [IGLOO-BC] of input.ini made the parcels of the population as injection streams of a steady IGLOO
        (x y z up vp wp temp0 diam, one value per parcel, single spaces), stream s carrying mdot N_s / mean(N) kg/s;
        the section's other keys dropped, the section added at the end when absent
    make_blocks.py rowgas <case-dir> <A,K>
        in place, INPUT/gas-ic.tec: in cell row j (from 0) of zone b every density (a variable named rho...) divided
        by 1 + A sin(K j + b): the temperature times that factor at the same pressure (an ideal gas)
    make_blocks.py bump <file> <k> <section>:<key>
        in place: the value of key in [section] of an INI file raised to the k-th double above it (a perturbation of
        round-off size for the floor of a rank gate); every other line as it is
    make_blocks.py wave <case-dir> <a> <k> [j]
        in place, MESH/mesh.tec and every INPUT/*-ic.tec: the x of each node moved by a dx sin(k j) (dx the first
        zone's first cell width along i, j the node's index along j from 0), the same in every zone and file: the faces
        between the blocks and the outer pair stay matched node for node, and curve along j. With j: the y of each node
        moved by a dy sin(k i) (dy the first zone's first cell height along j, i the node's index along i from 0), for
        blocks cut along j. The other values as they are
    make_blocks.py disagree <case-dir> <b>:<f>[,<b>:<f>...]
        in place, INPUT/gas-bc.txt: the 101 records of face f of block b made 300 walls, their partner lines dropped:
        the gas boundary file no longer connects those faces where IGLOO's boundary file still does
    make_blocks.py tee <case-dir> <js>
        in place, a deck of blocks of equal size cut along i only (a single layer along k, the outer faces 1 and 2 a
        periodic pair, the faces 3 to 6 symmetry planes) re-cut into three on the same cells: block 1 the first half
        along i, blocks 2 and 3 the second half, rows 1 to js and js + 1 to the last: the faces 2 of block 1 and 1 of
        the periodic pair each meet two blocks (a T junction). MESH/mesh.tec and INPUT/gas-ic.tec take each value line
        of the cell or node they hold; INPUT/gas-bc.txt and part-bc.txt are written again (101 between blocks, 201
        across the periodic pair, partner cell and face on the next line, 300 elsewhere; blocks, faces 1 to 6, then the
        face's first index fastest). The ATLAS sections of input.ini are left as they are
    make_blocks.py species <case-dir> <b,...> <f>
        in place, INPUT/gas-ic.tec: in the zones of the listed blocks (from 1) the first density variable (rho...)
        set to f times the second, every other value as it is (a species of the gas present in those blocks only)

Then: test/MI2/regen_case.sh <case> <scratch> GPB BCB ICB --install (ATLAS writes INPUT/)."""
import importlib.util
import os
import re
import struct
import sys


def zone_dims(line):
    return [int(re.search(r'\b%s\s*=\s*(\d+)' % c, line).group(1)) for c in 'IJK']


def mesh(src, n, dst, axis='i'):
    L = open(src).read().split('\n')
    if sum(1 for l in L if l.lstrip().startswith('ZONE')) != 1:
        sys.exit('[make_blocks] %s: one zone expected' % src)
    I, J, K = zone_dims(L[1])
    C = I - 1 if axis == 'i' else J - 1
    if isinstance(n, int):
        if C % n:
            sys.exit('[make_blocks] %s: %d cells along %s do not split into %d blocks' % (src, C, axis, n))
        n = [C // n] * n
    if sum(n) != C or min(n) < 1:
        sys.exit('[make_blocks] %s: %d cells along %s, not %s' % (src, C, axis, '+'.join(map(str, n))))
    nn = I * J * K
    vals = [l for l in L[2:] if l.strip()]
    if len(vals) != 3 * nn:
        sys.exit('[make_blocks] %s: %d value lines, %d expected (one per line, BLOCK)' % (src, len(vals), 3 * nn))
    out, s, sizes = [L[0]], 0, []
    for b, w in enumerate(n):
        if axis == 'i':
            ri, rj = range(s, s + w + 1), range(J)
            head = re.sub(r'\bI\s*=\s*\d+', 'I=%d' % (w + 1), L[1])
        else:
            ri, rj = range(I), range(s, s + w + 1)
            head = re.sub(r'\bJ\s*=\s*\d+', 'J=%d' % (w + 1), L[1])
        s += w
        sizes.append('%dx%dx%d' % (len(ri), len(rj), K))
        out.append(re.sub(r'T\s*=\s*\S+?,', 'T = Block%d,' % (b + 1), head, 1))
        for q in range(3):
            for k in range(K):
                for j in rj:
                    for i in ri:
                        out.append(vals[q * nn + i + j * I + k * I * J])
    open(dst, 'w').write('\n'.join(out) + '\n')
    print('[make_blocks] %s: %d blocks of %s nodes' % (dst, len(n), ' '.join(sizes) if len(set(sizes)) > 1 else sizes[0]))


def sections(text):
    """[(name or None, [lines])] in file order."""
    out, name, cur = [], None, []
    for l in text.split('\n'):
        m = re.match(r'^\[([^\]]+)\]\s*$', l)
        if m:
            out.append((name, cur))
            name, cur = m.group(1), [l]
        else:
            cur.append(l)
    out.append((name, cur))
    return out


def ini(src, n, dst, temps, axis='i'):
    S = sections(open(src).read())
    names = [s for s, _ in S]
    for need in ('BCB-Block1', 'ICB-Block1'):
        if need not in names:
            sys.exit('[make_blocks] %s: no [%s]' % (src, need))
    bcb = dict(S)['BCB-Block1']
    face = {}
    for l in bcb:
        m = re.match(r'^face([1-6])\s*=\s*(\S+)', l)
        if m:
            face[int(m.group(1))] = m.group(2)
    lo, hi = (1, 2) if axis == 'i' else (3, 4)
    if lo not in face or hi not in face:
        sys.exit('[make_blocks] %s: [BCB-Block1] names no face%d or face%d' % (src, lo, hi))
    periodic = [s for s, body in S if s and any(re.match(r'^type\s*=\s*periodic\b', x) for x in body)]
    out = []
    for s, body in S:
        # the comment and blank lines that end a section belong to the next one: written once, after the copies
        k = len(body)
        while k > 1 and (not body[k - 1].strip() or body[k - 1].lstrip().startswith(';')):
            k -= 1
        core, tail = body[1:k], body[k:]
        if s == 'BCB-Block1':
            for b in range(1, n + 1):
                out.append('[BCB-Block%d]' % b)
                for f in sorted(face):
                    v = face[f]
                    if (f == hi and b < n) or (f == lo and b > 1):
                        v = 'connection'
                    out.append('face%d = %s' % (f, v))
                if b < n:
                    out.append('')
            out.extend(tail)
        elif s == 'ICB-Block1':
            for b in range(1, n + 1):
                out.append('[ICB-Block%d]' % b)
                for l in core:
                    if temps and re.match(r'^T\s*=', l):
                        l = 'T    = %s' % temps[b - 1]
                    out.append(l)
                if b < n:
                    out.append('')
            out.extend(tail)
        elif s in periodic and face.get(lo) == s and face.get(hi) == s:
            out.extend([body[0]] + core + ['blocks = 1 %d' % n] + tail)
        else:
            out.extend(body)
    open(dst, 'w').write('\n'.join(out))
    print('[make_blocks] %s: [BCB-Block1..%d], [ICB-Block1..%d]%s' % (dst, n, n, ', T ' + ','.join(temps) if temps else ''))


def ic_columns(case, src_case):
    spec = importlib.util.spec_from_file_location('mk', os.path.join(src_case, 'make_case.py'))
    mk = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mk)
    tec = os.path.join(case, 'INPUT', 'part-ic.tec')
    L = open(tec).read().split('\n')
    heads = [i for i, l in enumerate(L) if l.lstrip().startswith('ZONE')]
    tmp = os.path.join(case, 'INPUT', '.part-ic.zone.tec')
    pieces = [L[0]]
    for z, h in enumerate(heads):
        end = heads[z + 1] if z + 1 < len(heads) else len(L)
        body = L[h:end]
        while body and not body[-1].strip():
            body.pop()
        open(tmp, 'w').write('\n'.join([L[0]] + body))
        saved = sys.argv
        sys.argv = ['make_case.py', case]
        try:
            os.replace(tec, tec + '.all')
            os.replace(tmp, tec)
            mk.main()
            os.replace(tec, tmp)
        finally:
            os.replace(tec + '.all', tec)
            sys.argv = saved
        pieces.extend(open(tmp).read().split('\n')[1:])
    os.remove(tmp)
    open(tec, 'w').write('\n'.join(pieces) + '\n')
    print('[make_blocks] %s: %d zones rewritten by %s' % (tec, len(heads), os.path.join(src_case, 'make_case.py')))


def population(src, u, dst, opt):
    import math
    L = open(src).read().split('\n')
    head = L[0].split()
    if any(k not in head for k in ('x', 'y', 'u', 'v', 'N')):
        sys.exit('[make_blocks] %s: columns x, y, u, v, N expected in %s' % (src, L[0]))
    cx, cy, cu, cv, cn = [head.index(k) for k in ('x', 'y', 'u', 'v', 'N')]
    rows = [l.split() for l in L[1:] if l.strip()]
    lines = {}
    for name, col in (('rows', cy), ('columns', cx)):
        v = sorted({float(t[col]) for t in rows})
        d = v[1] - v[0] if len(v) > 1 else 0.0
        if len(v) < 2 or any(abs((b - a) - d) > 1e-9 * d for a, b in zip(v, v[1:])):
            sys.exit('[make_blocks] %s: the %s of parcels are not evenly spaced' % (src, name))
        lines[name] = (v, d)
    (ys, dy), (xs, dx) = lines['rows'], lines['columns']
    if len(rows) != len(ys) * len(xs):
        sys.exit('[make_blocks] %s: %d parcels, not one per row and column (%d x %d)' % (src, len(rows), len(ys), len(xs)))
    mid = 0.5 * (ys[0] + ys[-1])
    if opt['n'] is not None and len(xs) % int(opt['n'][2]):
        sys.exit('[make_blocks] %s: %d columns do not split into %d blocks' % (src, len(xs), int(opt['n'][2])))
    out = [L[0]]
    for t in rows:
        x, y = float(t[cx]), float(t[cy])
        j = min(range(len(ys)), key=lambda q: abs(ys[q] - y))
        c = min(range(len(xs)), key=lambda q: abs(xs[q] - x))
        s = -1.0 if opt['alternate'] and j % 2 else 1.0
        w = 1.0 if y > mid else -1.0
        if abs(y - mid) <= 1e-9 * dy and (opt['dy'] or opt['v']):
            sys.exit('[make_blocks] %s: a row at the box\'s middle has no nearer face' % src)
        t[cu] = repr(s * float(u))
        if opt['v']:
            t[cv] = repr(w * opt['v'])
        if opt['dy']:
            t[cy] = repr(y + w * opt['dy'] * dy)
        if opt['dx']:
            t[cx] = repr(x + s * opt['dx'] * dx)
        if opt['n'] is not None:
            A, K, nb = opt['n']
            b = 1 + c // (len(xs) // int(nb))
            t[cn] = repr(float(t[cn]) * (1.0 + A * math.sin(K * j + b)))
        if opt['speed'] is not None:
            A, K, nb = opt['speed']
            if len(xs) % int(nb):
                sys.exit('[make_blocks] %s: %d columns do not split into %d blocks' % (src, len(xs), int(nb)))
            b = 1 + c // (len(xs) // int(nb))
            t[cu] = repr(float(t[cu]) * (1.0 + A * math.sin(K * j + b)))
        out.append(' '.join(t))
    open(dst, 'w').write('\n'.join(out) + '\n')
    print('[make_blocks] %s: %d parcels (%d rows, %d columns), u = %s%s%s%s, y %+g dy toward the nearer face, x %+g dx '
          'along the motion, N %s' % (dst, len(out) - 1, len(ys), len(xs), u, ' alternate' if opt['alternate'] else '',
                                      ' times 1 + %g sin(%g j + b), %d blocks' % tuple(opt['speed'])
                                      if opt['speed'] is not None else '',
                                      ', v = %g toward the nearer face' % opt['v'] if opt['v'] else '', opt['dy'],
                                      opt['dx'], 'times 1 + %g sin(%g j + b), %d blocks' % tuple(opt['n'])
                                      if opt['n'] is not None else 'as src'))


def population_options(a):
    opt, k = {'alternate': False, 'v': 0.0, 'dy': 0.0, 'dx': 0.0, 'n': None, 'speed': None}, 0
    while k < len(a):
        if a[k] == '--alternate':
            opt['alternate'] = True
            k += 1
        elif a[k] in ('--v', '--dy', '--dx') and k + 1 < len(a):
            opt[a[k][2:]] = float(a[k + 1])
            k += 2
        elif a[k] in ('--n', '--speed') and k + 1 < len(a) and len(a[k + 1].split(',')) == 3:
            opt[a[k][2:]] = [float(x) for x in a[k + 1].split(',')]
            k += 2
        else:
            sys.exit('[make_blocks] population: option %s not understood\n%s' % (a[k], __doc__))
    return opt


def up(x, k):
    """The k-th double above x (x > 0)."""
    return struct.unpack('<d', struct.pack('<q', struct.unpack('<q', struct.pack('<d', x))[0] + k))[0]


def bump(path, k, where):
    sec, key = where.split(':', 1)
    L = open(path).read().split('\n')
    cur, hit = None, 0
    for i, l in enumerate(L):
        m = re.match(r'^\[([^\]]+)\]', l)
        if m:
            cur = m.group(1)
            continue
        m = re.match(r'^(%s\s*=\s*)(\S+)(.*)$' % re.escape(key), l)
        if cur == sec and m:
            x = float(m.group(2))
            if not x > 0:
                sys.exit('[make_blocks] %s: [%s] %s = %s is not > 0' % (path, sec, key, m.group(2)))
            L[i] = m.group(1) + repr(up(x, k)) + m.group(3)
            hit += 1
    if hit != 1:
        sys.exit('[make_blocks] %s: [%s] %s found %d times, 1 expected' % (path, sec, key, hit))
    open(path, 'w').write('\n'.join(L))
    print('[make_blocks] %s: [%s] %s raised by %d ulp' % (path, sec, key, k))


def wave(case, a, k, axis='i'):
    import glob
    import math
    files = [os.path.join(case, 'MESH', 'mesh.tec')] + sorted(glob.glob(os.path.join(case, 'INPUT', '*-ic.tec')))
    dx = None
    for path in files:
        L = open(path).read().split('\n')
        heads = [i for i, l in enumerate(L) if l.lstrip().startswith('ZONE')]
        if not heads:
            sys.exit('[make_blocks] %s: no zone' % path)
        moved = 0
        for z, h in enumerate(heads):
            I, J, K = zone_dims(L[h])
            end = heads[z + 1] if z + 1 < len(heads) else len(L)
            at = [i for i in range(h + 1, end) if L[i].strip() and not re.match(r'\s*[A-Za-z]', L[i])]
            if len(at) < 3 * I * J * K or any(len(L[i].split()) != 1 for i in at[:I * J * K]):
                sys.exit('[make_blocks] %s zone %d: not one value per line for its nodes' % (path, z + 1))
            nn = I * J * K
            q0 = nn if axis == 'j' else 0
            if axis == 'j' and (len(at) < 3 * nn or any(len(L[i].split()) != 1 for i in at[nn:2 * nn])):
                sys.exit('[make_blocks] %s zone %d: not one value per line for its nodes' % (path, z + 1))
            x = [float(L[i].replace('D', 'E')) for i in at[q0:q0 + nn]]
            if dx is None:
                dx = x[I] - x[0] if axis == 'j' else x[1] - x[0]
                if not dx > 0:
                    sys.exit('[make_blocks] %s: the first cell width along %s is not > 0' % (path, axis))
            for n in range(nn):
                q = n % I if axis == 'j' else (n // I) % J
                L[at[q0 + n]] = ' %.17E' % (x[n] + a * dx * math.sin(k * q))
                moved += 1
        open(path, 'w').write('\n'.join(L))
        print('[make_blocks] %s: %d nodes moved along %s by %g d%s sin(%g %s), d%s = %.6e' % (
            path, moved, 'y' if axis == 'j' else 'x', a, 'y' if axis == 'j' else 'x', k, 'i' if axis == 'j' else 'j',
            'y' if axis == 'j' else 'x', dx))


def disagree(case, faces):
    p = os.path.join(case, 'INPUT', 'gas-bc.txt')
    want = {tuple(x.split(':')) for x in faces.split(',')}
    src, out, k, n = open(p).read().split('\n'), [], 0, 0
    while k < len(src):
        f = src[k].split()
        if len(f) == 6 and all(x.lstrip('-').isdigit() for x in f) and f[5] == '101' and (f[0], f[4]) in want:
            if k + 1 >= len(src) or len(src[k + 1].split()) != 9:
                sys.exit('[make_blocks] %s:%d: a 101 record without its partner line' % (p, k + 1))
            out.append(''.join('%8s' % x for x in f[:5] + ['300']))
            k, n = k + 2, n + 1
            continue
        out.append(src[k])
        k += 1
    if n == 0:
        sys.exit('[make_blocks] %s: no 101 record on the faces %s' % (p, faces))
    open(p, 'w').write('\n'.join(out))
    print('[make_blocks] %s: %d records 101 -> 300 on the faces %s' % (p, n, faces))


def tee(case, js):
    def zones(path):
        L = open(path).read().split('\n')
        heads = [i for i, l in enumerate(L) if l.lstrip().startswith('ZONE')]
        out = []
        for z, h in enumerate(heads):
            end = heads[z + 1] if z + 1 < len(heads) else len(L)
            at = [L[i] for i in range(h + 1, end) if L[i].strip()]
            out.append((L[h], zone_dims(L[h]), at))
        return L[:heads[0]], out

    def parent(path, nvar):
        pre, zs = zones(path)
        nb = len(zs)
        I, J, K = zs[0][1]
        if K != 2 or any(z[1] != [I, J, K] for z in zs):
            sys.exit('[make_blocks] %s: equal zones, one layer of cells along k, expected' % path)
        ci, cj = I - 1, J - 1
        NI = nb * ci
        node = [[[None] * 2 for _ in range(J)] for _ in range(NI + 1)]   # node[i][j][k] = 3 value lines
        cell = [[None] * cj for _ in range(NI)]                         # cell[i][j] = nvar value lines
        nn, nc = I * J * K, ci * cj
        for b, (h, _, at) in enumerate(zs):
            if len(at) != 3 * nn + nvar * nc:
                sys.exit('[make_blocks] %s zone %d: %d value lines, %d expected' % (path, b + 1, len(at), 3 * nn + nvar * nc))
            for k in range(2):
                for j in range(J):
                    for i in range(I):
                        n = i + I * (j + J * k)
                        node[b * ci + i][j][k] = [at[a * nn + n] for a in range(3)]
            for j in range(cj):
                for i in range(ci):
                    c = i + ci * j
                    cell[b * ci + i][j] = [at[3 * nn + v * nc + c] for v in range(nvar)]
        return pre, zs[0][0], NI, cj, node, cell

    NB = None
    for path, nvar in ((os.path.join(case, 'MESH', 'mesh.tec'), 0), (os.path.join(case, 'INPUT', 'gas-ic.tec'), None)):
        if nvar is None:
            m = re.search(r'\[4-(\d+)\]=CELLCENTERED', open(path).read())
            nvar = int(m.group(1)) - 3 if m else sys.exit('[make_blocks] %s: no cell-centred range' % path)
        pre, head, NI, NJ, node, cell = parent(path, nvar)
        if NI % 2 or not 1 <= js < NJ:
            sys.exit('[make_blocks] %s: %d cells along i (even needed), %d rows (js in 1..%d)' % (path, NI, NJ, NJ - 1))
        h = NI // 2
        NB = [(0, h, 0, NJ), (h, NI, 0, js), (h, NI, js, NJ)]       # cell ranges [i0, i1) x [j0, j1)
        out = list(pre)
        for b, (i0, i1, j0, j1) in enumerate(NB):
            I, J = i1 - i0 + 1, j1 - j0 + 1
            hd = re.sub(r'\bI\s*=\s*\d+', 'I=%d' % I, re.sub(r'\bJ\s*=\s*\d+', 'J=%d' % J, head))
            hd = re.sub(r'(T\s*=\s*)(Block|B)\d+', lambda mm: mm.group(1) + mm.group(2) + str(b + 1), hd)
            out.append(hd)
            for a in range(3):
                for k in range(2):
                    for j in range(j0, j1 + 1):
                        for i in range(i0, i1 + 1):
                            out.append(node[i][j][k][a])
            for v in range(nvar):
                for j in range(j0, j1):
                    for i in range(i0, i1):
                        out.append(cell[i][j][v])
        open(path, 'w').write('\n'.join(out) + '\n')
        print('[make_blocks] %s: %d blocks, %s' % (path, len(NB), ', '.join('%dx%d' % (r[1] - r[0], r[3] - r[2]) for r in NB)))

    def owner(i, j):
        for b, (i0, i1, j0, j1) in enumerate(NB):
            if i0 <= i < i1 and j0 <= j < j1:
                return b, i - i0, j - j0
        sys.exit('[make_blocks] cell %d %d in no block' % (i, j))

    NI, NJ = NB[1][1], NB[0][3]
    rec = []
    for b, (i0, i1, j0, j1) in enumerate(NB):
        ni, nj = i1 - i0, j1 - j0
        for f in range(1, 7):
            cells = ([(a, c) for c in range(1) for a in range(nj)] if f in (1, 2) else
                     [(a, c) for c in range(1) for a in range(ni)] if f in (3, 4) else
                     [(a, c) for c in range(nj) for a in range(ni)])
            for a, c in cells:
                if f in (1, 2):
                    li, lj = (0 if f == 1 else ni - 1), a
                elif f in (3, 4):
                    li, lj = a, (0 if f == 3 else nj - 1)
                else:
                    li, lj = a, c
                head = ''.join('%8d' % x for x in (b + 1, li + 1, lj + 1, 1, f))
                gi, gj = i0 + li, j0 + lj
                if f in (1, 2):
                    ni_ = gi - 1 if f == 1 else gi + 1
                    code = 201 if not 0 <= ni_ < NI else 101
                    q, pi, pj = owner(ni_ % NI, gj)
                elif f in (3, 4) and 0 <= (gj - 1 if f == 3 else gj + 1) < NJ:
                    code = 101
                    q, pi, pj = owner(gi, gj - 1 if f == 3 else gj + 1)
                else:
                    rec.append(head + '%8d' % 300)
                    continue
                rec.append(head + '%8d' % code)
                rec.append(''.join('%8d' % x for x in (q + 1, pi + 1, pj + 1, 1, {1: 2, 2: 1, 3: 4, 4: 3}[f], 1, 0, 0, 1)))
    for name in ('gas-bc.txt', 'part-bc.txt'):
        open(os.path.join(case, 'INPUT', name), 'w').write('\n'.join(rec) + '\n')
    print('[make_blocks] %s: INPUT/gas-bc.txt and part-bc.txt, %d lines' % (case, len(rec)))


def streams(src, ini, mdot):
    L = [l.split() for l in open(src).read().split('\n') if l.strip()]
    head, rows = L[0], L[1:]
    need = ('x', 'y', 'z', 'u', 'v', 'w', 'T', 'd', 'N')
    if any(k not in head for k in need) or not rows:
        sys.exit('[make_blocks] %s: columns %s and at least one parcel expected' % (src, ' '.join(need)))
    col = {k: [r[head.index(k)] for r in rows] for k in need}
    n = [float(x) for x in col['N']]
    mean = sum(n) / len(n)
    keys = [('x', 'x'), ('y', 'y'), ('z', 'z'), ('up', 'u'), ('vp', 'v'), ('wp', 'w'), ('temp0', 'T'), ('diam', 'd')]
    sec = ['[IGLOO-BC]'] + ['%-5s = %s' % (k, ' '.join(repr(float(x)) for x in col[c])) for k, c in keys]
    sec.append('mdot  = %s' % ' '.join(repr(float(mdot) * x / mean) for x in n))
    out, skip, done = [], False, False
    for l in open(ini).read().split('\n'):
        m = re.match(r'^\[([^\]]+)\]', l)
        if m:
            skip = m.group(1) == 'IGLOO-BC'
            if skip:
                out += sec
                done = True
                continue
        if not skip:
            out.append(l)
    if not done:
        out += [''] + sec
    open(ini, 'w').write('\n'.join(out).rstrip('\n') + '\n')
    print('[make_blocks] %s: [IGLOO-BC] %d streams from %s, mdot %g kg/s times N / mean(N)' % (ini, len(rows), src,
                                                                                              float(mdot)))


def rowgas(case, A, K):
    import math
    p = os.path.join(case, 'INPUT', 'gas-ic.tec')
    L = open(p).read().split('\n')
    names = re.sub(r'^\s*VARIABLES\s*=\s*', '', L[0]).replace('"', '').replace(',', ' ').split()
    rho = [q for q, v in enumerate(names) if v.lower().startswith('rho')]
    if not rho or not L[0].lstrip().upper().startswith('VARIABLES'):
        sys.exit('[make_blocks] %s: no density variable (rho...) in %s' % (p, L[0]))
    zones = [i for i, l in enumerate(L) if l.lstrip().startswith('ZONE')]
    nodal = 3
    for b, z in enumerate(zones, 1):
        I, J, Kz = zone_dims(L[z])
        if 'CELLCENTERED' not in L[z]:
            sys.exit('[make_blocks] %s: zone %d is not cell-centred past the coordinates' % (p, b))
        nn, nc = I * J * Kz, (I - 1) * (J - 1) * max(Kz - 1, 1)
        at = [i for i in range(z + 1, zones[b] if b < len(zones) else len(L)) if L[i].strip()]
        if len(at) != nodal * nn + (len(names) - nodal) * nc:
            sys.exit('[make_blocks] %s: zone %d holds %d value lines, %d expected' % (
                p, b, len(at), nodal * nn + (len(names) - nodal) * nc))
        for q in rho:
            q0 = nodal * nn + (q - nodal) * nc
            for c in range(nc):
                j = (c // (I - 1)) % (J - 1)
                i = at[q0 + c]
                L[i] = ' %.17E' % (float(L[i]) / (1.0 + A * math.sin(K * j + b)))
    open(p, 'w').write('\n'.join(L))
    print('[make_blocks] %s: %d zones, the densities %s of row j of zone b divided by 1 + %g sin(%g j + b)' % (
        p, len(zones), ' '.join(names[q] for q in rho), A, K))


def species(case, blocks, f):
    p = os.path.join(case, 'INPUT', 'gas-ic.tec')
    L = open(p).read().split('\n')
    names = re.sub(r'^\s*VARIABLES\s*=\s*', '', L[0]).replace('"', '').replace(',', ' ').split()
    rho = [q for q, v in enumerate(names) if v.lower().startswith('rho')]
    if len(rho) < 2 or not L[0].lstrip().upper().startswith('VARIABLES'):
        sys.exit('[make_blocks] %s: fewer than two density variables (rho...) in %s' % (p, L[0]))
    zones = [i for i, l in enumerate(L) if l.lstrip().startswith('ZONE')]
    if not blocks or max(blocks) > len(zones) or min(blocks) < 1:
        sys.exit('[make_blocks] %s: blocks %s, the file holds %d zones' % (p, blocks, len(zones)))
    nodal = 3
    for b, z in enumerate(zones, 1):
        I, J, Kz = zone_dims(L[z])
        if 'CELLCENTERED' not in L[z]:
            sys.exit('[make_blocks] %s: zone %d is not cell-centred past the coordinates' % (p, b))
        nn, nc = I * J * Kz, (I - 1) * (J - 1) * max(Kz - 1, 1)
        at = [i for i in range(z + 1, zones[b] if b < len(zones) else len(L)) if L[i].strip()]
        if len(at) != nodal * nn + (len(names) - nodal) * nc:
            sys.exit('[make_blocks] %s: zone %d holds %d value lines, %d expected' % (
                p, b, len(at), nodal * nn + (len(names) - nodal) * nc))
        if b not in blocks:
            continue
        q1, q2 = nodal * nn + (rho[0] - nodal) * nc, nodal * nn + (rho[1] - nodal) * nc
        for c in range(nc):
            L[at[q1 + c]] = ' %.17E' % (f * float(L[at[q2 + c]]))
    open(p, 'w').write('\n'.join(L))
    print('[make_blocks] %s: %s = %g %s in the zones of blocks %s of %d' % (
        p, names[rho[0]], f, names[rho[1]], ','.join(str(b) for b in sorted(blocks)), len(zones)))


def main():
    a = sys.argv[1:]
    axis = 'j' if a[-1:] == ['j'] and len(a) > 4 else 'i'
    a = a[:-1] if axis == 'j' else a
    if a[:1] == ['mesh'] and len(a) == 4 and re.match(r'^\d+(,\d+)*$', a[2]):
        mesh(a[1], int(a[2]) if ',' not in a[2] else [int(x) for x in a[2].split(',')], a[3], axis)
    elif a[:1] == ['ini'] and len(a) in (4, 5):
        temps = a[4].split(',') if len(a) == 5 else []
        if temps and len(temps) != int(a[2]):
            sys.exit('[make_blocks] %d temperatures for %s blocks' % (len(temps), a[2]))
        ini(a[1], int(a[2]), a[3], temps, axis)
    elif a[:1] == ['ic-columns'] and len(a) == 3:
        ic_columns(os.path.abspath(a[1]), os.path.abspath(a[2]))
    elif a[:1] == ['population'] and len(a) >= 4:
        population(a[1], a[2], a[3], population_options(a[4:]))
    elif a[:1] == ['bump'] and len(a) == 4 and ':' in a[3]:
        bump(a[1], int(a[2]), a[3])
    elif a[:1] == ['wave'] and len(a) == 4:
        wave(a[1], float(a[2]), float(a[3]), axis)
    elif a[:1] == ['disagree'] and len(a) == 3 and re.match(r'^\d+:\d+(,\d+:\d+)*$', a[2]):
        disagree(a[1], a[2])
    elif a[:1] == ['tee'] and len(a) == 3 and a[2].isdigit():
        tee(a[1], int(a[2]))
    elif a[:1] == ['streams'] and len(a) == 4:
        streams(a[1], a[2], a[3])
    elif a[:1] == ['species'] and len(a) == 4 and re.match(r'^\d+(,\d+)*$', a[2]):
        species(a[1], {int(x) for x in a[2].split(',')}, float(a[3]))
    elif a[:1] == ['rowgas'] and len(a) == 3 and len(a[2].split(',')) == 2:
        rowgas(a[1], *[float(x) for x in a[2].split(',')])
    else:
        sys.exit(__doc__)


if __name__ == '__main__':
    main()
