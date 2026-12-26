#!/usr/bin/env python3
"""make_blocks.py: a one-block box case of test/MI2/cases cut into n blocks along i, for the rank gates.

    make_blocks.py mesh <src-mesh.tec> <n> <dst-mesh.tec> [j]
        the single BLOCK zone of src cut into n zones Block1..Blockn of equal cell count along i (along j with j);
        every node line is copied from src as it is, so the faces between the blocks match node for node (ATLAS BCB
        connection)
    make_blocks.py ini <src-input.ini> <n> <dst-input.ini> [T1,...,Tn] [j]
        [BCB-Block1] and [ICB-Block1] repeated for blocks 1..n: faces 1 and 2 (3 and 4 with j) between blocks are
        connections, the first block's lower face and the last block's upper one keep their kind (a periodic pair on
        those faces gets blocks = 1 n; one on other faces pairs each block with itself); with T1..Tn, [ICB-Block<b>]
        T = Tb (equal pressure). Every other line is copied
    make_blocks.py ic-columns <case-dir> <src-case-dir>
        <src-case-dir>/make_case.py on every zone of <case-dir>/INPUT/part-ic.tec (ICE's velocity and number density)
    make_blocks.py population <src-population.txt> <u> <dst-population.txt> [f]
        the population with velocity u along x for every parcel (column u); with f, each parcel's y moved by f dy toward
        the nearer face y = const of the box (dy the spacing of the parcels' rows, the faces half a row beyond the first
        and the last row): off the rows' centre lines, the dual-node lines of gas order 2; every other column copied as
        text
    make_blocks.py bump <file> <k> <section>:<key>
        in place: the value of key in [section] of an INI file raised to the k-th double above it (a perturbation of
        round-off size for the floor of a rank gate); every other line as it is
    make_blocks.py wave <case-dir> <a> <k>
        in place, MESH/mesh.tec and every INPUT/*-ic.tec: the x of each node moved by a dx sin(k j) (dx the first
        zone's first cell width along i, j the node's index along j from 0), the same in every zone and file: the faces
        between the blocks and the outer pair stay matched node for node, and curve along j. The other values as they are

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
    if C % n:
        sys.exit('[make_blocks] %s: %d cells along %s do not split into %d blocks' % (src, C, axis, n))
    nn = I * J * K
    vals = [l for l in L[2:] if l.strip()]
    if len(vals) != 3 * nn:
        sys.exit('[make_blocks] %s: %d value lines, %d expected (one per line, BLOCK)' % (src, len(vals), 3 * nn))
    w = C // n
    out = [L[0]]
    for b in range(n):
        if axis == 'i':
            ri, rj = range(b * w, b * w + w + 1), range(J)
            head = re.sub(r'\bI\s*=\s*\d+', 'I=%d' % (w + 1), L[1])
        else:
            ri, rj = range(I), range(b * w, b * w + w + 1)
            head = re.sub(r'\bJ\s*=\s*\d+', 'J=%d' % (w + 1), L[1])
        out.append(re.sub(r'T\s*=\s*\S+?,', 'T = Block%d,' % (b + 1), head, 1))
        for q in range(3):
            for k in range(K):
                for j in rj:
                    for i in ri:
                        out.append(vals[q * nn + i + j * I + k * I * J])
    open(dst, 'w').write('\n'.join(out) + '\n')
    print('[make_blocks] %s: %d blocks of %dx%dx%d nodes' % (dst, n, len(ri), len(rj), K))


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
    periodic = [s for s, body in S if s and any(re.match(r'^type\s*=\s*periodic\b', x) for x in body)]
    lo, hi = (1, 2) if axis == 'i' else (3, 4)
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
                for f in range(1, 7):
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


def population(src, u, dst, f=None):
    L = open(src).read().split('\n')
    head = L[0].split()
    if 'u' not in head or 'y' not in head:
        sys.exit('[make_blocks] %s: no column u or y in %s' % (src, L[0]))
    c, cy = head.index('u'), head.index('y')
    rows = [l.split() for l in L[1:] if l.strip()]
    ys = sorted({float(t[cy]) for t in rows})
    dy = ys[1] - ys[0] if len(ys) > 1 else 0.0
    if f is not None and (len(ys) < 2 or any(abs((b - a) - dy) > 1e-9 * dy for a, b in zip(ys, ys[1:]))):
        sys.exit('[make_blocks] %s: the rows of parcels are not evenly spaced along y' % src)
    mid = 0.5 * (ys[0] + ys[-1])
    out = [L[0]]
    for t in rows:
        t[c] = u
        if f is not None:
            y = float(t[cy])
            if abs(y - mid) <= 1e-9 * dy:
                sys.exit('[make_blocks] %s: a row at the box\'s middle has no nearer face' % src)
            t[cy] = repr(y + (f if y > mid else -f) * dy)
        out.append(' '.join(t))
    open(dst, 'w').write('\n'.join(out) + '\n')
    print('[make_blocks] %s: %d parcels, u = %s%s' % (dst, len(out) - 1, u, '' if f is None else
          ', y moved by %s dy (dy = %.6e) toward the nearer face' % (f, dy)))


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


def wave(case, a, k):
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
            x = [float(L[i].replace('D', 'E')) for i in at[:I * J * K]]
            if dx is None:
                dx = x[1] - x[0]
                if not dx > 0:
                    sys.exit('[make_blocks] %s: the first cell width along i is not > 0' % path)
            for n in range(I * J * K):
                j = (n // I) % J
                L[at[n]] = ' %.17E' % (x[n] + a * dx * math.sin(k * j))
                moved += 1
        open(path, 'w').write('\n'.join(L))
        print('[make_blocks] %s: %d nodes moved along x by %g dx sin(%g j), dx = %.6e' % (path, moved, a, k, dx))


def main():
    a = sys.argv[1:]
    axis = 'j' if a[-1:] == ['j'] and len(a) > 4 else 'i'
    a = a[:-1] if axis == 'j' else a
    if a[:1] == ['mesh'] and len(a) == 4:
        mesh(a[1], int(a[2]), a[3], axis)
    elif a[:1] == ['ini'] and len(a) in (4, 5):
        temps = a[4].split(',') if len(a) == 5 else []
        if temps and len(temps) != int(a[2]):
            sys.exit('[make_blocks] %d temperatures for %s blocks' % (len(temps), a[2]))
        ini(a[1], int(a[2]), a[3], temps, axis)
    elif a[:1] == ['ic-columns'] and len(a) == 3:
        ic_columns(os.path.abspath(a[1]), os.path.abspath(a[2]))
    elif a[:1] == ['population'] and len(a) in (4, 5):
        population(a[1], a[2], a[3], float(a[4]) if len(a) == 5 else None)
    elif a[:1] == ['bump'] and len(a) == 4 and ':' in a[3]:
        bump(a[1], int(a[2]), a[3])
    elif a[:1] == ['wave'] and len(a) == 4:
        wave(a[1], float(a[2]), float(a[3]))
    else:
        sys.exit(__doc__)


if __name__ == '__main__':
    main()
