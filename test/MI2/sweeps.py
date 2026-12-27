#!/usr/bin/env python3
"""sweeps.py tags|depth <run> | faces <field.tec> | store <a> <b>: a steady IGLOO's sweeps in a hydra-MI2 run, from its
run.log and OUTPUT/, the cells beside the faces between blocks of a field, and two relaxation stores.

  tags  : one line per sweep that wrote its files, in order: `<ordinal> <tag>` (the line ` [IGLOO] this sweep writes its
          files, tag "<tag>"`; `-` for the untagged last sweep), its ordinal the coupling step that ran it (the count of
          ` [MI2-report] cycle ` lines before it: a step's line comes first; [MI2-Coupling] report = true);
  depth : DEPTH line=<K> segments=<K>: K, the most hand-overs of one parcel, from the last hand-over line
          (` [IGLOO] block mode: parcels handed over <h> (...), the most of one parcel <K>`; `-` when the line does not
          give it) and from the trajectory files of the last sweep (OUTPUT/*-trajectories-*.dat, untagged: the largest
          `segment <s>` of a zone title, 0 without one; a piece without rows writes no zone, so a lower bound);
  faces : FACES <b>|<c>:<n>,<m> ...: for each face between consecutive zones b and c of a Tecplot BLOCK field (blocks cut
          along x, the last zone's face 2 against the first zone's face 1: the periodic pair), n the cells of zone b's
          last column and m those of zone c's first column with a value other than 0 in some cell-centred variable;
  store : STORE worst=<w> values=<n> blocks=<n_1>,...,<n_B>: two of MI2's under-relaxation stores
          (OUTPUT/<gas>igloo-relaxation.bin: 'MI2RELX1', the MOSE iteration, blocks and variables, three cell counts
          per block, one logical per variable, each held variable's values block by block, 'MI2RELXE'), of one layout
          (exit 1 otherwise): w the largest difference of a value over the largest magnitude of its variable in <a>,
          n_b the values of block b other than 0 in <a>.
"""
import os
import re
import sys

mode, run = sys.argv[1:3]
if mode == 'store':
    import struct

    def store(f):
        raw = open(f, 'rb').read()
        if raw[:8] != b'MI2RELX1' or raw[-8:] != b'MI2RELXE':
            sys.exit('sweeps.py store: %s is not a whole store' % f)
        nb, nv = struct.unpack('<2i', raw[12:20])
        dims = struct.unpack('<%di' % (3 * nb), raw[20:20 + 12 * nb])
        o = 20 + 12 * nb
        has = struct.unpack('<%di' % nv, raw[o:o + 4 * nv])
        o += 4 * nv
        cells = [dims[3 * b] * dims[3 * b + 1] * dims[3 * b + 2] for b in range(nb)]
        vals = {}
        for v in range(nv):
            if not has[v]:
                continue
            for b in range(nb):
                vals[(v, b)] = struct.unpack('<%dd' % cells[b], raw[o:o + 8 * cells[b]])
                o += 8 * cells[b]
        if o != len(raw) - 8:
            sys.exit('sweeps.py store: %s: %d bytes, the layout gives %d' % (f, len(raw), o + 8))
        return (nb, nv, dims, has), vals
    (ha, va), (hb, vb) = store(run), store(sys.argv[3])
    if ha != hb:
        sys.exit('sweeps.py store: the two stores differ in layout (blocks, variables, cells, variables held)')
    worst = 0.0
    for v in set(k[0] for k in va):
        s = max(max(abs(x) for x in va[(v, b)]) for b in range(ha[0])) or 1e-300
        for b in range(ha[0]):
            worst = max(worst, max(abs(x - y) for x, y in zip(va[(v, b)], vb[(v, b)])) / s)
    print('STORE worst=%.3e values=%d blocks=%s' % (worst, sum(len(x) for x in va.values()),
          ','.join(str(sum(1 for v in set(k[0] for k in va) for x in va[(v, b)] if x != 0.0)) for b in range(ha[0]))))
    sys.exit(0)
if mode == 'faces':
    L = open(run).read().split('\n')
    names = re.sub(r'^\s*VARIABLES\s*=\s*', '', L[0]).replace('"', '').replace(',', ' ').split()
    heads = [i for i, ln in enumerate(L) if ln.lstrip().startswith('ZONE')] + [len(L)]
    cols = []
    for z in range(len(heads) - 1):
        I, J, K = [int(re.search(r'\b%s\s*=\s*(\d+)' % c, L[heads[z]]).group(1)) for c in 'IJK']
        v = [float(x) for ln in L[heads[z] + 1:heads[z + 1]] if ln.strip() and not re.match(r'\s*[A-Za-z]', ln)
             for x in ln.split()]
        nn, nc = I * J * K, (I - 1) * (J - 1) * max(K - 1, 1)
        if len(v) != 3 * nn + (len(names) - 3) * nc:
            sys.exit('sweeps.py faces: %s zone %d: %d values, %d expected' % (run, z + 1, len(v),
                                                                             3 * nn + (len(names) - 3) * nc))
        live = [any(v[3 * nn + q * nc + c] != 0.0 for q in range(len(names) - 3)) for c in range(nc)]
        rows = (J - 1) * max(K - 1, 1)
        cols.append((sum(live[r * (I - 1)] for r in range(rows)), sum(live[r * (I - 1) + I - 2] for r in range(rows))))
    print('FACES ' + ' '.join('%d|%d:%d,%d' % (b + 1, (b + 1) % len(cols) + 1, cols[b][1], cols[(b + 1) % len(cols)][0])
                              for b in range(len(cols))))
    sys.exit(0)
log = open(os.path.join(run, 'run.log'), errors='replace').read().split('\n')
if mode == 'tags':
    n = 0
    for ln in log:
        if ln.startswith(' [MI2-report] cycle '):
            n += 1
        m = re.match(r'^ \[IGLOO\] this sweep writes its files, tag "([^"]*)"', ln)
        if m:
            print('%d %s' % (n, m.group(1) or '-'))
elif mode == 'depth':
    line = '-'
    for ln in log:
        m = re.match(r'^ \[IGLOO\] block mode: parcels handed over \d+ .*, the most of one parcel (\d+)', ln)
        if m:
            line = m.group(1)
    seg = 0
    for f in os.listdir(os.path.join(run, 'OUTPUT')):
        if re.match(r'^.*-trajectories-[A-Za-z0-9]+\.dat$', f):
            for ln in open(os.path.join(run, 'OUTPUT', f)):
                m = re.search(r'\bsegment (\d+)', ln) if ln.lstrip().startswith('ZONE') else None
                if m:
                    seg = max(seg, int(m.group(1)))
    print('DEPTH line=%s segments=%d' % (line, seg))
else:
    sys.exit(__doc__)
