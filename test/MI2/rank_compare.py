#!/usr/bin/env python3
"""rank_compare.py <run-A> <run-B> <tol> [--measure] [--only REGEX] [--skip REGEX] [--no-report]: one deck on two rank
(or thread) counts, or a run and its perturbed twin.

Compares every file of <run-A>/OUTPUT with the file of the same name in <run-B>/OUTPUT, and the [MI2-report] lines of
the two run.log. tol = 0: byte for byte. tol > 0: the same text with the numbers apart; two numbers agree when
|a - b| <= tol * S, S the largest |number| of their column: in a Tecplot BLOCK zone a column is one variable of the
zone (the zone header's I, J, K and VARLOCATION give each variable's count); in any other file it is the position of
the number in its line (a row file) together with the line's leading words (a report line's label). One PASS/FAIL line
per file; the last line gives the worst |a - b| / S and where. --measure: print the worst ratio only, judge nothing
(the floor of a tolerance). --only: the files of OUTPUT/ whose path matches REGEX (re.search) and no others; --skip:
leave out the files that match REGEX (default: `\\.bin$`; IGLOO's particle files are compared by IGLOO's own tool, the
check scripts pass their names here); --no-report: the [MI2-report] lines not compared. Exit 1 when a file is missing
on one side or differs beyond tol."""
import os
import re
import sys

NUM = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?$')


def num(t):
    return float(t.replace('D', 'E').replace('d', 'e')) if NUM.match(t) else None


def block_columns(lines):
    """For a Tecplot file with DATAPACKING=BLOCK zones: the column key of every token, in order, or None."""
    text = '\n'.join(lines)
    if 'DATAPACKING=BLOCK' not in text.replace(' ', '').upper():
        return None
    m = re.search(r'VARIABLES\s*=\s*(.*?)(?=\n\s*ZONE)', text, re.S | re.I)
    if not m:
        return None
    nvar = len(re.findall(r'"[^"]*"|[^\s,"]+', m.group(1)))
    keys, zone, need, k = [], 0, [], 0
    for line in lines:
        u = line.strip().upper()
        if u.startswith('ZONE'):
            zone += 1
            d = {c: int(v) for c, v in re.findall(r'\b([IJK])\s*=\s*(\d+)', line, re.I)}
            nn = d.get('I', 1) * d.get('J', 1) * d.get('K', 1)
            nc = max(d.get('I', 1) - 1, 1) * max(d.get('J', 1) - 1, 1) * max(d.get('K', 1) - 1, 1)
            cc = set()
            for a, b in re.findall(r'\[(\d+)(?:-(\d+))?\]\s*=\s*CELLCENTERED', line, re.I):
                cc.update(range(int(a), int(b or a) + 1))
            need = [(v, nc if v in cc else nn) for v in range(1, nvar + 1)]
            k = 0
            keys.append(None)                      # the header line itself
            continue
        if not need or u.startswith(('VARIABLES', 'TITLE', 'DATASETAUXDATA', 'AUXDATA', '#')):
            keys.append(None)
            continue
        row = []
        for t in line.split():
            if num(t) is None:
                row.append(None)
                continue
            while need and k >= need[0][1]:
                need.pop(0)
                k = 0
            row.append((zone, need[0][0]) if need else None)
            k += 1
        keys.append(row)
    return keys


def column_keys(lines):
    """The column key of every token of every line (None for a word)."""
    bc = block_columns(lines)
    out = []
    for i, line in enumerate(lines):
        if bc is not None:
            out.append(bc[i] if isinstance(bc[i], list) else [None] * len(line.split()))
            continue
        toks = line.split()
        lead = ' '.join(t for t in toks if num(t) is None)
        out.append([None if num(t) is None else (lead, j) for j, t in enumerate(toks)])
    return out


def ratio(la, lb):
    """None when the texts differ apart from numbers; else the worst |a - b| / S over the columns."""
    if len(la) != len(lb):
        return None
    ka = column_keys(la)
    S = {}
    pairs = []
    for x, y, keys in zip(la, lb, ka):
        ta, tb = x.split(), y.split()
        if len(ta) != len(tb):
            return None
        for a, b, key in zip(ta, tb, keys):
            va, vb = num(a), num(b)
            if va is None or vb is None or key is None:
                if a != b:
                    return None
                continue
            S[key] = max(S.get(key, 0.0), abs(va), abs(vb))
            if va != vb:
                pairs.append((key, abs(va - vb)))
    worst = 0.0
    for key, d in pairs:
        worst = max(worst, d / S[key] if S[key] > 0 else float('inf'))
    return worst


def report_lines(run):
    p = os.path.join(run, 'run.log')
    if not os.path.isfile(p):
        return []
    return [l for l in open(p, errors='replace').read().split('\n') if '[MI2-report]' in l]


def files(run):
    root = os.path.join(run, 'OUTPUT')
    out = []
    for d, _, fs in os.walk(root):
        out.extend(os.path.relpath(os.path.join(d, f), root) for f in fs)
    return sorted(out)


def main():
    a = sys.argv[1:]
    if len(a) < 3:
        sys.exit(__doc__)
    A, B, tol, opt = a[0], a[1], float(a[2]), a[3:]
    measure = '--measure' in opt
    report = '--no-report' not in opt
    only = opt[opt.index('--only') + 1] if '--only' in opt else None
    skip = opt[opt.index('--skip') + 1] if '--skip' in opt else r'\.bin$'
    if set(opt) - {'--measure', '--no-report', '--only', '--skip', only, skip}:
        sys.exit(__doc__)
    keep = lambda f: (only is None or re.search(only, f)) and not re.search(skip, f)
    fa, fb = [f for f in files(A) if keep(f)], [f for f in files(B) if keep(f)]
    if only and not fa and not fb:
        print('FAIL  --only %s: no file of OUTPUT/ matches' % only)
        sys.exit(1)
    bad, worst, where = 0, 0.0, '-'
    for f in sorted(set(fa) | set(fb)):
        if f not in fa or f not in fb:
            print('FAIL  %s: in one run only' % f)
            bad += 1
            continue
        ba = open(os.path.join(A, 'OUTPUT', f), 'rb').read()
        bb = open(os.path.join(B, 'OUTPUT', f), 'rb').read()
        if ba == bb:
            print('PASS  %s: identical' % f)
            continue
        try:
            r = ratio(ba.decode().split('\n'), bb.decode().split('\n'))
        except UnicodeDecodeError:
            r = None
        if r is None:
            print('FAIL  %s: differs apart from numbers (or not text)' % f)
            bad += 1
            continue
        if r > worst:
            worst, where = r, f
        ok = measure or (tol > 0 and r <= tol)
        print('%s  %s: worst |a-b|/S %.3e (tol %.1e)' % ('PASS' if ok else 'FAIL', f, r, tol))
        bad += 0 if ok else 1
    ra, rb = (report_lines(A), report_lines(B)) if report else ([], [])
    if report:
        r = 0.0 if ra == rb else ratio(ra, rb)
        if r is None:
            print('FAIL  run.log: the [MI2-report] lines differ apart from numbers (%d and %d lines)' % (len(ra), len(rb)))
            bad += 1
        else:
            if r > worst:
                worst, where = r, 'run.log [MI2-report]'
            ok = measure or r == 0.0 or (tol > 0 and r <= tol)
            print('%s  run.log: %d [MI2-report] lines, worst |a-b|/S %.3e' % ('PASS' if ok else 'FAIL', len(ra), r))
            bad += 0 if ok else 1
    print('worst %.3e in %s' % (worst, where))
    sys.exit(0 if measure or bad == 0 else 1)


if __name__ == '__main__':
    main()
