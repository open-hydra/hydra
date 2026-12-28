#!/usr/bin/env python3
"""rank_compare.py <run-A> <run-B> <tol> --expect FILE [--measure] [--only REGEX] [--skip REGEX]: one deck on two rank
(or thread) counts, or a run and its perturbed twin.

Compares every file of <run-A>/OUTPUT with the file of the same name in <run-B>/OUTPUT, the [MI2-report] lines of the
two run.log, the counts the coupler prints at the end of a run ([MI2-Channels] limits and shortfalls, the reaction
guard) and the section "Balances of the run". tol = 0: byte for byte; a file empty in both runs fails. tol > 0: the same text with the numbers apart;
two numbers agree when |a - b| <= tol * S, S the largest |number| of their column: in a Tecplot BLOCK zone a column is
one variable of the zone (the zone header's I, J, K and VARLOCATION give each variable's count); in any other file it
is the position of the number in its line (a row file) together with the line's leading words (a report line's label).
At tol 0 the report lines, the counts and the balances must be equal as text. One PASS/FAIL line per file and per part of
run.log; the last line gives the worst |a - b| / S and where.

--expect FILE: what the deck must give, one entry per line (# starts a comment): the names of the files of OUTPUT/
that are compared, [MI2-report] when the report lines are, [counts] when the counts are, [balances] when the balances
are. An entry missing in either
run, or a file it names that is skipped, fails; so does a file compared, or a part of run.log present, that FILE does
not name. The EXPECT line counts them. Required unless --measure.
--measure: print the worst ratio only, judge nothing (the floor of a tolerance). --only: the files of OUTPUT/ whose
path matches REGEX (re.search) and no others; --skip: leave out the files that match REGEX (default: `\\.bin$`), each
named on a SKIP line. A TAGS line names the report's labels whose numbers are not all zero in <run-A> and those whose
numbers all are (what the deck exercises). Exit 1 on any FAIL."""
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


END_COUNTS = re.compile(r'^ \[(WARNING\] MI2:|MI2\]) (\[MI2-Channels\]: |the reaction guard scaled )')
RULE = re.compile(r'^\s*=+\s*$')


def log_lines(run):
    p = os.path.join(run, 'run.log')
    return open(p, errors='replace').read().split('\n') if os.path.isfile(p) else []


def count_lines(run):
    """The coupler's counts at the end of the run."""
    return [l for l in log_lines(run) if END_COUNTS.match(l)]


def balance_lines(run):
    """The section "Balances of the run", from its title to its closing rule."""
    out, inside, rules = [], False, 0
    for l in log_lines(run):
        if inside:
            out.append(l)
            rules += 1 if RULE.match(l) else 0
            inside = rules < 2
        elif l.strip() == 'Balances of the run':
            out.append(l)
            inside, rules = True, 0
    return out


def read_expect(path):
    names = []
    for l in open(path):
        l = l.split('#', 1)[0].strip()
        if l:
            names.append(l)
    return names


def tags(lines):
    """The labels of report lines (the words before the first number) whose numbers are not all zero, and the others."""
    seen, live = [], set()
    for l in lines:
        rest = l.split('[MI2-report]', 1)[1]
        tag = re.sub(r'\s+[-+]?(?:\d|\.\d).*', '', rest).strip()
        if tag not in seen:
            seen.append(tag)
        if any(num(t) not in (None, 0.0) for t in rest[len(tag) + 1:].split()):
            live.add(tag)
    return [t for t in seen if t in live], [t for t in seen if t not in live]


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
    only = opt[opt.index('--only') + 1] if '--only' in opt else None
    skip = opt[opt.index('--skip') + 1] if '--skip' in opt else r'\.bin$'
    expect = opt[opt.index('--expect') + 1] if '--expect' in opt else None
    if set(opt) - {'--measure', '--only', '--skip', '--expect', only, skip, expect}:
        sys.exit(__doc__)
    if expect is None and not measure:
        sys.exit('rank_compare.py: --expect FILE is required (what the deck must give)\n' + __doc__)
    want = read_expect(expect) if expect else None
    keep = lambda f: (only is None or re.search(only, f)) and not re.search(skip, f)
    fa_all, fb_all = files(A), files(B)
    skipped = [f for f in sorted(set(fa_all) | set(fb_all)) if not keep(f)]
    for f in skipped:
        print('SKIP  %s: %s' % (f, 'matches --skip %s' % skip if re.search(skip, f) else 'outside --only %s' % only))
    fa, fb = [f for f in fa_all if keep(f)], [f for f in fb_all if keep(f)]
    bad, worst, where = 0, 0.0, '-'
    if not fa and not fb:
        print('FAIL  no file of OUTPUT/ to compare in either run')
        bad += 1
    for f in sorted(set(fa) | set(fb)):
        if f not in fa or f not in fb:
            print('FAIL  %s: in one run only' % f)
            bad += 1
            continue
        ba = open(os.path.join(A, 'OUTPUT', f), 'rb').read()
        bb = open(os.path.join(B, 'OUTPUT', f), 'rb').read()
        if not ba and not bb:
            print('FAIL  %s: empty in both runs' % f)
            bad += 1
            continue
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
    parts = []
    for name, get in (('[MI2-report]', report_lines), ('[counts]', count_lines), ('[balances]', balance_lines)):
        la, lb = get(A), get(B)
        if not la and not lb:
            continue
        parts.append(name)
        if not la or not lb:
            print('FAIL  run.log %s: in one run only (%d and %d lines)' % (name, len(la), len(lb)))
            bad += 1
            continue
        r = 0.0 if la == lb else ratio(la, lb)
        if r is None:
            print('FAIL  run.log %s: the lines differ apart from numbers (%d and %d lines)' % (name, len(la), len(lb)))
            bad += 1
            continue
        if r > worst:
            worst, where = r, 'run.log ' + name
        # at tol 0 the lines as text: -0.0 against 0.0, or another exponent width, differ
        ok = measure or la == lb or (tol > 0 and r <= tol)
        print('%s  run.log %s: %d lines, %s, worst |a-b|/S %.3e'
              % ('PASS' if ok else 'FAIL', name, len(la), 'equal as text' if la == lb else 'not equal as text', r))
        bad += 0 if ok else 1
        if name == '[MI2-report]':
            live, dead = tags(la)
            print('TAGS  non-zero: %s; all zero: %s' % (' '.join(live) or '-', ' '.join(dead) or '-'))
    if want is not None:
        got = (set(fa) & set(fb)) | set(parts)
        miss = [w for w in want if w not in got]
        extra = sorted((set(fa) | set(fb) | set(parts)) - set(want))
        for w in miss:
            if w in skipped:
                why = 'skipped'
            elif w.startswith('['):
                why = 'in neither run.log'
            else:
                why = 'not in OUTPUT/ of ' + ' and '.join(n for n, fs in (('A', fa_all), ('B', fb_all)) if w not in fs)
            print('FAIL  expected %s: %s' % (w, why))
        for x in extra:
            print('FAIL  %s: compared, and not in %s' % (x, expect))
        bad += len(miss) + len(extra)
        print('%s  EXPECT %d entries of %s: %d compared, %d missing, %d not expected, %d skipped'
              % ('PASS' if not miss and not extra else 'FAIL', len(want), os.path.basename(expect),
                 len(want) - len(miss), len(miss), len(extra), len(skipped)))
    print('worst %.3e in %s' % (worst, where))
    sys.exit(0 if measure or bad == 0 else 1)


if __name__ == '__main__':
    main()
