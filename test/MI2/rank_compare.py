#!/usr/bin/env python3
"""rank_compare.py <run-A> <run-B> <tol> --expect FILE [--floor RUN,... --roundoff LIST --leg NAME [--resolved R]]
[--rule leg|column] [--measure] [--only REGEX] [--skip REGEX] [--steps-from S]: one deck on two rank (or thread)
counts, or a run and its perturbed twin.

Compares every file of <run-A>/OUTPUT with the file of the same name in <run-B>/OUTPUT, the [MI2-report] lines of the
two run.log, the counts the coupler prints at the end of a run ([MI2-Channels] limits and shortfalls, the reaction
guard) and the section "Balances of the run". tol = 0: byte for byte; a file empty in both runs fails. tol > 0: the same
text with the numbers apart, a column's numbers compared as below; the numbers inside the words of a line that holds
no other number (a Tecplot ZONE line's SOLUTIONTIME=..., an AUXDATA value in quotes) count as numbers, each a column of
its own, and so does a
number whose exponent of three digits Fortran prints without its letter (0.1234567-100). A column is one
variable of a Tecplot BLOCK zone (the zone header's I, J, K and VARLOCATION give each variable's count); in any other
file it is the position of the number in its line (a row file) together with the line's leading words (a report line's
label). Two numbers that differ by d count as differing by e = d - u, u one unit of the last printed digit of the two
tokens (a value printed with 10 digits flips its last one at a round-off change), u = 0 for integers.
At tol 0 the report lines, the counts and the balances must be equal as text. One PASS/FAIL line per file and per part of
run.log; the last line gives the worst ratio and where.

Without --floor (tol > 0): e <= tol * S, S the largest |number| of the column over both runs. A NaN or an infinity on
either side fails, in every mode, identical files and equal lines included, but an infinity printed alike on both sides
in a column of INF_OK (the report's largest relaxation time of ICE, infinite where ICE has no drag).
--floor RUN,...: <run-A> against each RUN (the one-rank run against its twins, the step that binds raised by a few ulps,
at least three) gives the round-off floor of the outputs: per column D, its largest e over the runs, and S. A column
whose D exceeds ROUNDOFF = 1e-3 of S in any run holds round-off (the y momentum of a flow along x; a balance's closure
on an isothermal box: a change of the step at 1e-16 moves it by its whole size, where a resolved value moves by 1e-15 to
1e-10); one whose D is at most RESOLVED = 1e-8 of S is resolved (--resolved R sets it, R below ROUNDOFF: a steady
IGLOO's adaptive steps, whose accept or reject a change of a few ulps can flip, move its fields by more); one in
between is neither and fails, unless the leg's list (--roundoff) names it: it then holds round-off. F_p is the largest
D / S of the resolved columns of part p: the solver prefix of an OUTPUT/ file's name (gas, partE, partL, part), or
run.log for the report, the counts and the balances; so a leg whose IGLOO moves at 1e-6 in a twin bounds MOSE's
columns by MOSE's own floor (a gas density raised by 1.5e-7 in one block of a kept run passed at 0.015 of one F for all
parts and fails at 1.40 of the gas part's). The PARTS line prints each F_p; the spread rule below reads the column
of the largest F only, and each other part's F column prints its spread (SPREAD, not judged: a small largest draw
there makes that part's bound tighter). A part whose twins move no resolved column has F_p = 0: its resolved
columns must then be equal on ranks, as IGLOO's grid files of sweeps on a frozen gas are (each cell's value from the
parcels of its own block; no sum over ranks lands in them); the sums over ranks sit in run.log, whose part keeps F > 0
where the twins move it. Then, against <run-B>, with K = tol, the
bound of a value is (--rule):
  leg (the default): K D in a round-off column, K F_p S in a resolved one of part p;
  column: K max(D, ULPS ulp(S)), ULPS = 4, in every column.
The leg rule is the default because the column rule fails on correct code: the mass of IGLOO's parcels in flight
(igloo-parcels, positions 2 and 7) does not move under a change of the step (no parcel changes mass, none leaves the
periodic box of mpi-igloo: D = 0), while on ranks IGLOO sums it per rank, then over the ranks, an association the rank
count sets (61 ulp of its scale on 2 ranks; 1.5 times the column bound, 7e-4 of the leg bound, three twins). Each file's line gives
its worst ratio of e to the bound of the rule (1 = at the bound), the column of it, the worst under the other rule, how
many values pass only through the last printed digit, and its round-off columns. The DRAWS line gives, over the columns
whose floor sets their bound, the largest ratio of the largest to the smallest e over the floor runs. The ratio guards a
bound taken from a lucky small draw. A ratio that stays above 10 as floor runs are added, the largest e unchanged, comes
from one run that barely moves the column; the bound, taken from the largest e, is then the stable maximum: three
closures of the balances on mpi-injection's inlet deck (on one, of scale 1.26, one floor run moves it by 1.1e-16,
another by 0.17; six runs give the largest e of three; the runs on ranks move these columns by 0 to 0.03 of the bound).
--roundoff LIST --leg NAME (required with --floor): the closed list of the columns that may hold round-off in leg NAME
(read_roundoff gives the format; the case's roundoff.txt). A round-off column the list does not name fails, and so does
a column whose floor sets its bound with that ratio above 10 (or a floor run that leaves it unmoved) where the list does
not allow a spread: each needs its line and its reason. A named column that a floor run moves beyond RESOLVED is bounded
by tol times its largest floor move, however large: a floor run that moved mpi-births gen's gas x velocity by 5e-4 of
its scale would let a run on ranks move it by 5e-3 (a reason for few lines, and twins run as the tests run). A line
`resolved R` instead gives one resolved column its own bound: a floor run may move it by up to R of its scale (above
--resolved or not), its bound is tol times its own floor difference at any move, it does not enter F, and it fails above
R (mpi-births, leg steady: three columns of material 1's Eulerian field, its parcels per volume, bulk density and y
velocity, which the twins move by up to 1.799e-6, 1.191e-6 and 9.769e-7 of their scale at the leg's ODE tolerance 1e-14,
against 1e-6 for every other column). A LIST line counts the columns named and found.
--measure: judge nothing, print the floor of the pair <run-A>, <run-B> instead: F over the resolved columns (the worst
line) and a ROUNDOFF line with the count of round-off columns.

--expect FILE: what the deck must give, one entry per line (# starts a comment): the names of the files of OUTPUT/
that are compared, [MI2-report] when the report lines are, [counts] when the counts are, [balances] when the balances
are. An entry missing in either
run, or a file it names that is skipped, fails; so does a file compared, or a part of run.log present, that FILE does
not name. The EXPECT line counts them. Required unless --measure.
--only: the files of OUTPUT/ whose path matches REGEX (re.search) and no others; --skip: leave out the files that match
REGEX (default: `\\.bin$`), each named on a SKIP line. --steps-from S: the [MI2-report] lines from the S-th
coupling step of the run on (the S-th line ` [MI2-report] cycle <c> step <s> ...` of each run.log), the earlier ones
left out on both sides (a steady IGLOO on ranks lags its first sweeps: a STEPS line counts what is left out). A TAGS line names the report's labels whose numbers are not all
zero in <run-A> and those whose numbers all are (what the deck exercises). Exit 1 on any FAIL."""
import fnmatch
import math
import os
import re
import sys

NUM = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?$')
#: Fortran's E format drops the letter of an exponent of three digits (0.1234567-100)
NUM3 = re.compile(r'([-+]?(?:\d+\.?\d*|\.\d+))([-+]\d{3})$')
#: what Fortran prints for a NaN or an infinity
NONFINITE = re.compile(r'[-+]?(?:nan|inf|infinity)$', re.I)


def num(t):
    if NONFINITE.match(t):
        return float(t)
    if NUM.match(t):
        return float(t.replace('D', 'E').replace('d', 'e'))
    m = NUM3.match(t)
    return float(m.group(1) + 'E' + m.group(2)) if m else None


def block_columns(lines):
    """For a Tecplot file with DATAPACKING=BLOCK zones: the column key of every token, in order, or None."""
    text = '\n'.join(lines)
    if 'DATAPACKING=BLOCK' not in text.replace(' ', '').upper():
        return None
    m = re.search(r'VARIABLES\s*=\s*(.*?)(?=\n\s*ZONE)', text, re.S | re.I)
    if not m:
        return None
    vnames = [v.strip('"') for v in re.findall(r'"[^"]*"|[^\s,"]+', m.group(1))]
    nvar = len(vnames)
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
            row.append((zone, vnames[need[0][0] - 1]) if need else None)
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


HEADER = re.compile(r'[\s=,()"]+')
#: a column the floor runs move by more than ROUNDOFF of its scale holds round-off; by RESOLVED or less, a resolved
#  value; in between, neither: refused
ROUNDOFF = 1e-3
RESOLVED = 1e-8
#: the column rule's least bound: ULPS units in the last place of the column's scale
ULPS = 4
#: the rule of --floor unless --rule names the other
RULE_DEFAULT = 'leg'
INF = float('inf')


def colname(key):
    """A column's name in a leg's list: a Tecplot variable's name (every zone), a header number's line and place, a
    row file's or a log line's leading words and the number's place (#j: the j-th token of the line, from 0)."""
    if key[0] == 'header':
        return 'header %d #%d' % (key[1] + 1, key[2])
    if isinstance(key[0], int):
        return key[1]
    return ('%s #%d' % key).strip()


def read_roundoff(path, leg):
    """The columns that may hold round-off in leg `leg`: {(part, column): (spread allowed, own bound or None)}. A line
    of the list is <legs> | <part> | <column> | <mode> | <reason>: legs a comma-separated list or *, part an OUTPUT/ file
    (a shell pattern with * and ? names every file it matches) or a part of run.log ([MI2-report], [balances], [counts];
    injection.py: report, population or a record file), column as colname gives it; mode `-`, `spread` (the largest
    over the smallest floor difference may exceed 10 there) or `resolved R[ spread]`: a resolved column a floor run
    moves by more than the leg's --resolved, at most R of its scale (RESOLVED < R < ROUNDOFF), its bound tol times its
    own floor difference and F left to the other resolved columns; the reason, one line, is required. Lines starting
    with # are comments."""
    out = {}
    for n, line in enumerate(open(path), 1):
        if not line.strip() or line.lstrip().startswith('#'):
            continue
        f = [x.strip() for x in line.rstrip('\n').split('|')]
        m = re.match(r'^resolved\s+(\S+)(\s+spread)?$', f[3]) if len(f) == 5 else None
        own = None
        if m:
            try:
                own = float(m.group(1))
            except ValueError:
                own = -1.0
        if len(f) != 5 or not f[0] or not f[1] or not f[2] or not f[4] or \
                (f[3] not in ('spread', '-') and not (own is not None and 0.0 < own < ROUNDOFF)):
            sys.exit('%s:%d: <legs> | <part> | <column> | spread, - or resolved R[ spread] (0 < R < %g) | <reason> '
                     'expected' % (path, n, ROUNDOFF))
        if leg in [x.strip() for x in f[0].split(',')] or f[0] == '*':
            out[(f[1], f[2])] = (f[3] == 'spread' or bool(m and m.group(2)), own)
    return out


def listed_get(listed, part, col):
    """(named, spread allowed, own bound or None) of a column in the list read_roundoff gives: its part the file's name,
    or a pattern that matches it."""
    for (p, c), (s, own) in listed.items():
        if c == col and (p == part or fnmatch.fnmatchcase(part, p)):
            return True, s, own
    return False, False, None


def ulp(x):
    """The spacing of the doubles at |x| (0 at 0)."""
    return 2.0 ** (math.frexp(abs(x))[1] - 53) if x else 0.0


def unit(t):
    """One unit of the last printed digit of a number token (0 for an integer)."""
    t = t.replace('D', 'E').replace('d', 'e')
    if NUM3.match(t) and not NUM.match(t):
        t = NUM3.sub(r'\1E\2', t)
    m = re.match(r'[-+]?\d*(?:\.(\d*))?(?:[Ee]([-+]?\d+))?$', t)
    if m.group(1) is None and m.group(2) is None:
        return 0.0
    return 10.0 ** (int(m.group(2) or 0) - len(m.group(1) or ''))


# the columns where an infinity printed alike on both sides passes: the report's largest relaxation time of ICE, infinite
# where ICE has no drag (its least is then the largest double)
INF_OK = {'[MI2-report] ice-to-gas #7'}


def stats(la, lb):
    """None when the texts differ apart from numbers; else ({key: [S, e, pairs]}, nonfinite): per column the largest
    |number| over both texts, the largest difference beyond the last printed digit, (d, u) of each value that differs;
    nonfinite the place of every NaN, and of every infinity but one printed alike on both sides in a column of
    INF_OK."""
    if len(la) != len(lb):
        return None
    ka = column_keys(la)
    st, nonfinite = {}, []
    for i, (x, y, keys) in enumerate(zip(la, lb, ka)):
        ta, tb = x.split(), y.split()
        if len(ta) != len(tb):
            return None
        if x != y and all(k is None for k in keys):
            ta, tb = HEADER.split(x.strip()), HEADER.split(y.strip())
            if len(ta) != len(tb):
                return None
            keys = [('header', i, j) for j in range(len(ta))]
        for a, b, key in zip(ta, tb, keys):
            va, vb = num(a), num(b)
            if va is None or vb is None or key is None:
                if a != b:
                    return None
                continue
            if not (math.isfinite(va) and math.isfinite(vb)):
                if not (a == b and math.isinf(va) and colname(key) in INF_OK):
                    nonfinite.append('line %d: %s, %s' % (i + 1, a, b))
                continue
            s = st.setdefault(key, [0.0, 0.0, []])
            s[0] = max(s[0], abs(va), abs(vb))
            if va != vb:
                d, u = abs(va - vb), max(unit(a), unit(b))
                s[1] = max(s[1], d - u)
                s[2].append((d, u))
    return st, nonfinite


def ratio(la, lb):
    """None when the texts differ apart from numbers; else the worst e / S over the columns (infinite with a NaN)."""
    r = stats(la, lb)
    if r is None:
        return None
    if r[1]:
        return INF
    worst = 0.0
    for S, e, _ in r[0].values():
        if e > 0:
            worst = max(worst, e / S if S > 0 else INF)
    return worst


def floor_of(draws):
    """The floor of a run against its twins, draws one list per twin of (name, lines of the run, lines of the twin):
    ({(name, key): (S, D, dmin)}, problems): per column the largest scale and the largest and the smallest e over the
    twins (0 where a twin leaves the column unchanged); problems as text (a text that differs, a NaN)."""
    S, E, bad = {}, [], []
    for k, pairs in enumerate(draws):
        e = {}
        for name, la, lb in pairs:
            if la is None or lb is None:
                bad.append('%s: not text (floor run %d)' % (name, k + 1))
                continue
            r = stats(la, lb)
            if r is None:
                bad.append('%s differs apart from numbers (floor run %d)' % (name, k + 1))
                continue
            if r[1]:
                bad.append('%s: %d NaN or infinite values (floor run %d; %s)' % (name, len(r[1]), k + 1, r[1][0]))
            for key, (s, x, _) in r[0].items():
                S[(name, key)] = max(S.get((name, key), 0.0), s)
                e[(name, key)] = max(x, 0.0)
        E.append(e)
    fl = {c: (S[c], max(e.get(c, 0.0) for e in E), min(e.get(c, 0.0) for e in E)) for c in S}
    return fl, bad


def part_of(name):
    """The part a column's floor is taken over: the solver prefix of an OUTPUT/ file's name (gas, partE, partL, part:
    the letters before its first '-'), run.log for the report, the counts and the balances."""
    if name.startswith('['):
        return 'run.log'
    m = re.match(r'^([A-Za-z]+)', name)
    return m.group(1) if m else name


def classify(fl, own=frozenset()):
    """(F, where, {column: 'resolved' | 'roundoff' | 'ambiguous' | 'own'}, {part: (F_p, where_p)}): F the largest D/S of
    the resolved columns, F_p that of the resolved columns of part p (part_of); a column of own (its own bound in the
    leg's list) is 'own' at any move and enters neither."""
    F, where, cls, Fp = 0.0, None, {}, {}
    for c, (S, D, _) in sorted(fl.items(), key=str):
        r = D / S if S > 0 else 0.0
        cls[c] = 'own' if c in own else 'roundoff' if r > ROUNDOFF else 'ambiguous' if r > RESOLVED else 'resolved'
        if cls[c] == 'resolved':
            if r > F:
                F, where = r, c
            p = part_of(c[0])
            if p not in Fp or r > Fp[p][0]:
                Fp[p] = (r, c)
    return F, where, cls, Fp


def bounds(c, S, K, Fp, fl, cls):
    """The bounds of a column of scale S: (column rule, leg rule). Column: K max(D, ULPS ulp(S)), D its largest floor
    difference; leg: K D in a round-off column, K F_p S in a resolved one, F_p the floor of its part (part_of)."""
    D = fl.get(c, (0.0, 0.0, 0.0))[1]
    return K * max(D, ULPS * ulp(S)), (K * D if cls.get(c) in ('roundoff', 'own') else
                                       K * Fp.get(part_of(c[0]), (0.0, None))[0] * S)


def draw_spread(fl, cls, where, rule):
    """Over the columns whose floor difference sets their bound under the rule (leg: the column of the largest F,
    where, and the round-off columns; column: those whose D exceeds ULPS ulp of their scale), the largest over the smallest difference over the
    floor runs: (worst finite spread, where, the count above 10, the count a floor run leaves unmoved, the count, the
    columns above 10 or left unmoved by a floor run with their spread)."""
    if rule == 'leg':
        cols = [c for c, v in cls.items() if v in ('roundoff', 'own')] + [w for w in where if w is not None]
    else:
        cols = [c for c, (S, D, _) in fl.items() if D > ULPS * ulp(S) and cls.get(c) != 'ambiguous']
    worst, at, n10, n0, wide = 0.0, None, 0, 0, []
    for c in cols:
        S, D, dmin = fl[c]
        if dmin <= 0:
            n0 += 1
            wide.append((c, INF))
            continue
        if D / dmin > 10.0:
            n10 += 1
            wide.append((c, D / dmin))
        if D / dmin > worst:
            worst, at = D / dmin, c
    return worst, at, n10, n0, len(cols), wide


def judge(name, la, lb, K, Fp, fl, cls, rule):
    """Under a floor: None when the texts differ; else (worst e over the bound of the rule, its column, worst under the
    other rule, the values that pass by the last printed digit alone, round-off columns of the file, non-finite places)."""
    r = stats(la, lb)
    if r is None:
        return None
    st, nonfinite = r
    worst, at, digit = {'column': 0.0, 'leg': 0.0}, '-', 0
    for key, (S, e, pairs) in st.items():
        b = dict(zip(('column', 'leg'), bounds((name, key), S, K, Fp, fl, cls)))
        for d, u in pairs:
            for rl in worst:
                x = 0.0 if d - u <= 0 else (d - u) / b[rl] if b[rl] > 0 else INF
                if x > worst[rl]:
                    worst[rl] = x
                    at = key if rl == rule else at
            if d > b[rule] >= d - u:
                digit += 1
    other = 'leg' if rule == 'column' else 'column'
    nr = sum(1 for (f, _), v in cls.items() if f == name and v == 'roundoff')
    return worst[rule], at, worst[other], digit, nr, nonfinite


def own_lines(name, la, lb, K, fl, cls, listed, Fp):
    """For each column of name the list gives its own bound: OWNCOL <name> <column>: the twins' largest move, the
    distance of the pair and the bound, each over the column's scale in the pair: tol times the twins' move (such a
    column takes its own bound at any move; above the list's R the floor fails, class 'over'). Identical files
    (lb None): distance 0."""
    r = stats(la, la if lb is None else lb)
    if r is None:
        return
    for key, (S, e, _) in sorted(r[0].items(), key=str):
        if listed_get(listed, name, colname(key))[2] is None or S <= 0 or (name, key) not in fl:
            continue
        D = fl[(name, key)][1]
        print('OWNCOL %s %s: the twins move it by %.3e of its scale, the pair by %.3e; bound %.3e '
              '(%g times the twins\'%s)' % (name, key, D / S, 0.0 if lb is None else e / S, K * D / S, K,
                 '' if cls.get((name, key)) == 'own' else '; above the list\'s R: the floor fails'))


STEPS_FROM = 1


def report_lines(run):
    p = os.path.join(run, 'run.log')
    if not os.path.isfile(p):
        return []
    out, n = [], 0
    for l in open(p, errors='replace').read().split('\n'):
        if '[MI2-report]' not in l:
            continue
        n += l.startswith(' [MI2-report] cycle ')
        if n >= STEPS_FROM:
            out.append(l)
    return out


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


def text_of(path):
    """The lines of a text file, None when it is not text."""
    try:
        return open(path, 'rb').read().decode().split('\n')
    except UnicodeDecodeError:
        return None


def main():
    a = sys.argv[1:]
    if len(a) < 3:
        sys.exit(__doc__)
    A, B, tol, opt = a[0], a[1], float(a[2]), a[3:]
    measure = '--measure' in opt
    only = opt[opt.index('--only') + 1] if '--only' in opt else None
    skip = opt[opt.index('--skip') + 1] if '--skip' in opt else r'\.bin$'
    expect = opt[opt.index('--expect') + 1] if '--expect' in opt else None
    flo = opt[opt.index('--floor') + 1] if '--floor' in opt else None
    rule = opt[opt.index('--rule') + 1] if '--rule' in opt else RULE_DEFAULT
    rlist = opt[opt.index('--roundoff') + 1] if '--roundoff' in opt else None
    leg = opt[opt.index('--leg') + 1] if '--leg' in opt else None
    sfrom = opt[opt.index('--steps-from') + 1] if '--steps-from' in opt else '1'
    rres = opt[opt.index('--resolved') + 1] if '--resolved' in opt else None
    if set(opt) - {'--measure', '--only', '--skip', '--expect', '--floor', '--rule', '--roundoff', '--leg',
                   '--steps-from', '--resolved', only, skip, expect, flo, rule, rlist, leg, sfrom, rres} \
            or rule not in ('column', 'leg') or not re.match(r'^[1-9]\d*$', sfrom):
        sys.exit(__doc__)
    global RESOLVED
    if rres is not None:
        try:
            RESOLVED = float(rres)
        except ValueError:
            sys.exit('rank_compare.py: --resolved takes a number\n' + __doc__)
        if not 0.0 < RESOLVED < ROUNDOFF or flo is None:
            sys.exit('rank_compare.py: --resolved R takes 0 < R < %g and --floor\n' % ROUNDOFF + __doc__)
        print('RESOLVED a floor run moves a resolved column by at most %g of its scale' % RESOLVED)
    global STEPS_FROM
    STEPS_FROM = int(sfrom)
    if STEPS_FROM > 1:
        print('STEPS the [MI2-report] lines of coupling steps 1 to %d left out' % (STEPS_FROM - 1))
    if (flo is None) != (rlist is None) or (rlist is None) != (leg is None):
        sys.exit('rank_compare.py: --floor takes --roundoff FILE --leg NAME, the leg\'s list of round-off columns\n'
                 + __doc__)
    if expect is None and not measure:
        sys.exit('rank_compare.py: --expect FILE is required (what the deck must give)\n' + __doc__)
    if flo is not None and (measure or tol <= 0):
        sys.exit('rank_compare.py: --floor takes a factor tol > 0 and no --measure\n' + __doc__)
    want = read_expect(expect) if expect else None
    keep = lambda f: (only is None or re.search(only, f)) and not re.search(skip, f)
    fa_all, fb_all = files(A), files(B)
    skipped = [f for f in sorted(set(fa_all) | set(fb_all)) if not keep(f)]
    for f in skipped:
        print('SKIP  %s: %s' % (f, 'matches --skip %s' % skip if re.search(skip, f) else 'outside --only %s' % only))
    fa, fb = [f for f in fa_all if keep(f)], [f for f in fb_all if keep(f)]
    bad, worst, where = 0, 0.0, '-'
    logs = (('[MI2-report]', report_lines), ('[counts]', count_lines), ('[balances]', balance_lines))
    F, fl, cls, Fp = 0.0, {}, {}, {}
    if flo is not None:
        draws = []
        for P in flo.split(','):
            pairs = []
            for f in fa:
                pf = os.path.join(P, 'OUTPUT', f)
                if not os.path.isfile(pf):
                    print('FAIL  %s: not in the floor run %s' % (f, P))
                    bad += 1
                    continue
                pairs.append((f, text_of(os.path.join(A, 'OUTPUT', f)), text_of(pf)))
            draws.append(pairs + [(name, get(A), get(P)) for name, get in logs])
        fl, problems = floor_of(draws)
        for x in problems:
            print('FAIL  the floor: %s' % x)
        bad += len(problems)
        # a column the leg's list names, moved by more than RESOLVED, holds round-off; one it names with its own bound R
        # takes that bound at any move (tol times its own floor difference), stays out of F and fails above R
        listed = read_roundoff(rlist, leg)
        for (p, cn), (_, own) in sorted(listed.items(), key=str):
            if own is not None and own <= RESOLVED:
                print('FAIL  the list: %s | %s: its own bound %g is not above the leg\'s %g' % (p, cn, own, RESOLVED))
                bad += 1
        F, fwhere, cls, Fp = classify(fl, {c for c in fl if listed_get(listed, c[0], colname(c[1]))[2] is not None})
        for c in sorted((c for c, v in cls.items() if v == 'own'), key=str):
            own, r = listed_get(listed, c[0], colname(c[1]))[2], fl[c][1] / fl[c][0] if fl[c][0] > 0 else 0.0
            if r <= own:
                cls[c] = 'own'
                print('OWN   %s %s moves by %.3e of its scale, within the %g the list of leg %s gives it: bound %g times '
                      'its own floor difference' % (c[0], c[1], r, own, leg, tol))
            else:
                cls[c] = 'over'
                print('FAIL  the floor: %s %s moves by %.3e of its scale, above the %g the list of leg %s gives it'
                      % (c[0], c[1], r, own, leg))
                bad += 1
        for c in sorted((c for c, v in cls.items() if v == 'ambiguous' and listed_get(listed, c[0], colname(c[1]))[0]),
                        key=str):
            cls[c] = 'roundoff'
            print('LISTED %s %s moves by %.3e of its scale: round-off, as the list of leg %s names it'
                  % (c[0], c[1], fl[c][1] / fl[c][0], leg))
        amb = sorted((c for c, v in cls.items() if v == 'ambiguous'), key=str)
        for c in amb:
            S, D, _ = fl[c]
            print('FAIL  the floor: %s %s moves by %.3e of its scale, between %g (resolved) and %g (round-off): neither'
                  % (c[0], c[1], D / S, RESOLVED, ROUNDOFF))
        bad += len(amb)
        nr = sum(1 for v in cls.values() if v == 'roundoff')
        print('FLOOR %d runs; F %.3e at %s; %d round-off columns, %d resolved; rule %s, factor %g'
              % (len(draws), F, '%s %s' % fwhere if fwhere else '-', nr, len(cls) - nr - len(amb), rule, tol))
        print('PARTS F of each part, the bound of its resolved columns: %s' % '; '.join(
            '%s %.3e at %s %s' % (p, f, w[0], w[1]) for p, (f, w) in sorted(Fp.items())))
        sp, sat, n10, n0, ns, wide = draw_spread(fl, cls, [fwhere], rule)
        # each part's F column, measured and printed: a small largest draw there tightens that part's bound
        for p, (f, w) in sorted(Fp.items()):
            if w is None or f <= 0 or w == fwhere:
                continue
            S, D, dmin = fl[w]
            print('SPREAD part %s: its F column %s %s, largest/smallest floor difference %s (not judged)'
                  % (p, w[0], w[1], 'inf' if dmin <= 0 else '%.3g' % (D / dmin)))
        print('DRAWS largest/smallest floor difference over the %d runs, over the %d columns whose floor sets their bound '
              '(%s rule): worst %.3g at %s; %d above 10; %d left unmoved by a floor run'
              % (len(draws), ns, rule, sp, '%s %s' % sat if sat else '-', n10, n0))
        # the closed list: a round-off column, and a spread above 10, only where the leg's list names them
        rcols = sorted((c for c, v in cls.items() if v == 'roundoff'), key=str)
        for c in rcols:
            if not listed_get(listed, c[0], colname(c[1]))[0]:
                S, D, _ = fl[c]
                print('FAIL  the floor: %s | %s holds round-off (a floor run moves it by %.3e of its scale) and the '
                      'list of leg %s does not name it' % (c[0], colname(c[1]), D / S, leg))
                bad += 1
        for c, s in wide:
            if not listed_get(listed, c[0], colname(c[1]))[1]:
                print('FAIL  the floor: %s | %s: the largest over the smallest floor difference is %.3g, above 10, and '
                      'the list of leg %s does not allow it (more floor runs, or a reason)' % (c[0], colname(c[1]), s, leg))
                bad += 1
        rnames = {(c[0], colname(c[1])) for c in rcols}
        print('LIST  leg %s of %s: %d columns named; here %d columns of round-off (%d names: the zones of a field share '
              'one), %d of those names not in the list; %d named columns resolved here'
              % (leg, os.path.basename(rlist), len(listed), len(rcols), len(rnames),
                 sum(1 for k in rnames if not listed_get(listed, *k)[0]),
                 sum(1 for p, c in listed if not any(cc == c and (pp == p or fnmatch.fnmatchcase(pp, p))
                                                     for pp, cc in rnames))))
    pairs = []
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
        la, lb = text_of(os.path.join(A, 'OUTPUT', f)), text_of(os.path.join(B, 'OUTPUT', f))
        if ba == bb:
            r = stats(la, la) if la is not None else None
            if r and r[1]:
                print('FAIL  %s: identical, with %d NaN or infinite values (%s)' % (f, len(r[1]), r[1][0]))
                bad += 1
            else:
                print('PASS  %s: identical' % f)
            if flo and la is not None:
                own_lines(f, la, None, tol, fl, cls, listed, Fp)
            pairs.append((f, None, None))
            continue
        r = None if la is None or lb is None else (judge(f, la, lb, tol, Fp, fl, cls, rule) if flo else ratio(la, lb))
        if r is None:
            print('FAIL  %s: differs apart from numbers (or not text)' % f)
            bad += 1
            continue
        pairs.append((f, la, lb))
        if flo:
            own_lines(f, la, lb, tol, fl, cls, listed, Fp)
            r, at, r2, digit, n, nonfinite = r
            ok = r <= 1.0 and not nonfinite
            print('%s  %s: worst %.3e of the bound at %s (%s rule; %.3e under the other), %d values passed by the last '
                  'printed digit alone, %d round-off columns%s' % ('PASS' if ok else 'FAIL', f, r, at, rule, r2, digit, n,
                  '; %d NaN or infinite values (%s)' % (len(nonfinite), nonfinite[0]) if nonfinite else ''))
        else:
            ok = measure or (tol > 0 and r <= tol)
            print('%s  %s: worst |a-b|/S %.3e (tol %.1e)' % ('MEAS' if measure else 'PASS' if ok else 'FAIL', f, r, tol))
        if r > worst:
            worst, where = r, f
        bad += 0 if ok else 1
    parts = []
    for name, get in logs:
        la, lb = get(A), get(B)
        if not la and not lb:
            continue
        parts.append(name)
        if not la or not lb:
            print('FAIL  run.log %s: in one run only (%d and %d lines)' % (name, len(la), len(lb)))
            bad += 1
            continue
        pairs.append((name, la, lb))
        if flo:
            r = judge(name, la, lb, tol, Fp, fl, cls, rule)
        else:
            r = ratio(la, lb)
        if r is None:
            print('FAIL  run.log %s: the lines differ apart from numbers (%d and %d lines)' % (name, len(la), len(lb)))
            bad += 1
            continue
        if flo:
            r, at, r2, digit, n, nonfinite = r
            ok = r <= 1.0 and not nonfinite
            what = ('worst %.3e of the bound at %s (%s rule; %.3e under the other), %d values passed by the last printed '
                    'digit alone, %d round-off columns%s' % (r, at, rule, r2, digit, n,
                    '; %d NaN or infinite values (%s)' % (len(nonfinite), nonfinite[0]) if nonfinite else ''))
        else:
            # at tol 0 the lines as text: -0.0 against 0.0, or another exponent width, differ
            ok = r < INF and (measure or la == lb or (tol > 0 and r <= tol))
            what = 'worst |a-b|/S %.3e%s' % (r, ' (a NaN or an infinity)' if r == INF else '')
        if r > worst:
            worst, where = r, 'run.log ' + name
        print('%s  run.log %s: %d lines, %s, %s'
              % ('MEAS' if measure else 'PASS' if ok else 'FAIL', name, len(la), 'equal as text' if la == lb else 'not equal as text', what))
        bad += 0 if ok else 1
        if name == '[MI2-report]':
            live, dead = tags(la)
            print('TAGS  non-zero: %s; all zero: %s' % (' '.join(live) or '-', ' '.join(dead) or '-'))
    if measure:
        fl, problems = floor_of([[(n, la, lb) for n, la, lb in pairs if la is not None]])
        for x in problems:
            print('FAIL  the floor: %s' % x)
        F, fwhere, cls, _ = classify(fl)
        nr = sorted((c for c, v in cls.items() if v == 'roundoff'), key=str)
        na = sum(1 for v in cls.values() if v == 'ambiguous')
        print('ROUNDOFF %d columns, %d between the classes: %s' % (len(nr), na, ' '.join('%s%s' % c for c in nr[:8])
                                                                  + (' ...' if len(nr) > 8 else '')))
        print('worst %.3e in %s' % (F, '%s %s' % fwhere if fwhere else '-'))
        sys.exit(1 if problems else 0)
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
    sys.exit(0 if bad == 0 else 1)


if __name__ == '__main__':
    main()
