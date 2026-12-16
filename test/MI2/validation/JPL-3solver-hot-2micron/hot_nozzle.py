#!/usr/bin/env python3
"""p14: the inputs (G1) and the run witnesses (G2) of the hot JPL nozzle cases (JPL-3solver-hot-2micron,
JPL-3solver-hot-20micron); the comparison of ICE and IGLOO is JPL-3solver-hot-2micron/compare_freezing.py.
usage: hot_nozzle.py g1 <case-dir> 2um|20um       (alone: needs only the case's INPUT/ and input.ini)
       hot_nozzle.py g2 <run-dir> <log> 2um|20um
       hot_nozzle.py refute-w3 <run-dir> <log> <scratch> 2um|20um   (W3's refutation, below)
       hot_nozzle.py inject <input.ini>            (the exit probes of W1b, appended to a scratch copy)
G1: (a) line 1 of part{E,L}-phase.txt 'condensed-dispersed', line 2 identical in both = 'A 1' + {T-melt=2327,
   h-fus=1090000, T-nuc=1861.6 (2um) | 2227 (20um), cp-solid=1360} and no other constant (0: not given); (b) both
   properties tables Cp 1380 and Density 4004.62 on all 5000 rows, the files identical; (c) the bc files identical, every
   401 record share 0.15/0.70, kV 1, kT 1, radius 1e-6 | 1e-5; (d) input.ini: solidification on in [ICE-Physics] and in
   [IGLOO-Physics], [ICE-Phase] emissivity 0, density 4004.62, specific-heat 1380, T0 2500 | 2400 in [ICB-Block1] and [inj], IGLOO-coupling euler, [ICE-Parameters] res-threshold 0,
   [ICE-IO] sol-diter 125, sol-overwrite false, no [IGLOO-Phase] emissivity; (e) no reaction in
   either coupling file.
G2 (a run): hygiene (exit 0, GAME OVER, no failure signature, one 'All particles out of domain' per coupling step);
   solidification active (ICE f_p1, chi_p1; IGLOO f; a parcel of the last sweep with 3 plateau rows or more);
   W1 the MOSE density residual's maximum in each of the last 10 blocks against 1e-8 of its first value, and W1b the
       axis exit probe's Mach range over the last MOSE block against 1e-7 (p18's R2; the wall's printed): judged for
       20um; for 2um printed with the cold case's values and the bounds, not judged (the user's decision of 2026-11-19:
       the 2 um gas still moves by 5e-8 / 2e-8 while every comparison number is the same to its printed digits at one
       and at eight threads);
   W2 ICE's two last fields (ICE_ITERATION last and last - sol-diter) on the G3 cells (rows 1-10, both solvers' bulk
       density above 1e-3 of its peak): |dT_p1| <= 1e-3 K, |df_p1|, |dchi_p1| <= 1e-6, rho_p1, u_p1, v_p1, n_p1 <= 1e-4 of
       the field's maximum, no chi_p1 across 1/2; over every cell printed; ICE's residual history printed;
   W3 IGLOO's exit-plane records (bc 400) of the last sweep N against N-1 and N-5, per parcel: T within 0.01 K, f within
       1e-6 (2um) | 1e-5 (20um); every parcel's nucleation and plateau-end cells identical, each the cell of the
       trajectory row that shows the event (the first plateau row; the first row after the plateau: events()); 20um: the
       wall records' (bc 301) T too.
A witness that cannot be evaluated (a file missing or unreadable, too few fields or sweeps) is a FAIL line.
Each check prints PASS / FAIL; '== G<n> n passed, m failed'; exit 1 on a failure.
refute-w3: g2 on copies of a run in <scratch> (OUTPUT/ linked file by file, sweep N's trajectory file doctored for one
   exit-plane parcel that carries no row at its nucleation instant), against the untouched copy, whose W3 lines must pass:
   W3-nucleation  its last liquid row put on the plateau (T_melt, the f of its first plateau row), in another cell than
                  that row: both W3 lines FAIL with one parcel moved, no other verdict changes;
   W3-plateau-end (2um) the first row after its plateau put on the plateau (T_melt, f 1), the row after it in another
                  cell: the same;
   W3-capped-row  a row at its nucleation instant, 1e-6 m (the printed digit) upstream of its first plateau row in the
                  same cell, f = c_l (T_melt - T_nuc) / h_fus, as IGLOO writes one in some sweeps since 2.0.0: no verdict
                  changes. The parcel is the first one whose midpoint of the two rows around its nucleation that row
                  moves into another cell, else the first one in scope ('the midpoint would not move either').
   Every row an event is moved from or to lies CLEAR (1e-5 m) or more from each face of its cell: a parcel of the axis
   cell row, which gets a row at every primary face too, is not doctored on such a row.
   '== refute_W3 n passed, m failed'; exit 1 on a failure."""
import glob
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DESIGN = {'2um': dict(TN=1861.6, T0=2500.0, RAD=1e-6, W3F=1e-6, wall=False, judge_gas=False, ends=True),
          '20um': dict(TN=2227.0, T0=2400.0, RAD=1e-5, W3F=1e-5, wall=True, judge_gas=True, ends=False)}
W1_TOL, W1B_TOL, W2_T, W2_F, W2_REL, W3_T = 1e-8, 1e-7, 1e-3, 1e-6, 1e-4, 0.01
CLEAR = 1e-5          # refute-w3: every row it moves an event from or to lies 10 printed digits or more from each face
COLD = dict(W1=3.550e-9, W1b=2.505e-9)    # JPL-3solver-20micron with p14's output settings, one thread, hydra 2afbfc8
EXTRA_SIGNS = ('no net progress', 'stuck in cell', 'Inner loop', 'marking gone')
DECISION = "the user's decision of 2026-11-19"


def libs():
    """numpy and the readers G2 needs (G1 needs none of them)."""
    sys.path.insert(0, HERE)
    sys.path.insert(0, os.path.join(HERE, '..'))          # jpl_chang.py
    sys.path.insert(0, os.path.join(HERE, '..', '..'))    # tec_cc.py
    import numpy as np
    import compare_freezing as cf
    import jpl_chang as jg
    from tec_cc import read_cc
    return np, cf, jg, read_cc


class Count:
    def __init__(self, tag):
        self.tag, self.p, self.f = tag, 0, 0

    def __call__(self, ok, text):
        if ok is None:
            print('SKIP  %s %s' % (self.tag, text))
            return
        self.p, self.f = self.p + bool(ok), self.f + (not ok)
        print('%s  %s %s' % ('PASS' if ok else 'FAIL', self.tag, text))

    def done(self):
        print('== %s %d passed, %d failed' % (self.tag, self.p, self.f))
        return 1 if self.f else 0


# ------------------------------------------------------------------------------------------------ G1
def g1(case, design):
    D = DESIGN[design]
    want = {'T-melt': 2327.0, 'h-fus': 1090000.0, 'T-nuc': D['TN'], 'cp-solid': 1360.0}
    I = os.path.join(case, 'INPUT')
    ok = Count('G1')

    def lines(name):
        return open(os.path.join(I, name)).read().splitlines()

    pe, pl = lines('partE-phase.txt'), lines('partL-phase.txt')
    ok(pe[0] == 'condensed-dispersed' and pl[0] == 'condensed-dispersed',
       '(a) line 1: %r / %r' % (pe[0], pl[0]))
    toks = pl[1].split() if len(pl) > 1 else []
    got = {}
    for t in toks[2:]:
        k, _, v = t.partition('=')
        try:
            x = float(v)
        except ValueError:
            x = v
        if x != 0.0:
            got[k] = x
    ok(len(pe) > 1 and pe[1] == pl[1] and toks[:2] == ['A', '1'] and got == want,
       '(a) line 2 equal in both and = A 1 + %s: %r / %r' % (want, pe[1] if len(pe) > 1 else None,
                                                             pl[1] if len(pl) > 1 else None))
    props = []
    for n in ('partE-properties.dat', 'partL-properties.dat'):
        rows = [l.split() for l in lines(n)[4:] if l.strip()]
        props.append(len(rows) == 5000 and all(float(r[1]) == 1380.0 and float(r[2]) == 4004.62 for r in rows))
    ok(all(props) and lines('partE-properties.dat') == lines('partL-properties.dat'),
       '(b) properties: Cp 1380, Density 4004.62 on every row of both, the files identical')
    be, bl = lines('partE-bc.txt'), lines('partL-bc.txt')
    recs = [bl[i + 1].replace(',', ' ').split() for i in range(0, len(bl) - 1, 2) if bl[i].split()[-1] == '401']
    rad = sorted(set(float(r[5]) for r in recs))
    share = sorted(set(float(r[0]) for r in recs))
    k = 0.15 / 0.70
    ok(be == bl and bool(recs) and all(abs(float(r[0]) - k) <= 1e-15 * k and float(r[1]) == 1.0 and float(r[4]) == 1.0
                                      and abs(float(r[5]) - D['RAD']) <= 1e-15 * D['RAD'] for r in recs),
       '(c) bc files identical, %d records 401: share %s, radius %s (want %.3g)' % (len(recs), share, rad, D['RAD']))
    ini = open(os.path.join(case, 'input.ini')).read()

    def key(sec, kk):
        m = re.search(r'^\[%s\][^\[]*?^\s*%s\s*=\s*([^;\n]*)' % (re.escape(sec), re.escape(kk)), ini, re.M | re.S)
        return m.group(1).strip() if m else None

    d = {('ICE-Physics', 'solidification'): 'on', ('IGLOO-Physics', 'solidification'): 'on',
         ('ICE-Phase', 'emissivity'): '0', ('ICE-Phase', 'density'): '4004.62', ('ICE-Phase', 'specific-heat'): '1380',
         ('ICB-Block1', 'T0'): '%g' % D['T0'], ('inj', 'T0'): '%g' % D['T0'], ('HYDRA-Parameters', 'IGLOO-coupling'): 'euler',
         ('ICE-Parameters', 'res-threshold'): '0', ('ICE-IO', 'sol-diter'): '125', ('ICE-IO', 'sol-overwrite'): 'false'}

    def same(a, b):
        if a == b:
            return True
        try:
            return float(a) == float(b)
        except (TypeError, ValueError):
            return False

    bad = {'%s %s' % sk: key(*sk) for sk, v in d.items() if not same(key(*sk), v)}
    ok(not bad and key('IGLOO-Phase', 'emissivity') is None, '(d) input.ini keys; wrong or missing: %s' % bad)
    re_ = [l for n in ('partE-coupling.txt', 'partL-coupling.txt') for l in lines(n) if l.startswith('reaction ')]
    ok(not re_, '(e) no reaction in the coupling files: %s' % re_)
    return ok.done()


# ------------------------------------------------------------------------------------------------ G2
def ini_int(cf, run, sec, key):
    v = cf.ini_key(run, sec, key)
    return int(v) if v else None


def keyed(path, col):
    d = {}
    for line in open(path):
        t = line.split()
        if len(t) > col:
            try:
                d[int(float(t[0]))] = float(t[col])
            except ValueError:
                pass
    return d


def events(np, cf, path, mesh, Tm, has_f):
    """{ID: (nucleation cell, plateau-end cell)} of a trajectory file (cells (i, j) 0-based, None when absent): the cell
    of the row that shows the event, i.e. the first plateau row (|T - T_melt| <= half the printed digit, f > 0) and the
    first row after the last plateau row. A parcel whose first row is on the plateau has no nucleation event, one that
    leaves on the plateau no plateau end. Not the midpoint of the two rows around the event: with print-dcell = 1 IGLOO
    writes a row at every crossing of its gas dual mesh, whose faces pass through the primary cell centres, so two
    consecutive rows sit in neighbouring primary cells, their midpoint on the face between them, and a change of one
    row in its last printed digit moves that midpoint across the face. In the axis cell row IGLOO also writes a row
    at every primary face: an event first shown on such a row sits on that face (check.sh's header)."""
    cols = ('X', 'Y', 'T') + (('f',) if has_f else ())
    out = {}
    pts, owner = [], []
    for pid, rows in cf.load_rows(path, *cols).items():
        a = np.array([r[:len(cols)] for r in rows], float)
        f = a[:, 3] if has_f else np.zeros(len(a))
        k = np.flatnonzero((np.abs(a[:, 2] - Tm) <= cf.HALF_ULP) & (f > 0))
        ev = en = None
        if len(k) and k[0] > 0:
            ev = len(pts)
            pts.append(a[k[0], :2])
            if k[-1] + 1 < len(a):
                en = len(pts)
                pts.append(a[k[-1] + 1, :2])
        owner.append((pid, ev, en))
    if pts:
        p = np.array(pts)
        ii, jj = mesh.locate(p[:, 0], p[:, 1])
    for pid, ev, en in owner:
        out[pid] = (None if ev is None else (int(ii[ev]), int(jj[ev])), None if en is None else (int(ii[en]), int(jj[en])))
    return out


def g2(run, log, design):
    np, cf, jg, read_cc = libs()
    D = DESIGN[design]
    ok = Count('G2')
    out = os.path.join(run, 'OUTPUT')
    if not os.path.isdir(out):
        ok(False, 'no OUTPUT/ in %s: no run to judge' % run)
        return ok.done()

    def guard(name, fn):
        """Run one witness; one that cannot be evaluated is a FAIL line."""
        try:
            fn()
        except Exception as e:                                  # noqa: BLE001  (any failure to read is a verdict)
            ok(False, '%s could not be evaluated: %s: %s' % (name, type(e).__name__, e))

    S = {}

    def hygiene():
        txt = open(log, errors='replace').read() if os.path.isfile(log) else ''
        m = re.findall(r'# exit=(\d+)', txt)
        bad = [t for t in jg.HYGIENE + EXTRA_SIGNS if t in txt]
        n_out, ncpl = txt.count('All particles out of domain'), ini_int(cf, run, 'HYDRA-Parameters', 'N-coupling')
        ok(bool(txt) and (not m or m[-1] == '0') and 'GAME OVER' in txt and not bad and n_out == ncpl,
           'hygiene (%s): exit %s, GAME OVER %d, failure signatures %s, \'All particles out of domain\' %d (N-coupling %s)'
           % (log, m[-1] if m else 'not recorded', txt.count('GAME OVER'), bad or 'none', n_out, ncpl))

    def solid():
        it, efile = cf.ice_field(run)
        E = read_cc(efile)
        sweep, F = cf.igloo_files(run)
        for k in ('traj', 'exit', 'euler'):
            if not os.path.isfile(F[k]):
                raise IOError('no %s of sweep %d' % (os.path.basename(F[k]), sweep))
        has_f = cf.has_column(F['traj'], 'f')
        Tm = cf.material(run)['Tm']
        nplat = 0
        if has_f:
            for rows in cf.load_rows(F['traj'], 'T', 'f').values():
                if sum(1 for r in rows if abs(r[0] - Tm) <= cf.HALF_ULP and r[1] > 0) >= 3:
                    nplat += 1
        S.update(it=it, E=E, sweep=sweep, F=F, has_f=has_f, Tm=Tm)
        ok('f_p1' in E and 'chi_p1' in E and has_f and nplat >= 1,
           'solidification active: ICE f_p1 %s, chi_p1 %s (%s); IGLOO f %s, %d parcels of sweep %d with 3 plateau rows or '
           'more' % ('f_p1' in E, 'chi_p1' in E, os.path.basename(efile), has_f, nplat, sweep))

    def gas():
        blk = ini_int(cf, run, 'HYDRA-Parameters', 'MOSE-iter')
        res = keyed(os.path.join(out, 'gas-residual-history.dat'), 2)
        if not res:
            raise IOError('gas-residual-history.dat holds no residual row')
        first = res[min(res)]
        nblk = max(res) // blk
        if nblk < 10:
            raise ValueError('%d MOSE blocks, fewer than 10' % nblk)
        probe = {}
        for p in ('axis', 'wall'):
            f = os.path.join(out, 'exit_%s.txt' % p)
            probe[p] = keyed(f, 1) if os.path.isfile(f) else None
        print('      per MOSE block (%d iterations): axis M range | wall M range | density residual block max / first' % blk)
        series = []
        for b in range(1, nblk + 1):
            lo, hi = (b - 1) * blk, b * blk
            rng = []
            for p in ('axis', 'wall'):
                v = [x for i, x in probe[p].items() if lo < i <= hi] if probe[p] else []
                rng.append(max(v) - min(v) if v else None)
            w1 = max(r for i, r in res.items() if lo < i <= hi) / first
            series.append((b, rng[0], rng[1], w1))
            print('      %4d | %10s | %10s | %.3e' % (b, '%.3e' % rng[0] if rng[0] is not None else '-',
                                                      '%.3e' % rng[1] if rng[1] is not None else '-', w1))
        w1w = max(s[3] for s in series[-10:])
        t1 = ('W1 MOSE density residual: worst block maximum of the last 10 blocks %.3e of the first value (bound %.0e; '
              'cold case %.3e)' % (w1w, W1_TOL, COLD['W1']))
        if D['judge_gas']:
            ok(w1w <= W1_TOL, t1)
        else:
            print('  %s: reported, not judged (%s)' % (t1, DECISION))
        if series[-1][1] is None or any(s[1] is None for s in series[-10:]):
            raise IOError('W1b: no exit probe rows over the last 10 blocks (exit_axis.txt; hot_nozzle.py inject)')
        tail = [(b, np.log10(a)) for b, a, _, _ in series[-10:] if a]
        sl = np.polyfit([b for b, _ in tail], [l for _, l in tail], 1)[0] if len(tail) > 1 else float('nan')
        t2 = ('W1b axis exit Mach range over the last block %.3e (bound %.0e; cold case %.3e; wall %s; last 10 blocks axis '
              '%.3e .. %.3e, slope of log10 %.3f per block)' % (series[-1][1], W1B_TOL, COLD['W1b'],
                                                               '%.3e' % series[-1][2] if series[-1][2] is not None else '-',
                                                               min(s[1] for s in series[-10:]),
                                                               max(s[1] for s in series[-10:]), sl))
        if D['judge_gas']:
            ok(series[-1][1] <= W1B_TOL, t2)
        else:
            print('  %s: reported, not judged (%s)' % (t2, DECISION))

    def w2():
        it, E, F = S['it'], S['E'], S['F']
        sd = ini_int(cf, run, 'ICE-IO', 'sol-diter')
        fields = {}
        for f in glob.glob(os.path.join(out, 'partE-field*.tec')):
            fields.setdefault(cf.trailer(f, 'ICE_ITERATION'), f)
        prev = it - sd
        if prev not in fields:
            raise IOError('no ICE field at ICE_ITERATION %d beside %d (fields at %s)'
                          % (prev, it, sorted(k for k in fields if k is not None)))
        A, B = read_cc(fields[prev]), E
        L = read_cc(F['euler'])
        rE = B['rho_p1'][0]
        rL = L[[n for n in L if n.startswith('rho')][0]][0]
        g3 = np.zeros_like(rE, bool)
        g3[:cf.INNER] = True
        g3 &= (rE > cf.MASS * rE.max()) & (rL > cf.MASS * rL.max())
        parts, okw = [], True
        for v, tol, kind in (('T_p1', W2_T, 'abs'), ('f_p1', W2_F, 'abs'), ('chi_p1', W2_F, 'abs'), ('rho_p1', W2_REL, 'rel'),
                             ('u_p1', W2_REL, 'rel'), ('v_p1', W2_REL, 'rel'), ('n_p1', W2_REL, 'rel')):
            if v not in B or v not in A:
                parts.append('%s absent' % v)
                continue
            dlt = np.abs(B[v][0] - A[v][0])
            if kind == 'rel':
                dlt = dlt / max(np.abs(B[v][0]).max(), 1e-300)
            g, a = float(dlt[g3].max()), float(dlt.max())
            okw = okw and g <= tol
            parts.append('%s %.2e (all cells %.2e)' % (v, g, a))
        if 'chi_p1' in B and 'chi_p1' in A:
            cross = int((((A['chi_p1'][0] >= 0.5) != (B['chi_p1'][0] >= 0.5)) & g3).sum())
            okw = okw and cross == 0
            parts.append('chi across 1/2: %d' % cross)
        ok(okw and bool(g3.any()), 'W2 ICE ICE_ITERATION %d against %d on the %d G3 cells (T <= %.0e K, f, chi <= %.0e, '
           'others <= %.0e of the maximum): %s' % (it, prev, int(g3.sum()), W2_T, W2_F, W2_REL, '; '.join(parts)))
        eres = keyed(os.path.join(out, 'partE-residual-history.dat'), 2)
        iblk = ini_int(cf, run, 'HYDRA-Parameters', 'ICE-iter')
        if eres and iblk:
            n = max(eres)
            last = [eres[i] for i in sorted(eres) if i > n - iblk]
            print('      ICE density residual (printed): first %.4e, last block max %.4e min %.4e, last %.4e'
                  % (eres[min(eres)], max(last), min(last), eres[n]))

    def w3():
        sweep, E, has_f, Tm = S['sweep'], S['E'], S['has_f'], S['Tm']
        if sweep < 5:
            raise ValueError('sweep %d: fewer than 6 sweeps' % sweep)
        mesh = cf.Mesh(E['x'][0], E['y'][0])

        def tagged(kind, n):
            return os.path.join(out, 'partL-%s-A%s.dat' % (kind, cf.mi2check.sweep_tags(out, 'partL-%s-A' % kind, '.dat')[n]))

        def recs(n, bc):
            fcol = cf.has_column(tagged('outloc', n), 'f')
            r = cf.load_rows(tagged('outloc', n), 'T', 'bc', *(('f',) if fcol else ()))
            return {pid: (rows[0][0], rows[0][2] if fcol else None) for pid, rows in r.items() if int(rows[0][1]) == bc}, fcol

        cur, fcol = recs(sweep, 400)
        ev_cur = events(np, cf, tagged('trajectories', sweep), mesh, Tm, has_f) if has_f else None
        for back in (1, 5):
            old, _ = recs(sweep - back, 400)
            common = sorted(set(cur) & set(old))
            dT = max(abs(cur[p][0] - old[p][0]) for p in common) if common else float('nan')
            okT = common and set(cur) == set(old) and dT <= W3_T
            txt3 = ('sweep %d against %d: %d exit-plane records (%d in both), max |dT| %.2e K <= %.2f'
                    % (sweep, sweep - back, len(cur), len(common), dT, W3_T))
            okF = okE = True
            if fcol and has_f:
                dF = max(abs(cur[p][1] - old[p][1]) for p in common) if common else float('nan')
                okF = dF <= D['W3F']
                ev_old = events(np, cf, tagged('trajectories', sweep - back), mesh, Tm, has_f)
                moved = [p for p in ev_cur if p in ev_old and ev_cur[p] != ev_old[p]]
                okE = not moved
                txt3 += ', max |df| %.2e <= %.0e, parcels whose nucleation or plateau-end cell moved %d' % (dF, D['W3F'],
                                                                                                            len(moved))
            else:
                txt3 += '; f and event cells: no f column (the run does not solidify)'
            if D['wall']:
                cw, _ = recs(sweep, 301)
                ow, _ = recs(sweep - back, 301)
                cm = sorted(set(cw) & set(ow))
                dw = max(abs(cw[p][0] - ow[p][0]) for p in cm) if cm else 0.0
                okT = okT and set(cw) == set(ow) and dw <= W3_T
                txt3 += '; wall records %d, max |dT| %.2e K' % (len(cw), dw)
            ok(bool(okT and okF and okE), 'W3 IGLOO ' + txt3)

    guard('hygiene', hygiene)
    guard('solidification active (the last ICE field and IGLOO sweep)', solid)
    guard('W1, W1b (the gas residual history and the exit probes)', gas)
    if 'E' in S:
        guard('W2 (ICE\'s last two fields)', w2)
        guard('W3 (IGLOO\'s last sweeps)', w3)
    else:
        ok(False, 'W2 and W3 could not be evaluated: no readable last ICE field or IGLOO sweep')
    return ok.done()


# ------------------------------------------------------------------------------------------------ W3's refutation
G2_LINE = re.compile(r'^(PASS|FAIL)\s+G2 (\S+)(?: IGLOO sweep (\d+) against (\d+))?')


def g2_verdicts(run, log, design):
    """{check: (PASS|FAIL, line)} of g2 on a run; W3's two lines keyed 'W3 N/M'."""
    p = subprocess.run([sys.executable, '-B', os.path.abspath(__file__), 'g2', run, log, design],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    v = {}
    for line in p.stdout.splitlines():
        m = G2_LINE.match(line)
        if m:
            v[m.group(2) + (' %s/%s' % (m.group(3), m.group(4)) if m.group(3) else '')] = (m.group(1), line)
    return v


def w3_copy(run, scratch, name, skip=None):
    """scratch/name: input.ini copied, INPUT linked, every file of OUTPUT linked but skip."""
    d = os.path.join(scratch, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(os.path.join(d, 'OUTPUT'))
    shutil.copy2(os.path.join(run, 'input.ini'), d)
    os.symlink(os.path.join(run, 'INPUT'), os.path.join(d, 'INPUT'))
    for f in sorted(os.listdir(os.path.join(run, 'OUTPUT'))):
        if f != skip:
            os.symlink(os.path.join(run, 'OUTPUT', f), os.path.join(d, 'OUTPUT', f))
    return d


def rewrite_parcel(src, dst, pid, fn):
    """Copy an IGLOO trajectory file with parcel pid's data lines (one block) replaced by fn(cols, rows) (rows: token
    lists, cols: name -> index); its zone's I= follows the new row count; every other line verbatim."""
    lines = open(src).read().splitlines(True)
    cols, zone, own, head = None, None, [], None
    for n, line in enumerate(lines):
        low = line.lstrip().lower()
        if low.startswith('variables'):
            cols = {c: i for i, c in enumerate(re.findall(r'"([^"]*)"', line))}
        elif low.startswith('zone'):
            zone = n
        elif cols is not None:
            t = line.split()
            try:
                if len(t) >= len(cols) and int(t[cols['ID']]) == pid:
                    own.append(n)
                    head = zone
            except ValueError:
                pass
    if not own or own != list(range(own[0], own[-1] + 1)):
        raise ValueError('parcel %d: no rows, or rows in more than one block, in %s' % (pid, src))
    new = fn(cols, [lines[n].split() for n in own])
    out = lines[:own[0]] + [' ' + ' '.join(t) + '\n' for t in new] + lines[own[-1] + 1:]
    if head is not None:
        out[head] = re.sub(r'\bI=\s*\d+', 'I=%d' % len(new), out[head])
    open(dst, 'w').write(''.join(out))


def refute_w3(run, log, scratch, design):
    np, cf, _, read_cc = libs()
    D = DESIGN[design]
    run, log, scratch = (os.path.abspath(x) for x in (run, log, scratch))
    os.makedirs(scratch, exist_ok=True)
    ok = Count('refute_W3')
    sweep, F = cf.igloo_files(run)
    E = read_cc(cf.ice_field(run)[1])
    mesh = cf.Mesh(E['x'][0], E['y'][0])
    mat = cf.material(run)
    Tm, frec = mat['Tm'], mat['cl'] * (mat['Tm'] - mat['Tn']) / mat['hf']
    traj, name = F['traj'], os.path.basename(F['traj'])
    rows = cf.load_rows(traj, 'X', 'Y', 'T', 'f')
    exitp = sorted(p for p, r in cf.load_rows(F['exit'], 'bc').items() if int(r[0][0]) == 400 and p in rows)

    def cell(p):
        ii, jj = mesh.locate(np.array([p[0]]), np.array([p[1]]))
        return int(ii[0]), int(jj[0])

    def clear(p):
        """p's cell when p lies CLEAR or more from each of its four faces, else None."""
        i, j = cell(p)
        if i < 0:
            return None
        q = [np.array((mesh.x[jj, ii], mesh.y[jj, ii])) for jj, ii in ((j, i), (j, i + 1), (j + 1, i + 1), (j + 1, i))]
        for e in range(4):
            a, b = q[e], q[(e + 1) % 4]
            t = min(max(np.dot(p - a, b - a) / np.dot(b - a, b - a), 0.0), 1.0)
            if np.hypot(*(p - a - t * (b - a))) < CLEAR:
                return None
        return i, j

    def moves(p, q):
        """p and q each clear of the faces, in two different cells."""
        cp, cq = clear(p), clear(q)
        return cp is not None and cq is not None and cp != cq

    cand = []                       # exit-plane parcels with a plateau of 3 rows or more and no nucleation-instant row
    for pid in exitp:
        a = np.array([r[:4] for r in rows[pid]], float)
        k = np.flatnonzero((np.abs(a[:, 2] - Tm) <= cf.HALF_ULP) & (a[:, 3] > 0))
        if len(k) >= 3 and k[0] >= 2 and abs(a[k[0], 3] - frec) > cf.HALF_ULP:
            cand.append((pid, a, k))

    base = g2_verdicts(w3_copy(run, scratch, 'untouched'), log, design)
    w3 = sorted(key for key in base if key.startswith('W3 '))
    judged = len(w3) == 2 and all(base[key][0] == 'PASS' for key in w3)
    ok(judged, 'untouched copy (sweep %d): %s'
       % (sweep, ', '.join('%s %s' % (key, base[key][0]) for key in sorted(base))))
    if not judged:
        print('      W3 must pass on the untouched copy for the doctored ones to be judged')
        return ok.done()

    def judge(tag, pid, fn, what, expect):
        d = w3_copy(run, scratch, tag, skip=name)
        rewrite_parcel(traj, os.path.join(d, 'OUTPUT', name), pid, fn)
        v = g2_verdicts(d, log, design)
        changed = sorted(key for key in set(base) | set(v) if base.get(key, ('-',))[0] != v.get(key, ('-',))[0])
        good = changed == expect and all(key in v and v[key][0] == 'FAIL'
                                         and re.search(r'cell moved 1(?!\d)', v[key][1]) for key in changed)
        ok(good, '%s (%s): verdicts changed %s, expected %s' % (tag, what, changed or 'none', expect or 'none'))
        for key in changed if not good else ():
            print('      %s' % (v[key][1] if key in v else '%s: no verdict on the doctored copy' % key))

    def put_on_plateau(r, f):
        def fn(cols, t):
            t[r] = list(t[r])
            t[r][cols['T']], t[r][cols['f']] = '%.6f' % Tm, f
            return t
        return fn

    pick = next(((pid, a, k) for pid, a, k in cand if moves(a[k[0], :2], a[k[0] - 1, :2])), None)
    if pick is None:
        ok(False, 'W3-nucleation: no exit-plane parcel whose last liquid row lies in another cell than its first '
           'plateau row, both clear of the faces')
    else:
        pid, a, k = pick
        judge('W3-nucleation', pid, put_on_plateau(k[0] - 1, '%.6f' % a[k[0], 3]),
              'parcel %d: row %d of %d put on the plateau, nucleation cell %s -> %s'
              % (pid, k[0] - 1, len(a), cell(a[k[0], :2]), cell(a[k[0] - 1, :2])), w3)
    if D['ends']:
        pick = next(((pid, a, k) for pid, a, k in cand
                     if k[-1] + 2 < len(a) and moves(a[k[-1] + 1, :2], a[k[-1] + 2, :2])), None)
        if pick is None:
            ok(False, 'W3-plateau-end: no exit-plane parcel whose second row after the plateau lies in another cell, '
               'both clear of the faces')
        else:
            pid, a, k = pick
            judge('W3-plateau-end', pid, put_on_plateau(k[-1] + 1, '%.6f' % 1.0),
                  'parcel %d: row %d of %d put on the plateau, plateau-end cell %s -> %s'
                  % (pid, k[-1] + 1, len(a), cell(a[k[-1] + 1, :2]), cell(a[k[-1] + 2, :2])), w3)

    def capped(a, k):
        return np.array([float('%.6f' % (a[k[0], 0] - 1e-6)), a[k[0], 1]])

    scope = [(pid, a, k) for pid, a, k in cand if clear(capped(a, k)) is not None
             and clear(capped(a, k)) == cell(a[k[0], :2])]
    pick = next(((pid, a, k) for pid, a, k in scope
                 if cell(0.5 * (a[k[0] - 1, :2] + capped(a, k))) != cell(0.5 * (a[k[0] - 1, :2] + a[k[0], :2]))), None)
    note = ''
    if pick is None and scope:
        pick, note = scope[0], '; the midpoint would not move either'
    if pick is None:
        ok(False, 'W3-capped-row: no exit-plane parcel to doctor')
    else:
        pid, a, k = pick
        x = capped(a, k)

        def fn(cols, t):
            c = list(t[k[0]])
            c[cols['X']], c[cols['f']] = '%.6f' % x[0], '%.6f' % frec
            return t[:k[0]] + [c] + t[k[0]:]
        mo, mn = cell(0.5 * (a[k[0] - 1, :2] + a[k[0], :2])), cell(0.5 * (a[k[0] - 1, :2] + x))
        judge('W3-capped-row', pid, fn,
              'parcel %d: a row at X %.6f before its first plateau row (row %d of %d, X %.6f, cell %s), f %.6f; the '
              'midpoint of the rows around nucleation %s -> %s%s'
              % (pid, x[0], k[0], len(a), a[k[0], 0], cell(a[k[0], :2]), frec, mo, mn, note), [])
    return ok.done()


def inject(ini):
    """p18's two exit probes (jpl_chang_gate.PROBE_CELLS: the Mach number of the last cell column, axis and wall rows)
    appended to a scratch input.ini, PROBE_PER_BLOCK rows per MOSE block, else 10 (a block of 250 iterations: every 25)."""
    _, _, jg, _ = libs()
    txt = open(ini).read()
    if re.search(r'^\s*\[MOSE-Probes\]', txt, re.M):
        sys.exit('%s: has a [MOSE-Probes] section already' % ini)
    blk = int(re.search(r'^\s*MOSE-iter\s*=\s*(\d+)', txt, re.M).group(1))
    per = next((n for n in (jg.PROBE_PER_BLOCK, 10) if blk % n == 0), None)
    if per is None:
        sys.exit('%s: MOSE-iter %d is a multiple of neither %d nor 10' % (ini, blk, jg.PROBE_PER_BLOCK))
    out = '\n[MOSE-Probes]\n' + ''.join('probe%d = %s\n' % (n + 1, p) for n, (p, _) in enumerate(jg.PROBE_CELLS))
    for p, cell in jg.PROBE_CELLS:
        out += '\n[%s]\nvariables = M\nindex-position = %s\nditer = %d\n' % (p, cell, blk // per)
    open(ini, 'a').write(out)
    return 0


def main():
    a = sys.argv[1:]
    if len(a) == 2 and a[0] == 'inject':
        sys.exit(inject(a[1]))
    if len(a) == 3 and a[0] == 'g1' and a[2] in DESIGN:
        sys.exit(g1(a[1], a[2]))
    if len(a) == 4 and a[0] == 'g2' and a[3] in DESIGN:
        sys.exit(g2(a[1], a[2], a[3]))
    if len(a) == 5 and a[0] == 'refute-w3' and a[4] in DESIGN:
        sys.exit(refute_w3(a[1], a[2], a[3], a[4]))
    sys.exit(__doc__)


if __name__ == '__main__':
    main()
