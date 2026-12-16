#!/usr/bin/env python3
"""judge.py -- the claims of output-cadence (check.sh) on the OUTPUT/ of its runs. One PASS / FAIL line per claim.
  files <dir> [--mose n:it,...] [--ice n:it,...] [--igloo tag,...] [--igloo-last tag,...] [--sweeps N] [--steady]
        [--overwrite] [--every K] [--hydra-writes N]
        F1  MOSE's numbered solutions: <mp>field<n>.tec exactly for the n listed, each with MOSE_ITERATION it and
            MOSE_OUTPUT_NUMBER n; in pseudo-time (--steady) <mp>diagnostic<n>.tec for the same n
        F1i ICE's: <ip>field<n>.tec with ICE_ITERATION it and ICE_OUTPUT_NUMBER n; <ip>residuals<n>.tec (--steady)
        F2  IGLOO: for every kind of file of <gp> (each particle stream of each material, source), the tags present
            are exactly those of --igloo ('' the untagged set); for euler<fam>, exactly those of --igloo-last (default
            --igloo): the writes of the last cycle with IGLOO, the only ones that write the Eulerian fields when the
            earlier cycles are `sources` (Set_IGLOO_Switches: eulSwitch = eulerian .or. last); no -sweep<N> file
        F3  the log: IGLOO's notices of a writing sweep, as many as tags (or --writes), of a sweep that writes
            nothing, the rest of --sweeps; with --every K the Outputs line of sol-dcoupling = K
        F4  --hydra-writes N: the log's lines of hydra's common outputs of MOSE and ICE (' ... writing [HYDRA-IO]
            solution', one per solver and output), N
        --overwrite: MOSE's and ICE's outputs unnumbered (no <mp>field<n>.tec); F4 counts them from the log
  same <a> <b> --map tagA=tagB,...   (both runs' prefixes as files)
        S1  MOSE's and ICE's residual histories byte-identical
        S2  the final <mp>field.tec and <ip>field.tec byte-identical but the line of the output number
        S3  IGLOO's files of the same coupling step (the map) byte-identical, every kind; an euler<fam> pair is
            skipped when a's file is absent (a write of an earlier IGLOO cycle), never when only b's is
        S4  the numbered solutions of a and b of the same iteration byte-identical but the line of the output number
  bytes <a> <b> --upto N             O1  numbered files 1..N of MOSE (field, diagnostic; wall when either run wrote
                                         one) and ICE (field, residuals)
                                     byte-identical, whole files (the solvers' own outputs against hydra's)
  off <dir> --sweeps N --igloo tag,... [--writes W] [--disk TAG]
        N1  IGLOO's sweeps in the log: N, as many writing as tags (or W), the last one (the sweep before the re-read
            that switched IGLOO off) writing
        N2  IGLOO's files: the tags of every kind exactly --igloo
        N3  the end-of-run notice of the last sweep's tag: one, naming TAG (--disk), or none (no --disk)
        N4  no notice of a last sweep that is not on disk
  igloo-same <a> <b>
        R1  every IGLOO file of a (every kind and tag) is in b, byte for byte
  dtime <dir> --dtime D              T1  MOSE's and ICE's numbered solutions at exactly the MOSE iterations whose step
                                     crossed a multiple of D (the times of <mp>residual-history.dat), the last
                                     iteration of the run excepted (its end-of-run output); T0 non-vacuity
Prefixes: --mp gas- --ip partE- --gp partL- (defaults)."""
import argparse
import glob
import os
import re
import sys

npass = nfail = 0


def claim(ok, text):
    global npass, nfail
    if ok:
        npass += 1
    else:
        nfail += 1
    print('%s  %s' % ('PASS' if ok else 'FAIL', text))


def aux(path, key):
    """The value of DATASETAUXDATA <key> in a Tecplot file (None when absent)."""
    try:
        with open(path, errors='replace') as f:
            for line in f:
                m = re.search(r'DATASETAUXDATA\s+%s\s*=\s*"\s*([^"]*?)\s*"' % key, line)
                if m:
                    return m.group(1)
    except OSError:
        return None
    return None


def as_int(v):
    try:
        return int(float(v))
    except (TypeError, ValueError):
        return None


def pairs(text):
    out = {}
    for p in (text or '').split(','):
        if p.strip():
            n, it = p.split(':')
            out[int(n)] = int(it)
    return out


def numbered(out, stem, ext='.tec'):
    """{n: path} of out/<stem><n><ext>."""
    res = {}
    for f in glob.glob(os.path.join(glob.escape(out), glob.escape(stem) + '[0-9]*' + ext)):
        t = os.path.basename(f)[len(stem):-len(ext)]
        if t.isdigit():
            res[int(t)] = f
    return res


KINDS = ('outloc-', 'trajectories-', 'scatter-', 'planes-', 'snapshot-', 'injection-', 'source', 'euler', 'wall')
TAG = re.compile(r'^(.*?)((?:-step\d+|-sweep\d+|-\d+)?)(\.[A-Za-z0-9]+)$')


def igloo_sets(out, gp):
    """{kind: set of tags} of IGLOO's files out/<gp>*: the kind is the name without its tag."""
    kinds = {}
    for f in glob.glob(os.path.join(glob.escape(out), glob.escape(gp) + '*')):
        b = os.path.basename(f)
        if not b[len(gp):].startswith(KINDS):
            continue
        m = TAG.match(b)
        if not m:
            continue
        kinds.setdefault(m.group(1) + m.group(3), set()).add(m.group(2))
    return kinds


def without(path, key):
    with open(path, 'rb') as f:
        return [l for l in f.read().split(b'\n') if key.encode() not in l]


def files(a):
    out = os.path.join(a.dir, 'OUTPUT')
    log = os.path.join(a.dir, 'run.log')
    for who, prefix, key, ext2, want in (('MOSE', a.mp, 'MOSE', 'diagnostic', pairs(a.mose)),
                                        ('ICE', a.ip, 'ICE', 'residuals', pairs(a.ice))):
        got = numbered(out, prefix + 'field')
        if a.overwrite:
            claim(not got and os.path.exists(os.path.join(out, prefix + 'field.tec')),
                  'F1%s %s: sol-overwrite = true, no numbered field (%d found), %sfield.tec written'
                  % ('' if who == 'MOSE' else 'i', who, len(got), prefix))
            continue
        claim(sorted(got) == sorted(want), 'F1%s %s numbered solutions %s, expected %s'
              % ('' if who == 'MOSE' else 'i', who, sorted(got), sorted(want)))
        bad = []
        for n, it in sorted(want.items()):
            if n in got:
                gi, gn = as_int(aux(got[n], key + '_ITERATION')), as_int(aux(got[n], key + '_OUTPUT_NUMBER'))
                if gi != it or gn != n:
                    bad.append('%d: iteration %s output number %s' % (n, gi, gn))
        claim(not bad and set(got) == set(want), 'F1%s %s: each at its iteration %s%s'
              % ('' if who == 'MOSE' else 'i', who, [want[n] for n in sorted(want)], ('; ' + '; '.join(bad)) if bad else ''))
        if a.steady:
            dg = numbered(out, prefix + ext2)
            claim(sorted(dg) == sorted(want), 'F1%s %s %s<n>.tec of the same outputs: %s'
                  % ('' if who == 'MOSE' else 'i', who, ext2, sorted(dg)))
    if a.igloo is not None:
        want = set('' if t in ("''", '""') else t for t in a.igloo.split(',')) if a.igloo else set()
        kinds = igloo_sets(out, a.gp)
        claim(any('outloc' in k for k in kinds) and any('source' in k or 'euler' in k for k in kinds),
              'F2 IGLOO kinds found: %s' % sorted(kinds))
        # euler<fam>: written by the sweeps of the last cycle with IGLOO only when the earlier ones are sources
        # (Set_IGLOO_Switches; write_outfield); a leg with euler cycles would need the mirror rule for source
        last = set('' if t in ("''", '""') else t for t in a.igloo_last.split(',')) if a.igloo_last else want
        bad = {k: sorted(v) for k, v in kinds.items()
               if v != (last if k[len(a.gp):].startswith('euler') else want)}
        claim(not bad, 'F2 IGLOO tags of every kind = %s, of euler<fam> %s%s'
              % (sorted(want), sorted(last), ('; differ: %s' % bad) if bad else ''))
        claim(not any(t.startswith('-sweep') for v in kinds.values() for t in v), 'F2 no -sweep<N> file')
        txt = open(log, errors='replace').read() if os.path.exists(log) else ''
        nw = txt.count(' [IGLOO] this sweep writes its files')
        nn = txt.count(' [IGLOO] this sweep writes no particle or grid file')
        writes = a.writes or len(a.igloo.split(','))
        claim(nw == writes and nw + nn == a.sweeps,
              'F3 IGLOO notices: %d writing, %d not, of %d sweeps (expected %d writing)' % (nw, nn, a.sweeps, writes))
    if a.hydra_writes is not None:
        txt = open(log, errors='replace').read() if os.path.exists(log) else ''
        n = txt.count('... writing [HYDRA-IO] solution')
        claim(n == a.hydra_writes, "F4 hydra's common outputs of MOSE and ICE in the log: %d (expected %d)"
              % (n, a.hydra_writes))
    if a.every:
        txt = open(log, errors='replace').read() if os.path.exists(log) else ''
        claim('every %d coupling steps of the run ([HYDRA-IO] sol-dcoupling)' % a.every in txt,
              'F3 Outputs line of sol-dcoupling = %d in the Coupling section' % a.every)


def same(a):
    oa, ob = os.path.join(a.a, 'OUTPUT'), os.path.join(a.b, 'OUTPUT')
    for prefix in (a.mp, a.ip):
        h = prefix + 'residual-history.dat'
        pa, pb = os.path.join(oa, h), os.path.join(ob, h)
        claim(os.path.exists(pa) and os.path.exists(pb) and open(pa, 'rb').read() == open(pb, 'rb').read(),
              'S1 %s byte-identical' % h)
    for prefix, key in ((a.mp, 'MOSE_OUTPUT_NUMBER'), (a.ip, 'ICE_OUTPUT_NUMBER')):
        f = prefix + 'field.tec'
        pa, pb = os.path.join(oa, f), os.path.join(ob, f)
        ok = os.path.exists(pa) and os.path.exists(pb) and without(pa, key) == without(pb, key)
        claim(ok, 'S2 final %s byte-identical but the %s line' % (f, key))
    ka, kb = igloo_sets(oa, a.gp), igloo_sets(ob, a.gp)
    m = [p.split('=') for p in a.map.split(',')] if a.map else []
    bad, n = [], 0
    for kind in sorted(set(ka) & set(kb)):
        stem, ext = kind[:kind.rindex('.')], kind[kind.rindex('.'):]
        for ta, tb in m:
            fa, fb = os.path.join(oa, stem + ta + ext), os.path.join(ob, stem + tb + ext)
            if kind[len(a.gp):].startswith('euler') and not os.path.exists(fa):
                continue   # a write of an earlier IGLOO cycle has no Eulerian field (F2 checks which exist)
            n += 1
            if not (os.path.exists(fa) and os.path.exists(fb) and open(fa, 'rb').read() == open(fb, 'rb').read()):
                bad.append('%s%s%s' % (stem, ta or "''", ext))
    claim(n > 0 and not bad, 'S3 IGLOO files of the same coupling step byte-identical: %d pairs%s'
          % (n, ('; differ: %s' % bad[:4]) if bad else ''))
    for prefix, key, it in ((a.mp, 'MOSE_OUTPUT_NUMBER', 'MOSE_ITERATION'), (a.ip, 'ICE_OUTPUT_NUMBER', 'ICE_ITERATION')):
        na, nb = numbered(oa, prefix + 'field'), numbered(ob, prefix + 'field')
        ib = {as_int(aux(f, it)): f for f in nb.values()}
        common = [(f, ib[as_int(aux(f, it))]) for f in na.values() if as_int(aux(f, it)) in ib]
        bad = [os.path.basename(x) for x, y in common if without(x, key) != without(y, key)]
        claim(na and len(common) == len(na) and not bad, 'S4 %s numbered solutions of the same iteration: %d of %d paired%s'
              % (prefix, len(common), len(na), ('; differ: %s' % bad[:4]) if bad else ''))


def bytes_(a):
    oa, ob = os.path.join(a.a, 'OUTPUT'), os.path.join(a.b, 'OUTPUT')
    stems = [a.mp + 'field', a.mp + 'diagnostic', a.ip + 'field', a.ip + 'residuals']
    # MOSE's wall file of each output, when the deck has a wall (none of this case's decks has one at b9e1be1)
    if numbered(oa, a.mp + 'wall') or numbered(ob, a.mp + 'wall'):
        stems.append(a.mp + 'wall')
    for stem in stems:
        na, nb = numbered(oa, stem), numbered(ob, stem)
        rng = range(1, a.upto + 1)
        miss = [n for n in rng if n not in na or n not in nb]
        bad = [n for n in rng if n in na and n in nb and open(na[n], 'rb').read() != open(nb[n], 'rb').read()]
        claim(not miss and not bad, 'O1 %s<n>.tec, n = 1..%d, byte-identical: %d missing, %d differ%s'
              % (stem, a.upto, len(miss), len(bad), (' (first %d)' % (miss + bad)[0]) if miss or bad else ''))


def off(a):
    out = os.path.join(a.dir, 'OUTPUT')
    log = os.path.join(a.dir, 'run.log')
    txt = open(log, errors='replace').read() if os.path.exists(log) else ''
    want = set('' if t in ("''", '""') else t for t in a.igloo.split(',')) if a.igloo else set()
    sweeps = [l for l in txt.split('\n') if l.startswith(' [IGLOO] this sweep writes')]
    nw = sum(1 for l in sweeps if l.startswith(' [IGLOO] this sweep writes its files'))
    writes = a.writes or len(want)
    claim(len(sweeps) == a.sweeps and nw == writes and sweeps and 'writes its files' in sweeps[-1],
          'N1 IGLOO sweeps %d (expected %d), %d writing (expected %d), the last (before the re-read) writing'
          % (len(sweeps), a.sweeps, nw, writes))
    kinds = igloo_sets(out, a.gp)
    bad = {k: sorted(v) for k, v in kinds.items() if v != want}
    claim(not bad and (kinds or not want), 'N2 IGLOO files: tags %s of every kind (%d kinds)%s'
          % (sorted(want), len(kinds), ('; differ: %s' % bad) if bad else ''))
    notes = [l.rstrip() for l in txt.split('\n') if l.startswith(" [MI2] IGLOO's files of its last sweep carry")]
    if a.disk:
        ok = len(notes) == 1 and ('carry the tag "%s"' % a.disk) in notes[0]
    else:
        ok = not notes
    claim(ok, 'N3 the notice of the last sweep\'s tag: %s (expected %s)' % (notes if notes else 'none',
                                                                          a.disk or 'none'))
    claim("[MI2] IGLOO's last sweep (coupling step" not in txt, 'N4 no notice of a last sweep not on disk')


def igloo_same(a):
    oa, ob = os.path.join(a.a, 'OUTPUT'), os.path.join(a.b, 'OUTPUT')
    names = sorted(os.path.basename(f) for f in glob.glob(os.path.join(glob.escape(oa), glob.escape(a.gp) + '*'))
                   if os.path.basename(f)[len(a.gp):].startswith(KINDS))
    bad = [n for n in names if not (os.path.exists(os.path.join(ob, n))
                                    and open(os.path.join(oa, n), 'rb').read() == open(os.path.join(ob, n), 'rb').read())]
    claim(names and not bad, 'R1 IGLOO files of %s in %s, byte for byte: %d files%s'
          % (os.path.basename(a.a), os.path.basename(a.b), len(names), ('; differ or missing: %s' % bad[:4]) if bad else ''))


def dtime(a):
    out = os.path.join(a.dir, 'OUTPUT')
    rows = []
    for line in open(os.path.join(out, a.mp + 'residual-history.dat'), errors='replace'):
        f = line.split()
        if len(f) >= 2 and re.match(r'^\d+$', f[0]):
            rows.append((int(f[0]), float(f[1].replace('D', 'E'))))
    due, margin, t0 = [], 1.0, 0.0
    # the run's last iteration writes MOSE's and ICE's end-of-run output, not a numbered one of hydra's
    for it, t in rows[:-1]:
        if int(t / a.dtime) > int(t0 / a.dtime):
            due.append(it)
        margin = min(margin, abs(t / a.dtime - round(t / a.dtime)))
        t0 = t
    claim(len(due) >= 3 and margin > 1e-6, 'T0 %d iterations of %d rows cross a multiple of %g s (closest %.2e of one '
          'from a multiple)' % (len(due), len(rows), a.dtime, margin))
    for prefix, key in ((a.mp, 'MOSE_ITERATION'), (a.ip, 'ICE_ITERATION')):
        got = sorted(as_int(aux(f, key)) for f in numbered(out, prefix + 'field').values())
        claim(got == due, 'T1 %sfield<n>.tec at %s, expected %s' % (prefix, got, due))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('mode')
    p.add_argument('dir')
    p.add_argument('b', nargs='?')
    p.add_argument('--mose'); p.add_argument('--ice'); p.add_argument('--igloo'); p.add_argument('--igloo-last')
    for k in ('--sweeps', '--writes', '--every', '--upto'):
        p.add_argument(k, type=int, default=0)
    p.add_argument('--steady', action='store_true'); p.add_argument('--overwrite', action='store_true')
    p.add_argument('--map'); p.add_argument('--dtime', type=float); p.add_argument('--disk')
    p.add_argument('--hydra-writes', type=int)
    p.add_argument('--mp', default='gas-'); p.add_argument('--ip', default='partE-'); p.add_argument('--gp', default='partL-')
    a = p.parse_args()
    if a.mode == 'files':
        files(a)
    elif a.mode in ('same', 'bytes', 'igloo-same'):
        a.a = a.dir
        {'same': same, 'bytes': bytes_, 'igloo-same': igloo_same}[a.mode](a)
    elif a.mode == 'dtime':
        dtime(a)
    elif a.mode == 'off':
        off(a)
    else:
        sys.exit('judge.py: unknown mode %s' % a.mode)
    print('== judge.py %s: %d passed, %d failed' % (a.mode, npass, nfail))
    sys.exit(1 if nfail else 0)


if __name__ == '__main__':
    main()
