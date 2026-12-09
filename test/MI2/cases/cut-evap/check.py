#!/usr/bin/env python3
"""cut-evap: igloo-evap's drops on the cut-overlap box of cut-gas, against the one-block twin.

  check.py <run> <twin>   (run directories: input.ini, INPUT/, MESH/, run.log)

The twin is igloo-evap's case with the run's input.ini (the same streams and schedule). The first cycle is IGLOO's
first sweep on the initial gas, uniform at rest in both: a parcel's history does not depend on the cells it crosses,
so the sources of that sweep are the twin's.
  C1  the first igloo-to-gas line (the sources of IGLOO's first sweep): the force, the energy and the mass rates
      equal the twin's (1e-12)
  C2  the gas energy at the first step's start equals the twin's (1e-12)
  C3  the set-up counts 20 cut cells (20 merged in pairs) and 60 retired over the bounding box's volume (1e-12)
  G1  IGLOO runs at gas-order 1 (its scheme on a cut mesh); its cut-overlap counters are printed and lose no parcel at
      a 106 facelet
(igloo-evap/check.py judges the run's balances: check.sh runs it on the run as it is.)"""
import importlib.util
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', '..'))
import mi2check as m                      # noqa: E402

_spec = importlib.util.spec_from_file_location('cut_ice_check', os.path.join(here, '..', 'cut-ice', 'check.py'))
ci = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ci)

TOL_TWIN = 1e-12
COUNTERS = re.compile(r'\[IGLOO\] cut-overlap: (\d+) entries into an owner block, (\d+) exits from it, (\d+) parcels '
                      r'located in a retired cell or handed to H at a 106 facelet, (\d+) lost at a 106 facelet')


def first_sources(txt):
    """The first coupling step whose igloo-to-gas line hands a mass."""
    return next(s for s in m.report(txt) if 'M' in s and s['M'] != 0.0)


def main(run, twin):
    txt, txt_t = m.read_log(run + '/run.log'), m.read_log(twin + '/run.log')
    s, st = first_sources(txt), first_sources(txt_t)
    print('      first sources: cycle %d step %d (twin: cycle %d step %d)' % (s['cycle'], s['step'], st['cycle'],
                                                                          st['step']))
    for c in range(3):
        m.judge('C1 twin', s['F'][c], st['F'][c], TOL_TWIN, 'IGLOO\'s force %s vs the twin\'s' % 'xyz'[c],
                scale=max(abs(st['F'][0]), abs(st['F'][1]), abs(st['F'][2])))
    m.judge('C1 twin', s['Q'], st['Q'], TOL_TWIN, 'IGLOO\'s energy rate vs the twin\'s')
    m.judge('C1 twin', s['M'], st['M'], TOL_TWIN, 'IGLOO\'s mass rate vs the twin\'s')
    e0 = next(x['E0'] for x in m.report(txt) if 'E0' in x)
    e0t = next(x['E0'] for x in m.report(txt_t) if 'E0' in x)
    m.judge('C2 twin', e0, e0t, TOL_TWIN, 'the gas energy at the first step\'s start vs the twin\'s')

    nv = ci.notice_volume(txt)
    m.claim(nv is not None and nv[:3] == (20, 20, 60),
            'C3 the set-up counts %s cut cells (merged in pairs), retired cells: 20 (20), 60 expected'
            % ('%d (%d), %d' % nv[:3] if nv else 'no'))
    m.judge('C3 volume', nv[3] if nv else 0.0, ci.bbox(run), TOL_TWIN, 'the coupler\'s volume vs the bounding box')

    ini = m.read_ini(run + '/input.ini')
    order = ini['IGLOO-Numerics'].get('gas-order', '2').split(';')[0].strip()
    m.claim(order == '1', 'G1 [IGLOO-Numerics] gas-order = %s (1 on a cut mesh)' % order)
    cnt = [tuple(int(x) for x in c) for c in COUNTERS.findall(txt)]
    m.claim(len(cnt) > 0 and all(c[3] == 0 for c in cnt),
            'G1 IGLOO\'s cut-overlap counters: %d line(s), lost at a 106 facelet %s; the last: %s entries, %s exits, '
            '%s located in a retired cell or handed to H' % (len(cnt), sorted(set(c[3] for c in cnt)),
                                                            *(cnt[-1][:3] if cnt else ('-', '-', '-'))))


if __name__ == '__main__':
    try:
        main(*[os.path.abspath(a) for a in sys.argv[1:3]])
    except SystemExit:
        raise
    except Exception as e:
        m.claim(False, 'check.py could not evaluate the run: %s: %s' % (type(e).__name__, e))
    m.done('cut-evap')
