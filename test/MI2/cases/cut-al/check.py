#!/usr/bin/env python3
"""cut-al: igloo-al on a cut-overlap mesh (igloo-al's box, periodic in x, around an interior owner).

  check.py <run>   (run directory: input.ini, INPUT/, MESH/, OUTPUT/, run.log)

  C3  the set-up counts 45 cut cells (30 merged in pairs) and 55 retired over the bounding box's volume (1e-12)
  A1  each stream is born in a cell of Block2 (5 mm cells from the origin) that holds a merged pair: of the pair's two
      cells the one of the lower (k, j, i), MOSE's holder (INPUT/partL-cut.txt, IGLOO's phase)
  A2  ICE's alumina (family 1 of OUTPUT/partE-field.tec, each cell counted once): IN_PAIRS of it at least lies in the
      members of merged pairs (IGLOO's mollifier, 8 binomial passes, spreads what the drops generate over the cells
      around them; measured 0.238 with ifx 2023.1 and gfortran 13; the bound is half of it), so that K1 and K6 judge
      the pairs' hand-off
  G1  IGLOO runs at gas-order 1 (its scheme on a cut mesh); its cut-overlap counters are printed and lose no parcel at
      a 106 facelet
(igloo-al/check.py judges the run's closed forms: check.sh runs it on the run as it is.)"""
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

TOL_BOX = 1e-12
H_CUT = 0.005           # Block2's cells (ice-exchange's mesh: 20 cells of 5 mm from the origin)
IN_PAIRS = 0.12
COUNTERS = re.compile(r'\[IGLOO\] cut-overlap: (\d+) entries into an owner block, (\d+) exits from it, (\d+) parcels '
                      r'located in a retired cell or handed to H at a 106 facelet, (\d+) lost at a 106 facelet')


def main(run):
    txt = m.read_log(run + '/run.log')
    ini = m.read_ini(run + '/input.ini')

    nv = ci.notice_volume(txt)
    m.claim(nv is not None and nv[:3] == ci.MOMENTUM_COUNTS,
            'C3 the set-up counts %s cut cells (merged in pairs), retired cells: %d (%d), %d expected'
            % (('%d (%d), %d' % nv[:3]) if nv else 'no', *ci.MOMENTUM_COUNTS))
    m.judge('C3 volume', nv[3] if nv else 0.0, ci.bbox(run), TOL_BOX, 'the coupler\'s volume vs the bounding box')

    cells = m.cut_cells(run + '/INPUT/partL-cut.txt')
    xs, ys = [[float(v) for v in ini['IGLOO-BC'][k].split()] for k in 'xy']
    for x, y in zip(xs, ys):
        c = (2, int(x / H_CUT) + 1, int(y / H_CUT) + 1, 1)
        cls, g, _ = cells.get(c, (None, 0, 0.0))
        pair = sorted((q for q, v in cells.items() if g > 0 and v[1] == g), key=lambda q: (q[3], q[2], q[1]))
        m.claim(len(pair) == 2 and pair[0] == c,
                'A1 the stream at (%g, %g) is born in Block2\'s cell (%d,%d): class %s, the holder of merged pair %d %s'
                % (x, y, c[1], c[2], cls, g, [q[1:3] for q in pair]))
    members = [c for c, v in cells.items() if v[1] > 0]

    path = run + '/OUTPUT/partE-field.tec'
    cols, vol = m.field(path)
    at = {c: q for q, c in enumerate(m.field_cells(path))}
    r = cols['rho_p1']
    total = sum(a * v for a, v in zip(r, vol))
    inpairs = sum(r[at[c]] * vol[at[c]] for c in members)
    m.claim(total > 0.0 and inpairs >= IN_PAIRS * total,
            'A2 ICE\'s alumina in merged pairs: %.6e of %.6e kg (%.6f; %.2f at least)'
            % (inpairs, total, inpairs / total if total > 0.0 else 0.0, IN_PAIRS))

    order = ini['IGLOO-Numerics'].get('gas-order', '2').split(';')[0].strip()
    m.claim(order == '1', 'G1 [IGLOO-Numerics] gas-order = %s (1 on a cut mesh)' % order)
    cnt = [tuple(int(x) for x in c) for c in COUNTERS.findall(txt)]
    m.claim(len(cnt) > 0 and all(c[3] == 0 for c in cnt),
            'G1 IGLOO\'s cut-overlap counters: %d line(s), lost at a 106 facelet %s; the last: %s entries, %s exits, '
            '%s located in a retired cell or handed to H' % (len(cnt), sorted(set(c[3] for c in cnt)),
                                                            *(cnt[-1][:3] if cnt else ('-', '-', '-'))))


if __name__ == '__main__':
    try:
        main(os.path.abspath(sys.argv[1]))
    except SystemExit:
        raise
    except Exception as e:
        m.claim(False, 'check.py could not evaluate the run: %s: %s' % (type(e).__name__, e))
    m.done('cut-al')
