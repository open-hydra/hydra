#!/usr/bin/env python3
"""cut-ch: cut-al's deck with ch-gas-igloo's gas -> IGLOO channel, on the cut-overlap mesh.

  check.py <run>   (run directory: input.ini, INPUT/, MESH/, run.log)

  C3  the set-up counts 45 cut cells (30 merged in pairs) and 55 retired over the bounding box's volume (1e-12)
  H0  each stream is born in a whole cell of Block2 (5 mm cells from the origin) merged in a pair (its holder: of the
      pair's two cells the one of the lower (k, j, i), MOSE's; INPUT/partL-cut.txt), and a cut cell holds one of the
      pairs
  H1  the books against IGLOO's count: every block whose channel-igloo line moves mass has moved + short equal to it
      (TOL_IGLOO): the books divide what IGLOO returns at a holder by the pair's volume and multiply it back by the same
  H2  the offer is the pair's: once IGLOO absorbs, every block's channel-igloo is R times the volume of the streams'
      pairs (TOL_OFFER; the parcels absorb all but 7.3e-5 of the offer with ifx 2023.1, 7.2e-5 with gfortran 13,
      ch-gas-igloo's four streams on one block all but 1.0e-4), not of their holders alone (0.58 of it)
  H3  the paths stay in the cell they start in: every sweep's end of every residue parcel (OUTPUT/partL-outloc-AL2O3(L)
      [-sweep<n>].dat) lies in its stream's cell, and IGLOO's cut-overlap counters count no entry into the owner
  G1  IGLOO's cut-overlap counters are printed and lose no parcel at a 106 facelet
(ch-gas-igloo/check.py judges the channel's balances: check.sh runs it on the run as it is.)"""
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
TOL_IGLOO = 1e-12
TOL_OFFER = 1e-3
H_CUT = 0.005           # Block2's cells (ice-exchange's mesh: 20 cells of 5 mm from the origin)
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
    vpair, vhold, cut_holders, born = 0.0, 0.0, 0, []
    for x, y in zip(xs, ys):
        c = (2, int(x / H_CUT) + 1, int(y / H_CUT) + 1, 1)
        born.append(c[1:3])
        cls, g, _ = cells.get(c, (None, 0, 0.0))
        pair = sorted((q for q, v in cells.items() if g > 0 and v[1] == g), key=lambda q: (q[3], q[2], q[1]))
        m.claim(cls == 0 and len(pair) == 2,
                'H0 the stream at (%g, %g) is born in Block2\'s whole cell (%d,%d) of merged pair %d %s, held by %s '
                '(class %s)' % (x, y, c[1], c[2], g, [q[1:3] for q in pair], pair[0][1:3] if pair else '-',
                         cells[pair[0]][0] if pair else '-'))
        vpair += sum(cells[q][2] for q in pair)
        vhold += cells[pair[0]][2] if pair else 0.0
        cut_holders += bool(pair) and cells[pair[0]][0] == 1
    m.claim(cut_holders >= 1, 'H0 %d of the streams\' pairs held by a cut cell' % cut_holders)

    pairs = m.igloo_books(txt, 'cond')
    live = [(b, g) for b, g in pairs if g != 0.0]
    worst = max((abs(b - g) / abs(g) for b, g in live), default=float('inf'))
    ratio = [b / g for b, g in live]
    m.claim(len(live) >= 3 and worst <= TOL_IGLOO,
            'H1 the books vs IGLOO\'s count: %d of %d blocks move mass; (moved + short) / channel-igloo %s .. %s, '
            'worst %.2e (tol %.0e)' % (len(live), len(pairs), ('%.6f' % min(ratio)) if ratio else '-',
                                 ('%.6f' % max(ratio)) if ratio else '-', worst, TOL_IGLOO))

    R = float(ini['MI2-Channels']['cond'].split('rate=')[1].split()[0])
    k = next((q for q, (b, g) in enumerate(pairs) if g != 0.0), len(pairs))
    full = [g for b, g in pairs[k + 1:]]
    dev = max((abs(g / (R * vpair) - 1.0) for g in full), default=float('inf'))
    m.claim(len(full) >= 3 and dev <= TOL_OFFER,
            'H2 the offer is the pair\'s: %d blocks absorb %s .. %s kg/s vs R V_pairs %.9e (R V_holders %.9e), '
            'worst %.2e (tol %.0e)' % (len(full), ('%.9e' % min(full)) if full else '-',
                                       ('%.9e' % max(full)) if full else '-', R * vpair, R * vhold, dev, TOL_OFFER))

    away = []
    files = sorted(f for f in os.listdir(run + '/OUTPUT') if f.startswith('partL-outloc-AL2O3(L)'))
    for f in files:
        rows = [l.split() for l in open(run + '/OUTPUT/' + f) if re.match(r'\s*[0-9.-]', l)]
        for r in rows:
            q = int(r[8]) - 1
            at = (int(float(r[0]) / H_CUT) + 1, int(float(r[1]) / H_CUT) + 1)
            if q >= len(born) or at != born[q]:
                away.append((f, r[8], at))
    cnt = [tuple(int(x) for x in c) for c in COUNTERS.findall(txt)]
    m.claim(len(files) >= 3 and not away and len(cnt) > 0 and all(c[0] == 0 for c in cnt),
            'H3 the residues end in their streams\' cells in %d outloc files (away: %s); entries into the owner %s'
            % (len(files), away[:3] or 'none', sorted(set(c[0] for c in cnt))))
    m.claim(len(cnt) > 0 and all(c[3] == 0 for c in cnt),
            'G1 IGLOO\'s cut-overlap counters: %d line(s), lost at a 106 facelet %s' % (len(cnt),
                                                                                     sorted(set(c[3] for c in cnt))))


if __name__ == '__main__':
    try:
        main(os.path.abspath(sys.argv[1]))
    except SystemExit:
        raise
    except Exception as e:
        m.claim(False, 'check.py could not evaluate the run: %s: %s' % (type(e).__name__, e))
    m.done('cut-ch')
