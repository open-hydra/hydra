#!/usr/bin/env python3
"""fas.py <run-dir> [k ...]: the runs of fas.sh against the frozen single-level references (../reference): the coupling
steps each took (the last row of its fluid residual history) and max |Tw - Tw_ref| over the wall cells."""
import importlib.util
import os
import sys
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('validate', os.path.join(here, '..', 'validate.py'))
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)
out = sys.argv[1]
for k in sys.argv[2:] or ['40', '400', '4000']:
    d = os.path.join(out, 'ks_kf_' + k, 'OUTPUT')
    try:
        steps = int(open(os.path.join(d, 'fluid-residual-history.dat')).read().splitlines()[-1].split()[0])
        a = v.read_tec_wall(os.path.join(d, 'hydra-wall.tec'))
    except (OSError, IndexError, ValueError):
        print('ks_kf_%s: no complete run output in %s' % (k, d))
        continue
    b = v.read_tec_wall(os.path.join(here, '..', 'reference', 'ks_kf_%s_wall.tec' % k))
    if len(a['x']) != len(b['x']) or np.abs(a['x'] - b['x']).max() > 1e-12:
        print('ks_kf_%s: different wall cells' % k)
        continue
    print('ks_kf_%-4s steps %7d   max |Tw - Tw_ref| %.2e K' % (k, steps, np.abs(a['Tw'] - b['Tw']).max()))
