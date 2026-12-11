"""time-order.py <run-dir> <scheme>: the wall temperature of the runs <scheme>-1, -2, -4, -8 of time-order.sh, the
differences of successive runs (max over the wall) and their ratios, which tend to 2^p for a scheme of order p."""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from validate import read_tec_wall  # noqa: E402

out, scheme = sys.argv[1], sys.argv[2]
Tw = [np.asarray(read_tec_wall('%s/%s-%d/OUTPUT/hydra-wall.tec' % (out, scheme, n))['Tw']) for n in (1, 2, 4, 8)]
d = [np.max(np.abs(a - b)) for a, b in zip(Tw, Tw[1:])]
print('%-5s wall temperature, differences of successive runs: %s' % (scheme, '  '.join('%.3e' % x for x in d)))
print('      ratios: %s' % '  '.join('%.2f' % (a / b) for a, b in zip(d, d[1:])))
