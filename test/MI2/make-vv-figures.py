#!/usr/bin/env python3
"""The figures of the hydra-MI2 pages of Verification & Validation (docs/vv/mi2-*.md), in the theme of
test/make-vv-figures.py (transparent, currentColor: they follow the light/dark toggle).

  make-vv-figures.py                                      the figures, from the frozen data below
  make-vv-figures.py --freeze IGLOO=<run> ICE=<run> both=<run>
                                                          freeze the gas Mach profiles of the three JPL runs
                                                          (validation/check_jpl.sh leaves them in its scratch root)

Sources
  validation/jpl-mach-profiles.dat           axis and wall Mach number of the three JPL runs (frozen with --freeze)
  validation/JPL-Lagrangian-20micron/JPL_chang.dat   Chang, Hourng & Chien (1996), Fig. 11
  validation/vortex-cloud/reference/vortex-3way-profile.svg   written by vortex-cloud/compare.py --reference
"""
import importlib.util
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
VAL = os.path.join(HERE, 'validation')
PROFILES = os.path.join(VAL, 'jpl-mach-profiles.dat')
CHANG = os.path.join(VAL, 'JPL-Lagrangian-20micron', 'JPL_chang.dat')
CASES = (('IGLOO', 'IGLOO alone (Lagrangian)'), ('ICE', 'ICE alone (Eulerian)'), ('both', 'ICE and IGLOO, half each'))

sys.path.insert(0, VAL)
import jpl_chang  # noqa: E402  (the gate: the same rows, reader and definitions)


def freeze(runs):
    """Write the axis and wall rows of each run: label, row, X, M."""
    with open(PROFILES, 'w') as f:
        f.write('# gas Mach number along the axis and the wall cell rows of the JPL runs (jpl_chang.mach_row)\n')
        f.write('# frozen by test/MI2/make-vv-figures.py --freeze from: %s\n'
                % ' '.join('%s=%s' % (lab, os.path.basename(os.path.normpath(p))) for lab, p in runs))
        f.write('# label row X M\n')
        for lab, path in runs:
            field = jpl_chang.read_cc(jpl_chang.gas_field_path(path))
            for row, j, _ in jpl_chang.ROWS:
                X, M = jpl_chang.mach_row(field, j)
                for x, m in zip(X, M):
                    f.write('%s %s %.8e %.8e\n' % (lab, row, x, m))
    print('  wrote %s' % os.path.relpath(PROFILES, HERE))


def load_profiles():
    rows = {}
    for line in open(PROFILES):
        if line.startswith('#') or not line.strip():
            continue
        lab, row, x, m = line.split()
        rows.setdefault((lab, row), []).append((float(x), float(m)))
    return {k: np.array(v).T for k, v in rows.items()}


def theme_module():
    """test/make-vv-figures.py: its palette, matplotlib settings, theme_svg and save."""
    spec = importlib.util.spec_from_file_location('hydra_vv', os.path.join(HERE, '..', 'make-vv-figures.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def fig_jpl(vv):
    plt = vv.plt
    prof = load_profiles()
    colors = {'IGLOO': '#5c6bc0', 'ICE': '#ff7043', 'both': '#26c6da'}
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 3.8), sharey=True)
    for ax, (row, _, Z) in zip(axes, jpl_chang.ROWS):
        for kind, style, label in (('OG', ':', 'Chang: gas alone'), ('MPS', '--', 'Chang: 2 µm alumina'),
                                   ('MPL', '-', 'Chang: 20 µm alumina')):
            xr, mr = jpl_chang.chang_zone(CHANG, 'Chang %s %s' % (kind, Z))
            ax.plot(xr, mr, style, color=vv.THEME, lw=1.6 if kind == 'MPL' else 1.0,
                    alpha=0.8 if kind == 'MPL' else 0.5, label=label)
        for lab, label in CASES:
            X, M = prof[lab, row]
            s = X > -1.6
            ax.plot(X[s], M[s], color=colors[lab], lw=1.4, label='hydra-MI2: ' + label)
        ax.set_title('Axis' if row == 'axis' else 'Wall', fontsize=11, pad=8)
        ax.set_xlabel('X = (x - x*) / D*', fontsize=10)
        ax.grid(True, color=vv.THEME, alpha=0.15, linewidth=0.7)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
    axes[0].set_ylabel('gas Mach number', fontsize=10)
    axes[1].legend(frameon=False, fontsize=8, loc='lower right')
    fig.tight_layout()
    vv.OUT = os.path.normpath(os.path.join(HERE, '..', '..', 'docs', 'vv', 'images'))
    vv.save(fig, 'jpl-nozzle-mach.svg')


def fig_vortex(vv):
    """vortex-cloud's density profile, its colours kept, its black made currentColor (the text is drawn as paths,
    which take the inherited fill)."""
    src = os.path.join(VAL, 'vortex-cloud', 'reference', 'vortex-3way-profile.svg')
    svg = open(src).read()
    svg = svg.replace('stroke:#000000', 'stroke:currentColor').replace('stroke:#303030', 'stroke:currentColor')
    svg = svg.replace('fill:#303030', 'fill:currentColor').replace('fill:#ffffff', 'fill:none')
    svg = re.sub(r'<svg ', '<svg fill="currentColor" ', svg, count=1)
    svg = re.sub(r'<\?xml[^>]*>\s*<!DOCTYPE[^>]*>\s*', '', svg)
    out = os.path.normpath(os.path.join(HERE, '..', '..', 'docs', 'vv', 'images', 'vortex-cloud-profile.svg'))
    open(out, 'w').write(svg)
    print('  wrote %s' % os.path.relpath(out, os.path.join(HERE, '..', '..')))


if __name__ == '__main__':
    if '--freeze' in sys.argv:
        freeze([tuple(a.split('=', 1)) for a in sys.argv[sys.argv.index('--freeze') + 1:]])
        sys.exit(0)
    print('Regenerating the hydra-MI2 V&V figures')
    vv = theme_module()
    fig_jpl(vv)
    fig_vortex(vv)
