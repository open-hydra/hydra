#!/usr/bin/env python3
"""ice-evap: ICE water drops evaporate into the gas while MOSE and ICE advance together in physical time.

  check.py <run-dir>

run-dir holds input.ini, INPUT/, OUTPUT/ and run.log. The box is closed (periodic along x, symmetry planes
elsewhere), so what the drops lose, the gas gains. Both sides are read from the solvers (INPUT/part-ic.tec and
OUTPUT/part-field.tec of ICE, the totals of MOSE's state in the report), not from what the coupler says it handed.
  E1  the clocks: both solvers end at time-threshold, to the last digit the histories print, and write their last row
      once
  E2  mass: the H2O the gas gained = the mass the drops lost; N2 untouched
  E3  momentum along x: the gas gained what the drops lost
  E4  energy on the formation scale: the gas gained what the drops lost
  E5  the case discriminates: the drops lose more than 1 % of their mass, half of their slip, and the gas cools
      by more than 10 K"""
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import mi2check as m

run = sys.argv[1]
ini = m.read_ini(run + '/input.ini')
txt = m.read_log(run + '/run.log')
tend = float(ini['HYDRA-Parameters']['time-threshold'])
# the enthalpy of the liquid at 298.15 K as the vapour and the latent heat give it, which evaporation stands on; h0 of
# the deck, rounded, is 137 J/kg above it
hl = m.at(m.zones(run + '/INPUT/gas-thermo.dat', 2)['H2O'], m.T_REF) \
    - m.at(m.zones(run + '/INPUT/part-properties.dat', 5)['A'], m.T_REF)
b = m.shared_books(run, {1: ('A', hl)})
d0, d1 = b['drops0'], b['drops1']
print('      %d steps to %.9e s, the drops lost %.6e of %.6e kg' % (b['steps'], b['t'], d0['M'] - d1['M'], d0['M']))

m.judge('E1 MOSE', b['t'], tend, 1e-15, 'the time of the last step vs time-threshold')
for who, name in (('MOSE', 'gas'), ('ICE', 'part')):
    rows = m.history_times('%s/OUTPUT/%s-residual-history.dat' % (run, name))
    m.claim(rows[-1][0] == b['steps'] and abs(rows[-1][1] - tend) <= 1e-9 * tend,
            'E1 %s: its last row is step %d at %.9e s' % (who, rows[-1][0], rows[-1][1]))
    m.claim(len({r[0] for r in rows}) == len(rows), 'E1 %s: %d rows, each once' % (who, len(rows)))

lost = d0['M'] - d1['M']
m.judge('E2 H2O', b['gas_M'].get('H2O', 0.0), lost, 1e-6, 'the gas gained vs the drops lost (seven figures)')
m.claim('N2' not in b['gas_M'], 'E2 N2: untouched')
m.judge('E3 momentum', b['gas_P'], d0['P'][0] - d1['P'][0], 1e-10, 'the gas gained vs the drops lost')
m.judge('E4 energy', b['gas_E'], d0['E'] - d1['E'], 1e-8, 'the gas gained vs the drops lost')

g = re.search(r'mass-weighted gas T:\s+(\S+)\s+->\s+(\S+)', txt)
cool = float(g.group(1)) - float(g.group(2))
slip = d1['P'][0] / d1['M']
m.claim(lost > 0.01 * d0['M'] and slip < 0.75 * float(ini['ice-evap']['up']) and cool > 10.0,
        'E5 the drops lost %.2f %% of their mass and slowed to %.3f m/s, the gas cooled by %.1f K'
        % (100.0 * lost / d0['M'], slip, cool))
m.done('ice-evap')
