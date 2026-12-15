#!/usr/bin/env python3
"""igloo-al-keep: liquid aluminium burns with steam in IGLOO alone, 2 AL(L) + 3 H2O => AL2O3(L) + 3 H2, each drop
keeping all the oxide it forms (share = 1): no ICE, no smoke; at burnout the oxide is a residue parcel.

  check.py <run-dir>

With t_src the time of the MOSE blocks with IGLOO's sources and SUM mdot the injected flow (every drop burns out in
the box), nu_ox the oxide per kg of metal and g(s) the gas species per kg of metal of the carry reaction:
  K0  the coupling file holds AL(L)'s carry reaction only, with its oxidiser (H2O 0.6), and the coupler reads it: the
      drops burn at K-burn X, X = 0.6 X(H2O); every residue parcel holds nu_ox of its parent's mass
  K1  the gas's species (closed-domain balance) = g(s) SUM mdot t_src
  K2  momentum: the gas gained + the residues' = SUM mdot u_inj t_src (the residues', bounded by |u_end|: the tolerance)
  K3  energy (formation scale): the gas gained + the residues' = SUM mdot (H(T0) + u^2/2) t_src
"""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import mi2check as m

run = sys.argv[1]
case = os.path.basename(os.path.normpath(run))
inp = run + '/INPUT/'
ini = m.read_ini(run + '/input.ini')
txt = m.read_log(run + '/run.log')
n = len(ini['IGLOO-BC']['y'].split())
mdot, up = m.values(ini, 'IGLOO-BC', 'mdot', n), m.values(ini, 'IGLOO-BC', 'up', n)
T0, d0 = m.values(ini, 'IGLOO-BC', 'temp0', n), m.values(ini, 'IGLOO-BC', 'diam', n)
g2 = ini['GPB-Phase2']

# --- K0: the reaction and the coupler's reading of it ---
al = m.reactions(inp + 'partL-coupling.txt', 'AL(L)')
m.claim(sorted(al) == ['carry'], 'K0 AL(L) has its carry reaction only (%s)' % sorted(al))
carry = al['carry']
nu_ox = carry['product'][1]
m.claim(carry['product'][0] == 'AL2O3(L)' and carry['product'][3] is None,
        'K0 the drop keeps %.10e kg of AL2O3(L) per kg of metal' % nu_ox)
m.claim(carry.get('oxidiser') == {'H2O': 0.6}, 'K0 the oxidiser of the carry reaction: %s' % carry.get('oxidiser'))
m.claim('IGLOO material AL(L) burns on Beckstead at K-burn X, X = 0.6000 X(H2O) of the local gas' in txt,
        'K0 the coupler reads the oxidiser of the local gas')
m.claim('ICE-iter' not in ini['HYDRA-Parameters'], 'K0 no ICE in the run')
steps = [s for s in m.report(txt) if 'F' in s and s['t1'] > s['t0']]
t_src = sum(s['t1'] - s['t0'] for s in steps)
m.claim(len(steps) >= 3, 'K0 %d blocks with sources, t_src %.10e s' % (len(steps), t_src))
M_in = sum(mdot) * t_src

HC = m.zones(inp + 'partL-properties.dat', 3)['AL(L)']
HO = m.zones(inp + 'partL-properties.dat', 3)['AL2O3(L)']
rho_c, rho_o = [float(x) for x in g2['rho'].split()[:2]]

# --- the residue of each block: the oxide parcels' end records of the sweep that made the block's sources ---
res = {'M': 0.0, 'P': 0.0, 'E': 0.0}
worst = 0.0
tags = m.sweep_tags(run + '/OUTPUT', 'partL-outloc-AL2O3(L)', '.dat')
for k, s in enumerate(steps):
    dt = s['t1'] - s['t0']
    end = m.outloc(run + '/OUTPUT/partL-outloc-AL2O3(L)%s.dat' % tags[k])
    for i in range(n):
        Te, ue, de = end[i + 1]
        worst = max(worst, abs(rho_o * de ** 3 / (rho_c * d0[i] ** 3) / nu_ox - 1.0))
        res['M'] += mdot[i] * nu_ox * dt
        res['P'] += mdot[i] * nu_ox * dt * ue
        res['E'] += mdot[i] * nu_ox * dt * (m.at(HO, Te) + 0.5 * ue * ue)
m.claim(worst <= 2e-5, 'K0 residue nu_ox = %.9f per kg; the printed d_end gives it within %.2e (six figures)'
        % (nu_ox, worst))

# --- K1-K3 ---
bal = m.balance(txt, m.species(inp))
for sp, nu in carry['gas'].items():
    m.judge('K1 ' + sp, bal.get(sp, 0.0), nu * M_in, 1e-6, 'the gas gained vs g SUM mdot t_src (seven figures)')

dpx = sum(s['p1'][0] - s['p0'][0] for s in steps)
F_in = sum(a * u for a, u in zip(mdot, up)) * t_src
m.judge('K2 momentum x', dpx, F_in, 1e-6 + res['P'] / F_in,
        'gas %.6e vs SUM mdot u_inj t_src (the residue: below %.3e)' % (dpx, res['P']))

dE = sum(s['E1'] - s['E0'] for s in steps)
E_in = sum(a * (m.at(HC, t) + 0.5 * u * u) for a, u, t in zip(mdot, up, T0)) * t_src
E_gas = abs(m.report(txt)[0]['E0'])
m.judge('K3 energy', dE + res['E'], E_in, 1e-8,
        'gas %.9e + residue %.9e J vs SUM mdot (H(T0) + u^2/2) t_src, of the gas\'s %.6e J' % (dE, res['E'], E_gas),
        scale=E_gas)

m.done(case)
