#!/usr/bin/env python3
"""cut-ice: the claims of check.sh's decks, each on its run directory (input.ini, INPUT/, MESH/, OUTPUT/, run.log).

  check.py exchange <run> <twin>   ice-exchange's frozen source on the cut box, against its closed forms and the twin
  check.py evap <run> <twin>       stage by stage, evaporating drops: the balances close like the twin's
  check.py retired <run> <case>    the case with fewer, larger drops in ICE's retired cells: the case's steps, drops
                                   and gas
  check.py channel <run> <off>     a gas -> ICE channel of constant rate, and the deck without it
  check.py fold <run>              ICE's hand-off file: the source of a merged pair on one member, none at the other
                                   members and at retired cells

The box is counted once: a cell's volume is that of its nodes, or the volume of INPUT/part-cut.txt for the cells it
lists (the open volume of a cut cell, the whole volume of the partner of a merged pair, 0 for a retired cell).
V is the bounding box of every node of MESH/mesh.tec."""
import importlib.util
import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', '..'))
import mi2check as m                      # noqa: E402

_spec = importlib.util.spec_from_file_location('ice_exchange_check', os.path.join(here, '..', 'ice-exchange',
                                                                                  'check.py'))
ix = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ix)

TOL_TWIN = 1e-12    # what the cut box and its twin share: ICE's rates and the gas energy at the start
TOL_BOX = 1e-12     # the volumes counted once against the bounding box
FLOOR = 1e-14       # a closure error below it counts as FLOOR in "like the twin's"
LIKE = 10.0         # a cut box's closure error within LIKE times the twin's
MOMENTUM_COUNTS = (45, 30, 55)    # momentum/: the cut cells, those merged in pairs, the retired cells (ATLAS BCB)


# --- files -----------------------------------------------------------------------------------------------------------

def tec(path):
    """Tecplot ASCII (BLOCK), every zone: (names, [{'I', 'J', 'K', name: values}]); auxiliary-data lines skipped."""
    L = open(path).read().replace('D+', 'E+').replace('D-', 'E-').split('\n')
    names = [t.strip('"') for t in re.findall(r'"[^"]+"|\S+', L[0].split('=', 1)[1])]
    zs, i = [], 1
    while i < len(L):
        if not L[i].lstrip().startswith('ZONE'):
            i += 1
            continue
        I, J, K = map(int, re.search(r'I\s*=\s*(\d+).*?J\s*=\s*(\d+).*?K\s*=\s*(\d+)', L[i]).groups())
        nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
        need, v = 3 * nn + (len(names) - 3) * nc, []
        i += 1
        while len(v) < need:
            if L[i].strip() and not re.match(r'\s*[A-Za-z]', L[i]):
                v += [float(x) for x in L[i].split()]
            i += 1
        z, p = {'I': I, 'J': J, 'K': K}, 0
        for n in names:
            c = nn if n in ('x', 'y', 'z') else nc
            z[n] = v[p:p + c]
            p += c
        zs.append(z)
    return names, zs


def cut(path):
    """{(block, i, j, k): (class, group, V)} of the CELLS of a cut file."""
    L = open(path).read().split('\n')
    n = next(int(l.split()[1]) for l in L if l.startswith('CELLS'))
    s = next(q for q, l in enumerate(L) if l.startswith('CELLS')) + 1
    out = {}
    for l in L[s:s + n]:
        f = l.split()
        out[tuple(int(x) for x in f[:4])] = (int(f[4]), int(f[5]), float(f[6]))
    return out


def weights(run):
    """Per zone, per cell, the volume a cell counts for (module doc), and the cut file's cells."""
    _, mesh = tec(run + '/MESH/mesh.tec')
    f = run + '/INPUT/part-cut.txt'
    cells = cut(f) if os.path.exists(f) else {}
    w = []
    for b, z in enumerate(mesh, 1):
        I, J, K = z['I'], z['J'], z['K']
        wb = []
        for k in range(K - 1):
            for j in range(J - 1):
                for i in range(I - 1):
                    key = (b, i + 1, j + 1, k + 1)
                    if key in cells:
                        wb.append(cells[key][2])
                        continue
                    a = i + j * I + k * I * J
                    x, y = z['x'], z['y']
                    if x[a + I] == x[a] and y[a + 1] == y[a]:
                        wb.append((x[a + 1] - x[a]) * (y[a + I] - y[a]) * (z['z'][a + I * J] - z['z'][a]))
                        continue
                    # a quadrilateral of the plane, extruded along z: half the cross product of its diagonals
                    d1 = (x[a + I + 1] - x[a], y[a + I + 1] - y[a])
                    d2 = (x[a + I] - x[a + 1], y[a + I] - y[a + 1])
                    wb.append(0.5 * abs(d1[0] * d2[1] - d1[1] * d2[0]) * (z['z'][a + I * J] - z['z'][a]))
        w.append(wb)
    return w, cells


def bbox(run):
    _, mesh = tec(run + '/MESH/mesh.tec')
    v = 1.0
    for c in 'xyz':
        v *= max(max(z[c]) for z in mesh) - min(min(z[c]) for z in mesh)
    return v


def flat(zs, col):
    return [x for z in zs for x in z[col]]


def notice_volume(txt):
    r = re.search(r'\[MI2\] cut-overlap mesh: (\d+) cut cells \((\d+) merged in pairs\), (\d+) retired cells: the '
                  r'coupler counts each point once, over\s+(\S+) m3', txt)
    return (int(r.group(1)), int(r.group(2)), int(r.group(3)), float(r.group(4))) if r else None


def ratio(a, b):
    return '%.12e (|1 - ratio| %.2e)' % (a / b, abs(a / b - 1.0))


# --- decks -----------------------------------------------------------------------------------------------------------

def box(run, counts=(20, 20, 60)):
    """The volume claims every deck shares; counts: the cut cells, those merged in pairs, the retired cells."""
    w, cells = weights(run)
    V, Vw = bbox(run), sum(map(sum, w))
    txt = m.read_log(run + '/run.log')
    nv = notice_volume(txt)
    m.claim(nv is not None and nv[:3] == counts,
            'V0 the set-up counts %s cut cells (merged in pairs), retired cells: %d (%d), %d expected'
            % ((('%d (%d), %d' % nv[:3]) if nv else 'no',) + counts))
    m.judge('V0 volume', nv[3] if nv else 0.0, V, TOL_BOX, "the coupler's volume vs the bounding box")
    m.judge('V0 volume', Vw, V, TOL_BOX, 'the cells counted once (part-cut.txt) vs the bounding box')
    return V, w, cells


def exchange(run, twin, counts=(20, 20, 60), periodic=False):
    """ice-exchange's claims that a box closed by symmetry planes keeps, on the cut box, and the twin's numbers;
    periodic (the box periodic in x, momentum/): the momentum claims too."""
    V, w, cells = box(run, counts)
    cfg = ix.read_ini(run + '/input.ini')
    rho_mat, dp = float(cfg['GPB-Phase2']['rho']), float(cfg['ICB-Block1']['dp'])
    nsteps = int(cfg['HYDRA-Parameters']['N-coupling'].split()[-1])
    _, gic = tec(run + '/INPUT/gas-ic.tec')
    _, pic = tec(run + '/INPUT/part-ic.tec')
    rho = sorted(set(sum(x) for x in zip(*[flat(gic, k) for k in gic[0] if k.startswith('rho')])))
    p = sorted(set(flat(gic, 'p')))
    m.claim(len(rho) == 1 and len(p) == 1, 'X0 the gas starts uniform in every zone: %d density, %d pressure value(s)'
            % (len(rho), len(p)))
    rho0, p0 = rho[0], p[0]
    U = {k: sorted(set(flat(pic, k))) for k in ('rp_11', 'up_11', 'vp_11', 'wp_11', 'Tp_11', 'np_11')}
    m.claim(all(len(v) == 1 for v in U.values()),
            'X0 the drops start uniform in every zone: %s' % ', '.join('%s %d value(s)' % (k, len(v))
                                                                      for k, v in U.items()))
    rho_p, up, Tp, n_p = U['rp_11'][0], U['up_11'][0], U['Tp_11'][0], U['np_11'][0]
    Rp = (0.75 * rho_p / (n_p * math.pi * rho_mat)) ** (1.0 / 3.0)
    m.judge('P  particle radius', 2.0 * Rp, dp, ix.TOL_RP, 'ICE radius x2 from (rho_p, n_p, rho_mat) vs dp')

    _, gf = tec(run + '/OUTPUT/gas-field.tec')
    R = gf[0]['R'][0]
    Tg0 = p0 / (rho0 * R)
    Tmin, mu_tab, k_tab = ix.read_table(run + '/INPUT/gas-transport.dat')
    mu0, k0 = ix.flint_interp(Tmin, mu_tab, Tg0), ix.flint_interp(Tmin, k_tab, Tg0)
    Tf = gf[0]['T'][0]
    m.judge('S1 transport table', ix.flint_interp(Tmin, mu_tab, Tf), gf[0]['mil'][0], ix.TOL_TAB,
            'mu at the final T of Block1 cell (1,1,1) vs the field mil')
    m.judge('S1 transport table', ix.flint_interp(Tmin, k_tab, Tf), gf[0]['kl'][0], ix.TOL_TAB,
            'k at the same T vs the field kl')

    tau_an = rho_mat * (2.0 * Rp) ** 2 / (18.0 * mu0)
    F_an = rho_p * up / tau_an * V
    Qheat_an = 2.0 * ix.NU * k0 * math.pi * Rp * (Tg0 - Tp) * n_p * V
    Q_an = rho_p * up * up / tau_an * V - Qheat_an
    print('      closed forms over V %.15e m3: tau %.15e s, Fx %.15e N, Q_heat %.15e W, W - Q_heat %.15e W'
          % (V, tau_an, F_an, Qheat_an, Q_an))

    rep = {}
    for who, d in (('cut', run), ('twin', twin)):
        steps, frozen = ix.parse_report(d + '/run.log')
        rep[who] = [s for s in steps if s['cycle'] == 2]
        m.claim(len(rep[who]) == nsteps and all('F' in s and 'E1' in s for s in rep[who]),
                'S2 %s: cycle 2 reports %d complete coupling steps, %d expected' % (who, len(rep[who]), nsteps))
        m.claim((2, 1) in frozen, 'S2 %s: the ICE source FROZEN notice at cycle 2 step 1' % who)
        m.claim(len(set(s['ice_line'] for s in rep[who])) == 1,
                'S2 %s: one ice-to-gas line over the cycle (the frozen source)' % who)
    last = rep['cut']
    F, Q, taumin, taumax = last[0]['F'], last[0]['Q'], last[0]['taumin'], last[0]['taumax']
    t = last[-1]['t1'] - last[0]['t0']
    dE = last[-1]['E1'] - last[0]['E0']
    print('      report: t %.15e s over %d steps, Fx %.15e N, Q %.15e W, tau %.15e .. %.15e s, energy gain %.15e J'
          % (t, len(last), F[0], Q, taumin, taumax, dE))

    m.claim(abs(taumax - taumin) <= ix.TOL_TAUSPREAD * abs(taumax),
            'A0 tau uniform over the cells the coupler counts: %.16e .. %.16e (tol %.0e)'
            % (taumin, taumax, ix.TOL_TAUSPREAD))
    m.judge('A0 tau', taumax, tau_an, ix.TOL_TAU, 'reported tau vs rho_mat d^2 / (18 mu)')
    m.judge('A1 force', F[0], F_an, ix.TOL_MOM, 'reported Fx vs rho_p u_p / tau V')
    m.claim(F[1] == 0.0 and F[2] == 0.0, 'A1 force: reported Fy, Fz are zero (%g, %g)' % (F[1], F[2]))
    m.judge('A2 energy', dE, Q * t, ix.TOL_EN, 'gas energy gain vs reported Q t')
    worst = max(abs((s['E1'] - s['E0']) / (s['Q'] * (s['t1'] - s['t0'])) - 1.0) for s in last)
    m.claim(worst <= ix.TOL_EN_STEP, 'A2 energy: every step gains Q dt, worst rel.err %.2e (tol %.0e)'
            % (worst, ix.TOL_EN_STEP))
    m.judge('A2 energy', Q, Q_an, ix.TOL_EN, 'reported Q vs W - Q_heat')
    m.judge('A2 energy', dE, Q_an * t, ix.TOL_EN, 'gas energy gain vs (W - Q_heat) t')
    m.claim(Qheat_an * t >= ix.NON_VAC_Q, 'A3 non-vacuity: heat exchanged Q_heat t %.6e J >= %.0e J'
            % (Qheat_an * t, ix.NON_VAC_Q))

    tw = rep['twin'][0]
    m.judge('C1 twin', F[0], tw['F'][0], TOL_TWIN, 'reported Fx vs the twin\'s')
    m.judge('C1 twin', Q, tw['Q'], TOL_TWIN, 'reported Q vs the twin\'s')
    e0 = [s['E0'] for s in ix.parse_report(run + '/run.log')[0] if 'E0' in s][0]
    e0t = [s['E0'] for s in ix.parse_report(twin + '/run.log')[0] if 'E0' in s][0]
    m.judge('C2 twin', e0, e0t, TOL_TWIN, 'the gas energy at the first step\'s start vs the twin\'s')
    if periodic:
        gain(last, rep['twin'], F[0], F_an, t, up, flat(gic, 'u')[0], live(gf, cells, 'u'))


def momentum(run, twin):
    """exchange on the box periodic in x with an interior owner (momentum/), and the momentum the gas gains."""
    exchange(run, twin, MOMENTUM_COUNTS, True)


def live(zs, cells, col):
    """The values of a cell column over the cells that are not retired (class 2 of the cut file)."""
    out = []
    for b, z in enumerate(zs, 1):
        ni, nj = z['I'] - 1, z['J'] - 1
        for c, v in enumerate(z[col]):
            key = (b, c % ni + 1, (c // ni) % nj + 1, c // (ni * nj) + 1)
            if cells.get(key, (0,))[0] != 2:
                out.append(v)
    return out


def gain(last, twin, Fx, F_an, t, up, u0, u):
    """The momentum the gas gains on the box periodic in x, over the cells counted once (the report), and its velocity
    u over the cells that are not retired (u0 at the start, up the drops')."""
    dp = last[-1]['p1'] - last[0]['p0']
    dpt = twin[-1]['p1'] - twin[0]['p0']
    print('      report: gas momentum gain (%.15e %.3e %.3e) kg m/s; the twin\'s x %.15e' % (*dp, dpt[0]))
    m.judge('A1 momentum', dp[0], Fx * t, ix.TOL_MOM, 'gas x-momentum gain vs reported Fx t')
    worst = max(abs((s['p1'][0] - s['p0'][0]) / (s['F'][0] * (s['t1'] - s['t0'])) - 1.0) for s in last)
    m.claim(worst <= ix.TOL_MOM, 'A1 momentum: every step gains Fx dt, worst rel.err %.2e (tol %.0e)'
            % (worst, ix.TOL_MOM))
    m.judge('A1 momentum', dp[0], F_an * t, ix.TOL_MOM, 'gas x-momentum gain vs rho_p u_p / tau V t')
    yz = max(abs(dp[1]), abs(dp[2])) / abs(dp[0])
    m.claim(yz <= ix.TOL_YZ, 'A1 momentum: |dp_y|, |dp_z| <= %.0e |dp_x| (measured %.2e)' % (ix.TOL_YZ, yz))
    mean = sum(u) / len(u)
    m.claim(mean - u0 >= ix.NON_VAC_U * up, 'A3 non-vacuity: gas velocity gain %.6e m/s >= %g u_p over %d cells'
            % (mean - u0, ix.NON_VAC_U, len(u)))
    spread = (max(u) - min(u)) / abs(mean)
    m.claim(spread <= ix.TOL_UNI, 'A4 uniform: u spread over the cells not retired %.2e relative (tol %.0e)'
            % (spread, ix.TOL_UNI))
    tt = twin[-1]['t1'] - twin[0]['t0']
    m.judge('C3 twin', dp[0] / t, dpt[0] / tt, TOL_TWIN, 'gas x-momentum gain per unit time vs the twin\'s (the '
            'owner\'s 4 mm cells shorten the steps)')


def drops(run, w, ic):
    """Mass and energy (formation scale) of ICE's family 1 over the cells counted once, at the start or the end."""
    if ic:
        _, zs = tec(run + '/INPUT/part-ic.tec')
        ren = {'rp_': 'rho_p', 'up_': 'u_p', 'vp_': 'v_p', 'wp_': 'w_p', 'Tp_': 'T_p', 'np_': 'n_p'}
        zs = [{(ren[k[:3]] + k[3] if k[:3] in ren else k): v for k, v in z.items()} for z in zs]
    else:
        _, zs = tec(run + '/OUTPUT/part-field.tec')
    cols = {k: flat(zs, k) for k in zs[0] if k not in ('I', 'J', 'K', 'x', 'y', 'z')}
    inp = run + '/INPUT/'
    hl = m.at(m.zones(inp + 'gas-thermo.dat', 2)['H2O'], m.T_REF) - m.at(m.zones(inp + 'part-properties.dat', 5)['A'],
                                                                         m.T_REF)
    return m.family(cols, [x for wb in w for x in wb], 1, m.zones(inp + 'part-properties.dat', 3)['A'], hl), cols


def books(run):
    txt = m.read_log(run + '/run.log')
    b = m.books(txt)
    h2o = b['mass'][m.species(run + '/INPUT/').index('H2O') + 1]
    return b, h2o, txt


def evap(run, twin):
    """The balances of the cut box close like the twin's; what the drops lose, the gas gains."""
    V, w, cells = box(run)
    tend = float(m.read_ini(run + '/input.ini')['HYDRA-Parameters']['time-threshold'])
    st = {who: m.report(m.read_log(d + '/run.log')) for who, d in (('cut', run), ('twin', twin))}
    for who in st:
        m.judge('E1 %s' % who, st[who][-1]['t1'], tend, 1e-15, 'the time of the last step vs time-threshold')
    dts = [(s['t1'] - s['t0'], q['t1'] - q['t0']) for s, q in zip(st['cut'], st['twin'])]
    worst = max(abs(a / b - 1.0) for a, b in dts) if dts else 1.0
    m.claim(len(st['cut']) == len(st['twin']) and worst <= 1e-12,
            "E1 the steps: %d against the twin's %d, each step's length the twin's to %.2e (bound 1e-12)"
            % (len(st['cut']), len(st['twin']), worst))

    rel = {}
    for who, d in (('cut', run), ('twin', twin)):
        b, h2o, txt = books(d)
        rel[who] = (h2o, b['energy'], b)
        print('      %s: H2O handed %.9e gained %.9e kg (rel %.3e); energy handed %.9e gained %.9e J (rel %.3e)'
              % (who, h2o[1], h2o[2], h2o[3], b['energy']['handed'], b['energy']['gained'], b['energy']['rel']))
    for what, k in (('H2O', lambda r: r[0][3]), ('energy', lambda r: r[1]['rel'])):
        c, t = abs(k(rel['cut'])), abs(k(rel['twin']))
        m.claim(c <= LIKE * max(t, FLOOR), "E2 books, %s: the run's balance closes to %.3e, the twin's to %.3e "
                "(bound %g x max(twin, %.0e))" % (what, c, t, LIKE, FLOOR))
    b = rel['cut'][2]
    m.claim(all(r is None for i, r in b['mass'].items() if i != m.species(run + '/INPUT/').index('H2O') + 1),
            'E2 books: no species but H2O handed')

    d0, _ = drops(run, w, True)
    d1, cols = drops(run, w, False)
    lost = d0['M'] - d1['M']
    m.judge('E3 H2O', rel['cut'][0][2], lost, 1e-6, 'the gas gained (books) vs the drops lost (ICE, counted once)')
    E = [s for s in st['cut']]
    m.judge('E3 energy', E[-1]['E1'] - E[0]['E0'], d0['E'] - d1['E'], 1e-8,
            'the gas gained (report) vs the drops lost (ICE, formation scale)')
    T0, T1 = b['T']
    m.claim(lost > 0.01 * d0['M'] and T0 - T1 > 10.0, 'E3 the deck discriminates: the drops lost %.2f %% of their '
            'mass, the gas cooled by %.1f K' % (100.0 * lost / d0['M'], T0 - T1))

    # every merged pair one ICE state; the twin's totals for the record
    worst = 0.0
    groups = {}
    off = [0]
    for wb in w:
        off.append(off[-1] + len(wb))
    _, mesh = tec(run + '/MESH/mesh.tec')
    for (bk, i, j, k), (cl, g, v) in cells.items():
        if g:
            z = mesh[bk - 1]
            groups.setdefault(g, []).append(off[bk - 1] + (i - 1) + (j - 1) * (z['I'] - 1) +
                                            (k - 1) * (z['I'] - 1) * (z['J'] - 1))
    for g, cs in groups.items():
        for col in ('rho_p1', 'T_p1'):
            a, c = cols[col][cs[0]], cols[col][cs[1]]
            worst = max(worst, abs(a - c) / abs(c))
    m.claim(len(groups) == 20 and worst == 0.0, 'E3 every merged pair holds one ICE state at the end: %d pairs, '
            'largest relative difference of rho_p, T_p %.2e' % (len(groups), worst))
    wt, _ = weights(twin)
    t0, _ = drops(twin, wt, True)
    t1, _ = drops(twin, wt, False)
    m.judge('E4 twin', lost, t0['M'] - t1['M'], TOL_TWIN, "the drops lost (ICE, counted once) vs the twin's")
    m.judge('E4 twin', d0['E'] - d1['E'], t0['E'] - t1['E'], TOL_TWIN, "the drops' energy loss vs the twin's")
    m.judge('E4 twin', E[-1]['E1'] - E[0]['E0'], st['twin'][-1]['E1'] - st['twin'][0]['E0'], TOL_TWIN,
            "the gas energy gained (report) vs the twin's")


def retired(run, ref):
    """The retired deck against the case's (ref): what ICE holds in its retired cells reaches neither the step, nor the
    drops the coupler counts, nor the gas."""
    st = {who: m.report(m.read_log(d + '/run.log')) for who, d in (('retired', run), ('case', ref))}
    dts = [(s['t1'] - s['t0'], q['t1'] - q['t0']) for s, q in zip(st['retired'], st['case'])]
    worst = max(abs(a / b - 1.0) for a, b in dts) if dts else 1.0
    m.claim(len(st['retired']) == len(st['case']) and worst <= TOL_TWIN,
            "R1 the steps: %d against the case's %d, each step's length the case's to %.2e (bound %.0e)"
            % (len(st['retired']), len(st['case']), worst, TOL_TWIN))
    w, _ = weights(run)
    a0, _ = drops(run, w, True)
    a1, _ = drops(run, w, False)
    c0, _ = drops(ref, w, True)
    c1, _ = drops(ref, w, False)
    m.judge('R2 drops', a0['M'] - a1['M'], c0['M'] - c1['M'], TOL_TWIN, "the drops lost (counted once) vs the case's")
    m.judge('R2 drops', a0['E'] - a1['E'], c0['E'] - c1['E'], TOL_TWIN, "the drops' energy loss vs the case's")
    m.judge('R2 gas', st['retired'][-1]['E1'] - st['retired'][0]['E0'], st['case'][-1]['E1'] - st['case'][0]['E0'],
            TOL_TWIN, "the gas energy gained (report) vs the case's")


def channel(run, off):
    """gas:H2O -> ICE:A at a constant rate R per unit volume: ICE takes R V dt more than without the channel (off), the
    gas gives R V."""
    V, w, cells = box(run)
    ini = m.read_ini(run + '/input.ini')
    txt = m.read_log(run + '/run.log')
    R = float(ini['MI2-Channels']['cond'].split('rate=')[1].split()[0])
    m.claim('[MI2] channel cond: gas H2O -> ICE A, law constant' in txt, 'H0 the coupler reports the channel')
    d1, _ = drops(run, w, False)
    d0, _ = drops(off, w, False)
    m.judge('H1 ICE', d1['M'] - d0['M'], R * V * m.ice_dt(txt), 1e-9,
            'the drops gained (ICE, counted once; with - without the channel) vs R V dt of its one step')
    steps = m.report(txt)
    worst = max(abs(s['chM'] + R * V) / (R * V) for s in steps if 'chM' in s)
    m.claim(worst <= 1e-12, 'H2 gas: %d blocks hand it -R V = %.6e kg/s, worst rel.err %.2e'
            % (len([s for s in steps if 'chM' in s]), -R * V, worst))
    worst = max(abs(s['moved']['cond'] - R * V) / (R * V) for s in steps if 'cond' in s['moved'])
    m.claim(worst <= 1e-12, 'H2 the channel reports moving R V, worst rel.err %.2e' % worst)


def fold(run):
    """ICE's hand-off at the run's end: per merged pair the source sits on one member, its cut cell; the other member
    and every retired cell hand nothing."""
    w, cells = weights(run)
    names, zs = tec(run + '/OUTPUT/part-coupling.tec')
    src = [n for n in names[3:] if n[0] in 'SBG']
    zero_r = zero_p = nonzero_h = 0
    bad = []
    for (bk, i, j, k), (cl, g, v) in cells.items():
        z = zs[bk - 1]
        c = (i - 1) + (j - 1) * (z['I'] - 1) + (k - 1) * (z['I'] - 1) * (z['J'] - 1)
        vals = [z[n][c] for n in src]
        if cl == 2:
            zero_r += all(x == 0.0 for x in vals)
        elif g and cl == 0:
            zero_p += all(x == 0.0 for x in vals)
        elif g and cl == 1:
            nonzero_h += any(x != 0.0 for x in vals)
        else:
            bad.append((bk, i, j, k))
    nr = sum(1 for c in cells.values() if c[0] == 2)
    ng = sum(1 for c in cells.values() if c[1] and c[0] == 0)
    nh = sum(1 for c in cells.values() if c[1] and c[0] == 1)
    m.claim(zero_r == nr and nr == 60, 'F0 every retired cell hands nothing (%s): %d of %d'
            % (' '.join(src), zero_r, nr))
    m.claim(zero_p == ng and ng == 20, 'F0 the uncut member of every merged pair hands nothing: %d of %d'
            % (zero_p, ng))
    m.claim(nonzero_h == nh and nh == 20, 'F0 the cut member of every merged pair holds its source: %d of %d'
            % (nonzero_h, nh))
    m.claim(not bad, 'F0 the cut file lists no cut cell outside a pair here (%d)' % len(bad))


if __name__ == '__main__':
    mode, args = sys.argv[1], [os.path.abspath(a) for a in sys.argv[2:]]
    try:
        {'exchange': exchange, 'momentum': momentum, 'evap': evap, 'retired': retired, 'channel': channel,
         'fold': fold}[mode](*args)
    except SystemExit:
        raise
    except Exception as e:
        m.claim(False, 'check.py %s could not evaluate the run: %s: %s' % (mode, type(e).__name__, e))
    m.done('cut-ice %s' % mode)
