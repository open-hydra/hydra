"""Readers and verdicts shared by the check.py of the hydra-MI2 test cases (test/mi2/*/check.py).

A check prints one PASS or FAIL line per claim and ends with done(), which exits 1 on any FAIL. Text only, no numpy.
"""
import os
import re
import sys

T_REF = 298.15      # the datum of the formation enthalpies [K]
EMPTY = 1.0e-18     # below this density an ICE cell holds a floor, not mass
_count = [0, 0]


# --- verdicts --------------------------------------------------------------------------------------------------------

def claim(passed, msg):
    _count[0 if passed else 1] += 1
    print(('PASS  ' if passed else 'FAIL  ') + msg)


def judge(name, a, b, tol, what, scale=None):
    """PASS when |a - b| <= tol |scale| (scale defaults to b)."""
    den = abs(b if scale is None else scale)
    e = abs(a - b) / den if den > 0.0 else (0.0 if a == b else float('inf'))
    claim(e <= tol, '%s: %s %.12e vs %.12e, rel.err %.2e (tol %.0e)' % (name, what, a, b, e, tol))
    return e


def done(case):
    print('== %s: %d passed, %d failed' % (case, _count[0], _count[1]))
    sys.exit(1 if _count[1] or not _count[0] else 0)


# --- input.ini -------------------------------------------------------------------------------------------------------

def read_ini(path):
    """{section: {key: value}}; ';' starts a comment."""
    ini, sec = {}, None
    for raw in open(path):
        line = raw.split(';', 1)[0].strip()
        if line.startswith('['):
            sec = ini.setdefault(line.strip('[]').strip(), {})
        elif '=' in line and sec is not None:
            k, v = line.split('=', 1)
            sec[k.strip()] = v.strip()
    return ini


def values(ini, sec, key, n=None, default=None):
    """The numbers of a key, a single one broadcast to n."""
    s = ini.get(sec, {}).get(key, default)
    if s is None:
        die('input.ini: [%s] %s is missing' % (sec, key))
    v = [float(x) for x in str(s).split()]
    return v * n if n and len(v) == 1 else v


def die(msg):
    print('FAIL  ' + msg)
    sys.exit(1)


# --- the run's log ---------------------------------------------------------------------------------------------------

def read_log(path):
    return open(path, errors='replace').read()


def report(txt):
    """The [MI2-report] lines grouped per coupling step: cycle, step, t0, t1, p0, p1, E0, E1 and the rates a step
    applies (F, Q, M of IGLOO; iceF, iceQ, iceM of ICE; chF, chQ, chM of the channels), channel moved {name: kg/s},
    short {name: kg/s} (channel-short) and igloo {name: kg/s} (channel-igloo: IGLOO's own count)."""
    steps, cur = [], None
    for line in txt.split('\n'):
        if '[MI2-report]' not in line:
            continue
        f = line.split()
        tag = f[1]
        if tag == 'cycle':
            cur = {'cycle': int(f[2]), 'step': int(f[4]), 't0': float(f[6]), 't1': float(f[8]), 'moved': {}, 'short': {},
                   'igloo': {}}
            steps.append(cur)
        elif cur is None:
            continue
        elif tag == 'gas-momentum':
            cur['p0'], cur['p1'] = [float(x) for x in f[2:5]], [float(x) for x in f[5:8]]
        elif tag == 'gas-energy':
            cur['E0'], cur['E1'] = float(f[2]), float(f[3])
        elif tag == 'igloo-to-gas':
            cur['F'], cur['Q'], cur['M'] = [float(x) for x in f[2:5]], float(f[5]), float(f[6])
        elif tag == 'ice-to-gas':
            cur['iceF'], cur['iceQ'] = [float(x) for x in f[2:5]], float(f[5])
        elif tag == 'ice-to-gas-mass':
            cur['iceM'] = float(f[2])
        elif tag == 'channels-to-gas':
            cur['chF'], cur['chQ'], cur['chM'] = [float(x) for x in f[2:5]], float(f[5]), float(f[6])
        elif tag == 'channel':
            cur['moved'][f[2]] = float(f[-1])
        elif tag == 'channel-short':
            cur['short'][f[2]] = float(f[-1])
        elif tag == 'channel-igloo':
            cur['igloo'][f[2]] = float(f[-1])
    return steps


def igloo_books(txt, name):
    """Channel name's books against IGLOO's count, per coupling step with a channel-igloo line: [(moved + short,
    igloo)] [kg/s]."""
    return [(s['moved'][name] + s['short'].get(name, 0.0), s['igloo'][name]) for s in report(txt)
            if name in s['igloo'] and name in s['moved']]


def read_report(path):
    """report() of a log file."""
    return report(read_log(path))


def species(inp):
    """The gas species of INPUT/gas-phase.txt in order (the rows of the closed-domain balance)."""
    return [l.split()[0] for l in open(inp + 'gas-phase.txt').read().split('\n')[1:] if l.strip()]


def books(txt):
    """The run's balances, as the log's section 'Balances of the run' prints them (hydra_MI2, Report_End):
      mass    {index: (name, handed, gained, rel.err)} [kg], None for an untouched species; total: handed in all
      energy  {'handed', 'datum', 'gained', 'rel'} [J]
      T       (start, end) mass-weighted gas temperature [K]; cv [J/(kg K)], mgas [kg] when the datum is printed
    Absent parts are absent keys; a log without the section gives {}."""
    out = {}
    if 'Balances of the run' not in txt:
        return out
    sec = txt.split('Balances of the run', 1)[1].split('\n =====', 2)
    sec = sec[1] if len(sec) > 1 else sec[0]
    group = None
    for line in sec.split('\n'):
        f = line.split()
        if not f:
            continue
        if not line.startswith('   '):
            group = line.strip()
            continue
        if group == 'Mass [kg]' and f[0].isdigit():
            out.setdefault('mass', {})[int(f[0])] = None if f[2] == 'untouched' else \
                (f[1], float(f[2]), float(f[3]), float(f[4]))
        elif group == 'Mass [kg]' and f[0] == 'total':
            out['total'] = float(f[1])
        elif group == 'Energy [J]':
            key = {'Handed': 'handed', 'of': 'datum', 'Gas': 'gained', 'Rel.': 'rel'}.get(f[0])
            if key:
                out.setdefault('energy', {})[key] = float(f[-1])
        elif group and group.startswith('Gas temperature'):
            if f[0] == 'Start,':
                out['T'] = (float(f[2]), float(f[4]))
            elif f[0] == 'Frozen':
                out['cv'] = float(f[-1])
            elif f[:2] == ['Gas', 'mass']:
                out['mgas'] = float(f[-1])
    return out


def balance(txt, names):
    """{species: kg the gas gained} of the run's mass balance (books); an untouched species has no entry."""
    return {names[i - 1]: row[2] for i, row in books(txt).get('mass', {}).items() if row is not None}


def energy_books(txt):
    """(handed to the gas, the gas's total energy gained) [J] of the run's energy balance (books)."""
    e = books(txt).get('energy', {})
    return (e['handed'], e['gained']) if 'handed' in e and 'gained' in e else (None, None)


def ice_dt(txt):
    """The time step of ICE's first iteration."""
    return float(re.search(r'ICE  \| Iter =\s+1 \| Time = \S+ \| Delta t = (\S+)', txt).group(1))


# --- ATLAS tables ----------------------------------------------------------------------------------------------------

def zones(path, col):
    """{zone: {T: column col}} of an ATLAS property table (integer-kelvin rows)."""
    out, cur = {}, None
    for line in open(path):
        if line.startswith('ZONE'):
            cur = out.setdefault(re.search(r'T="([^"]*)"', line).group(1), {})
            continue
        try:
            v = [float(x) for x in line.split()]
        except ValueError:
            continue
        if cur is not None and len(v) > col:
            cur[v[0]] = v[col]
    return out


def at(rows, T):
    """rows interpolated at T (linear between integer kelvins)."""
    lo = float(int(T))
    return rows[lo] if T == lo else rows[lo] + (rows[lo + 1.0] - rows[lo]) * (T - lo)


def reactions(path, material):
    """The reactions of a material in a coupling file, {process: {'h298': its enthalpy [J/kg] or None, 'gas': {species:
    kg/kg}, 'oxidiser': {species: weight}, 'product': (material, kg/kg, h298, the phase it is born in or None when the
    drop carries it), or None}}."""
    out, cur = {}, None
    for line in open(path):
        f = line.split()
        if not f or f[0].startswith('#'):
            continue
        keys = dict(t.split('=', 1) for t in f[1:] if t.startswith(('h298=', 'phase=')))
        if f[0] == 'reaction':
            cur = {'h298': float(keys['h298']) if 'h298' in keys else None, 'gas': {}, 'oxidiser': {}, 'product': None}
            if f[1] == material:
                out[f[2]] = cur
        elif cur is not None and f[0] in ('gas', 'oxidiser'):
            cur[f[0]][f[1]] = float(f[2])
        elif cur is not None and f[0] in ('generated', 'carried'):
            cur['product'] = (f[1], float(f[2]), float(keys['h298']), keys.get('phase'))
    return out


# --- solver output ---------------------------------------------------------------------------------------------------

def field(path):
    """Cell columns and cell volumes of an ICE Tecplot ASCII field (BLOCK: nodes, then cell-centred variables). Several
    zones (blocks) are read in turn, their cells one after the other. On a cut-overlap mesh, when the cut file of the
    field's phase lies in the run's INPUT/ (<run>/OUTPUT/<prefix>field.tec -> <run>/INPUT/<prefix>cut.txt), each cell
    counts once: for the volume of the file's CELLS for a listed cell (a cut cell's open volume, the whole volume of a
    merged pair's partner, 0 for a retired cell); a plane cell whose edges do not lie along x and y for the area of its
    quadrilateral."""
    lines = open(path).read().split('\n')
    zl = [q for q, l in enumerate(lines) if l.lstrip().startswith('ZONE')]
    run, base = os.path.split(os.path.dirname(os.path.abspath(path)))[0], os.path.basename(path)
    cutf = os.path.join(run, 'INPUT', base[:-len('field.tec')] + 'cut.txt') if base.endswith('field.tec') else ''
    if len(zl) > 1 or (cutf and os.path.exists(cutf)):
        return _zones_field(lines, zl, cutf if cutf and os.path.exists(cutf) else '')
    names = lines[0].split('=')[1].split()
    I, J, K = [int(re.search(r'\b%s=(\d+)' % c, lines[1]).group(1)) for c in 'IJK']
    vals = []
    for l in lines[2:]:
        if not re.match(r'\s*[A-Za-z]', l):
            vals += [float(x) for x in l.split()]
    nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
    X = [vals[q * nn:(q + 1) * nn] for q in range(3)]
    cols, off = {}, 3 * nn
    for n in names[3:]:
        cols[n], off = vals[off:off + nc], off + nc
    vol = []
    for k in range(K - 1):
        for j in range(J - 1):
            for i in range(I - 1):
                a = i + j * I + k * I * J
                vol.append((X[0][a + 1] - X[0][a]) * (X[1][a + I] - X[1][a]) * (X[2][a + I * J] - X[2][a]))
    return cols, vol


def field_cells(path):
    """(block, i, j, k) of each cell of a Tecplot field, in field()'s order (zone after zone, i fastest)."""
    out, b = [], 0
    for line in open(path):
        if line.lstrip().startswith('ZONE'):
            b += 1
            I, J, K = [int(re.search(r'\b%s=(\d+)' % c, line).group(1)) for c in 'IJK']
            out += [(b, i, j, k) for k in range(1, K) for j in range(1, J) for i in range(1, I)]
    return out


def cut_cells(path):
    """{(block, i, j, k): (class, group, volume)} of the CELLS of a cut file (ATLAS BCB)."""
    L = open(path).read().split('\n')
    s = next(q for q, l in enumerate(L) if l.startswith('CELLS'))
    out = {}
    for l in L[s + 1:s + 1 + int(L[s].split()[1])]:
        f = l.split()
        out[tuple(int(x) for x in f[:4])] = (int(f[4]), int(f[5]), float(f[6]))
    return out


def _zones_field(lines, zl, cutf):
    """field() of several zones, or of a cut-overlap mesh (cutf: its cut file)."""
    names = lines[0].split('=')[1].split()
    cells = cut_cells(cutf) if cutf else {}
    cols, vol = {n: [] for n in names[3:]}, []
    for b, z in enumerate(zl, 1):
        I, J, K = [int(re.search(r'\b%s=(\d+)' % c, lines[z]).group(1)) for c in 'IJK']
        nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
        vals, q = [], z + 1
        while len(vals) < 3 * nn + (len(names) - 3) * nc:
            if not re.match(r'\s*[A-Za-z]', lines[q]):
                vals += [float(x) for x in lines[q].split()]
            q += 1
        X = [vals[p * nn:(p + 1) * nn] for p in range(3)]
        off = 3 * nn
        for n in names[3:]:
            cols[n] += vals[off:off + nc]
            off += nc
        for k in range(K - 1):
            for j in range(J - 1):
                for i in range(I - 1):
                    if (b, i + 1, j + 1, k + 1) in cells:
                        vol.append(cells[(b, i + 1, j + 1, k + 1)][2])
                        continue
                    a = i + j * I + k * I * J
                    x, y, h = X[0], X[1], X[2][a + I * J] - X[2][a]
                    if x[a + I] == x[a] and y[a + 1] == y[a]:
                        vol.append((x[a + 1] - x[a]) * (y[a + I] - y[a]) * h)
                        continue
                    d1 = (x[a + I + 1] - x[a], y[a + I + 1] - y[a])
                    d2 = (x[a + I] - x[a + 1], y[a + I] - y[a + 1])
                    vol.append(0.5 * abs(d1[0] * d2[1] - d1[1] * d2[0]) * h)
    return cols, vol


def ic_field(path):
    """ICB's initial field under the names of ICE's output (rp_11 -> rho_p1, ...)."""
    cols, vol = field(path)
    ren = {'rp_': 'rho_p', 'up_': 'u_p', 'vp_': 'v_p', 'wp_': 'w_p', 'Tp_': 'T_p', 'np_': 'n_p'}
    out = {}
    for k, v in cols.items():
        for a, b in ren.items():
            if k.startswith(a):
                k = b + k[len(a)]
        out[k] = v
    return out, vol


def family(cols, vol, fam, H, h298):
    """Mass, momentum (3), energy on the formation scale (h298 + H(T) - H(T_REF) + |u|^2/2 per kg), number and the
    occupied cells of an ICE family; cells below EMPTY are left out."""
    s = str(fam)
    r, T = cols['rho_p' + s], cols['T_p' + s]
    U = [cols['u_p' + s], cols['v_p' + s], cols['w_p' + s]]
    full = [c for c in range(len(r)) if r[c] > EMPTY and T[c] >= 1.0]
    M = sum(r[c] * vol[c] for c in full)
    P = [sum(r[c] * q[c] * vol[c] for c in full) for q in U]
    E = sum(r[c] * vol[c] * (h298 + at(H, T[c]) - at(H, T_REF) + 0.5 * sum(q[c] ** 2 for q in U)) for c in full)
    N = sum(cols['n_p' + s][c] * vol[c] for c in full) if 'n_p' + s in cols else 0.0
    return {'M': M, 'P': P, 'E': E, 'N': N, 'cells': full}


def shared_books(run, families):
    """The books of a run that advances MOSE and ICE together, from the state of each solver and not from the coupler's
    own: {'t', 'steps', 'dt': [every step], 'drops0', 'drops1': family() of the sum of ICE's families at the start and
    at the end, 'gas_P', 'gas_E': what the gas gained (momentum along x, energy), 'gas_M': the species it gained}. The
    drops' energies are on the gas's scale. families: {family: (its zone of part-properties.dat, its enthalpy at T_REF)}."""
    inp = run + '/INPUT/'
    txt = read_log(run + '/run.log')
    st = report(txt)
    H = zones(inp + 'part-properties.dat', 3)
    a, vol = ic_field(inp + 'part-ic.tec')
    b, _ = field(run + '/OUTPUT/part-field.tec')

    def drops(cols):
        out = {'M': 0.0, 'P': [0.0, 0.0, 0.0], 'E': 0.0}
        for f, (zone, h298) in families.items():
            q = family(cols, vol, f, H[zone], h298)
            out['M'] += q['M']
            out['P'] = [x + y for x, y in zip(out['P'], q['P'])]
            out['E'] += q['E']
        return out

    mom = [[float(x) for x in l.split()[2:]] for l in txt.split('\n') if l.startswith(' [MI2-report] gas-momentum')]
    return {'t': st[-1]['t1'], 'steps': len(st), 'dt': [s['t1'] - s['t0'] for s in st],
            'drops0': drops(a), 'drops1': drops(b), 'gas_P': mom[-1][3] - mom[0][0],
            'gas_E': st[-1]['E1'] - st[0]['E0'], 'gas_M': balance(txt, species(inp))}


def history_times(path):
    """The iteration and time of every row of a solver's residual history."""
    rows = []
    for line in open(path):
        f = line.split()
        try:
            rows.append((int(f[0]), float(f[1])))
        except (ValueError, IndexError):
            pass
    return rows


def outloc(path):
    """{parcel ID: (T, |u|, d)} of the end records of an IGLOO outloc file."""
    out = {}
    for line in open(path):
        f = line.split()
        if len(f) == 12:
            try:
                out[int(f[8])] = (float(f[3]), float(f[4]), float(f[11]))
            except ValueError:
                pass
    return out


def read_snapshot(path):
    return snapshot(path)


def snapshot(path):
    """{parcel ID: X Y Z U V W T d m ID t} of an IGLOO snapshot file."""
    rows = {}
    for line in open(path):
        f = line.split()
        if len(f) == 11:
            try:
                v = [float(x) for x in f]
            except ValueError:
                continue
            rows[int(v[9])] = v
    return rows
