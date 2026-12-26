#!/usr/bin/env python3
"""
hr_producer.py: the per-face recovery enthalpy h_r of hydra-MF's coupled ablating wall (FUSS 307 <-> MOSE 103),
from an adiabatic-wall MOSE run: the thesis's practice (h_r "obtained using an adiabatic wall boundary") and FUSS's own
choice ("a per-face h_r file from an adiabatic-wall MOSE run, read by hydra at setup").

    hr_producer.py prepare COUPLED_DECK ADIABATIC_DIR [--iter N] [--res R]
    hr_producer.py produce COUPLED_DECK ADIABATIC_DIR [--qrad W | --qrad-file F]
                           [--composition adiabatic|ini] [-o FILE] [--pw-file OUT]

prepare writes ADIABATIC_DIR, a steady MOSE-only deck: the coupled deck's gas inputs (INPUT/<gas>-*) with the
prefix stripped; in bc.txt every MOSE 103 face partnered with a FUSS 307 face becomes an adiabatic no-slip wall
(301, q = 0); input.ini holds the deck's [MOSE-*] sections, steady ([MOSE-Numerics] time-accurate = false,
[MOSE-Parameters] newrun = true, res-threshold = R, iter-threshold = N, [MOSE-IO] wall-variables = mech thermal),
without [MOSE-Coupled-Wall]; hr-producer.json records the face pairs and the md5 of every input. The pairs come from
the connectivity records (FUSS 307 (bs is js ks fs) = MOSE 103 (b i j k f), and back), never from file positions.
A deck with conjugate (103-103) faces as well is refused: their wall in the adiabatic run would be a choice.

Run MOSE standalone in ADIABATIC_DIR (built from the coupled run's MOSE commit) to convergence; judge the run by
its log (MOSE exits 0 on "NaN or p<0 detected"). Then

produce reads ADIABATIC_DIR/OUTPUT/wall.tec (every zone; Tw by name): MOSE's adiabatic wall temperature IS the
boundary cell's (Lib_BC_Fluxes_Wall_Heat: T_wall = T_cell - q/(2 k M.n), q = 0), which is checked against
OUTPUT/field.tec to 1e-13. It writes hydra's [HYDRA-Ablation] wall-file (default INPUT/<wall-file> of the coupled
deck), one row per FUSS 307 face in FUSS bc order:

    b i j k f h_r q_rad [y_1 ... y_nsc]          (FUSS indices; SI; %.17g, exact through a list-directed read)

    h_r = sum_s y_s h_s(T_aw) + enthalpy-datum

with MOSE's thermo.dat tables interpolated as FLINT's f_tabT does (the 1 K table, linear, the row-0 rule of a table
that starts at 1 K) and enthalpy-datum read from the coupled deck: the tables, datum and composition of hydra's own
h_ew, so h_r - h_ew is exactly 0 at T_w = T_aw and does not depend on the datum. The composition:
--composition adiabatic (default) takes each partner's boundary cell of the adiabatic run and writes it as the y
columns, which hydra then uses for that face's h_ew; --composition ini takes [HYDRA-Ablation] edge-gas (hydra's
rules) and writes no y columns. q_rad: --qrad W (uniform, >= 0), --qrad-file F (rows "b i j k f q_rad", every 307
face once), or 0.

--pw-file OUT also writes hydra's [HYDRA-Ablation] wall-pressure-file, the p_w hydra then hands
FUSS instead of MOSE's: one row per FUSS 307 face in the wall-file's order,

    b i j k f p_w                                (FUSS indices; Pa; %.17g)

p_w the partner's wall pressure in wall.tec (column pw: [MOSE-IO] wall-variables with 'mech'). It is ONE snapshot,
the run's last output: a steady MOSE run's wall pressure still oscillates about its mean (test/coupled-307-n2stag's
adiabatic run, 404 inlet: a decaying +-95 Pa, about 1e-3 of p_w), so the file is a constant reference,
not a converged value, and its header says so. Without --pw-file, produce writes what it wrote before.

Refusals (exit 1): a deck that does not pair, a run on other inputs than prepare wrote (md5), no Tw column, a
partner that is not a viscous wall of the run, T_aw not finite or > 0 or outside [Tmin, Tmax - 1] of the table (MOSE
would clamp silently), a boundary cell whose T disagrees with T_aw, an edge gas that is not a composition; with
--pw-file, no pw column, a p_w not finite or > 0, OUT the wall-file itself.
"""
import argparse
import hashlib
import json
import math
import os
import re
import shutil
import sys

VERSION = 1
ADIABATIC_301 = "    0.000000E+00,    0.000000E+00,    0.000000E+00,"


class Refusal(Exception):
    pass


def refuse(msg):
    raise Refusal(msg)


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def is_int(tok):
    return re.fullmatch(r"[+-]?\d+", tok) is not None


# ---------------------------------------------------------------------------------------------------------------
# Inputs of the coupled deck
# ---------------------------------------------------------------------------------------------------------------
def phases(deck):
    """(gas prefix, solid prefix) as hydra-MF assigns them: line 1 of INPUT/*phase.txt, 'ideal-gas' -> MOSE, a
    'solid' type that is not 'dispersed' -> FUSS (MF_Mod_Import)."""
    gas, solid = [], []
    idir = os.path.join(deck, "INPUT")
    for f in sorted(os.listdir(idir)):
        if not f.endswith("phase.txt"):
            continue
        prefix = f[: -len("phase.txt")]
        typ = (open(os.path.join(idir, f)).readline().split() or [""])[0]
        if "ideal-gas" in typ:
            gas.append(prefix)
        elif "solid" in typ and "dispersed" not in typ:
            solid.append(prefix)
    if len(gas) != 1:
        refuse("%s: %d ideal-gas phase files (INPUT/*phase.txt), hydra-MF needs exactly one" % (deck, len(gas)))
    if len(solid) != 1:
        refuse("%s: %d solid phase files (INPUT/*phase.txt), hydra-MF needs exactly one" % (deck, len(solid)))
    return gas[0], solid[0]


def read_bc(path):
    """The records of a bc.txt: a header of six integers (b i j k f type), then the record's data lines."""
    lines = open(path).read().split("\n")
    recs = []
    for n, l in enumerate(lines):
        t = l.split()
        if len(t) == 6 and all(is_int(x) for x in t):
            recs.append({"key": tuple(int(x) for x in t[:5]), "type": int(t[5]), "head": n, "data": []})
        elif l.strip():
            if not recs:
                refuse("%s: line %d precedes the first record" % (path, n + 1))
            recs[-1]["data"].append(n)
    return lines, recs


def connectivity(path, lines, rec):
    """(bs is js ks fs) of a 103/307 record: the first five of the nine integers of its data line."""
    if not rec["data"]:
        refuse("%s: the %d record %s has no connectivity line" % (path, rec["type"], rec["key"]))
    t = lines[rec["data"][0]].replace(",", " ").split()
    if len(t) < 9 or not all(is_int(x) for x in t[:9]):
        refuse("%s: the %d record %s: its line does not start with nine integers" % (path, rec["type"], rec["key"]))
    return tuple(int(x) for x in t[:5])


def read_ini(path):
    """{section: {key: value}} of a hydra INI ('key = value'; ';', '#', '!' start comments)."""
    secs, cur = {}, None
    for raw in open(path):
        line = re.split(r"[;#!]", raw, 1)[0].strip()
        if not line:
            continue
        m = re.fullmatch(r"\[([^\]]+)\]", line)
        if m:
            cur = m.group(1).strip()
            secs.setdefault(cur, {})
            continue
        if cur is not None and "=" in line:
            k, v = line.split("=", 1)
            secs[cur][k.strip()] = v.strip()
    return secs


def pairs_of(deck, gas, solid):
    """[(FUSS 307 key, MOSE 103 key)] in FUSS bc order, from the connectivity records, both ways."""
    fpath = os.path.join(deck, "INPUT", solid + "bc.txt")
    mpath = os.path.join(deck, "INPUT", gas + "bc.txt")
    flines, frecs = read_bc(fpath)
    mlines, mrecs = read_bc(mpath)
    mby = {}
    for r in mrecs:
        if r["key"] in mby:
            refuse("%s: two records for the face %s" % (mpath, r["key"]))
        mby[r["key"]] = r
    if any(r["type"] == 103 for r in frecs):
        refuse("%s: conjugate (103) faces beside the 307 ones: the adiabatic run would have to choose their wall "
               "(refused until a case needs it)" % fpath)
    pairs = []
    for r in frecs:
        if r["type"] != 307:
            continue
        mk = connectivity(fpath, flines, r)
        m = mby.get(mk)
        if m is None or m["type"] != 103:
            refuse("%s: the 307 face %s names %s, which is not a MOSE 103 face of %s" % (fpath, r["key"], mk, mpath))
        if connectivity(mpath, mlines, m) != r["key"]:
            refuse("%s: the MOSE 103 face %s does not name the FUSS 307 face %s back" % (mpath, mk, r["key"]))
        pairs.append((r["key"], mk))
    if not pairs:
        refuse("%s: no 307 face" % fpath)
    partners = set(p[1] for p in pairs)
    if len(partners) != len(pairs):
        refuse("%s: two 307 faces name the same MOSE face" % fpath)
    for r in mrecs:
        if r["type"] == 103 and r["key"] not in partners:
            refuse("%s: the MOSE 103 face %s has no FUSS 307 partner" % (mpath, r["key"]))
    return pairs, mpath, mlines, mrecs


# ---------------------------------------------------------------------------------------------------------------
# MOSE's thermo tables, as FLINT reads and interpolates them
# ---------------------------------------------------------------------------------------------------------------
class Thermo:
    """h_tab(Tmin:Tmax, s) of FLINT read_idealgas_thermo: Tecplot POINT zones, one per species, columns
    Temperature Cp Enthalpy Entropy dCp on a 1 K grid; a table that starts at 1 K gets a row 0 with h = 0."""

    def __init__(self, path):
        self.path, self.names, cols = path, [], []
        rows, n_expect = None, None
        for line in open(path):
            s = line.strip()
            if s.upper().startswith("ZONE"):
                m = re.search(r'T\s*=\s*"([^"]*)"', s)
                self.names.append(m.group(1) if m else "species%d" % (len(self.names) + 1))
                rows = []
                cols.append(rows)
                m = re.search(r"\bI\s*=\s*(\d+)", s)
                n_expect = int(m.group(1)) if m else None
                continue
            if rows is None:
                continue
            m = re.search(r"\bI\s*=\s*(\d+)", s)
            if m and not re.match(r"^[0-9.+-]", s):
                continue
            t = s.split()
            if len(t) >= 3:
                try:
                    rows.append((float(t[0]), float(t[2])))
                except ValueError:
                    pass
        if not cols:
            refuse("%s: no zone" % path)
        first, last = cols[0][0][0], cols[0][-1][0]
        self.Tmin, self.Tmax = int(round(first)), int(round(last))
        for z, rows in enumerate(cols):
            if (len(rows) != self.Tmax - self.Tmin + 1
                    or any(rows[n][0] != self.Tmin + n for n in range(len(rows)))):
                refuse("%s: zone %d is not on the 1 K grid %d..%d K of zone 1" % (path, z + 1, self.Tmin, self.Tmax))
        start = self.Tmin
        if self.Tmin == 1:
            self.Tmin = 0
        self.h = []
        for rows in cols:
            tab = {T: h for T, h in rows}
            if start == 1:
                tab[0] = 0.0
            self.h.append(tab)
        self.nsc = len(cols)

    def f_tabT(self, T, s):
        """FLINT Lib_ThermoTransport f_tabT: clamp to [Tmin, Tmax - 1], then V1 + (V2 - V1)(Tc - int(Tc))."""
        Tc = max(float(self.Tmin), min(T, float(self.Tmax - 1)))
        t1 = int(Tc)
        t2 = t1 + 1
        tdiff = Tc - t1
        t1 = max(self.Tmin, min(t1, self.Tmax))
        t2 = max(self.Tmin, min(t2, self.Tmax))
        v1, v2 = self.h[s][t1], self.h[s][t2]
        return v1 + (v2 - v1) * tdiff

    def mixture_enthalpy(self, T, y):
        """MOSE Lib_BC_Fluxes_GSI_Coupled Mixture_Enthalpy: sum_s y_s f_tabT(T, s), from 0, s = 1..nsc."""
        h = 0.0
        for s in range(self.nsc):
            h = h + y[s] * self.f_tabT(T, s)
        return h


# ---------------------------------------------------------------------------------------------------------------
# ORION Tecplot ASCII (BLOCK) files
# ---------------------------------------------------------------------------------------------------------------
def read_tec(path):
    """[(zone name, I, J, K, {var: [values]})] of an ORION ASCII file, every zone: nodal x y z, the rest cell
    centred, Fortran order, one value per line."""
    text = open(path).read().split("\n")
    names, zones, n = None, [], 0
    while n < len(text):
        s = text[n].strip()
        if s.upper().startswith("VARIABLES"):
            names = [v.strip('"') for v in s.split("=", 1)[1].replace(",", " ").split()]
            n += 1
            continue
        if s.upper().startswith("ZONE"):
            if names is None:
                refuse("%s: a zone before VARIABLES" % path)
            m = re.search(r"\bT\s*=\s*\"?([^\",]+)\"?\s*,", s)
            zname = m.group(1).strip() if m else "zone%d" % (len(zones) + 1)
            dims = [int(re.search(r"\b%s\s*=\s*(\d+)" % d, s).group(1)) for d in ("I", "J", "K")]
            nn = dims[0] * dims[1] * dims[2]
            nc = max(dims[0] - 1, 1) * max(dims[1] - 1, 1) * max(dims[2] - 1, 1)
            m = re.search(r"\[(\d+)-(\d+)\]\s*=\s*CELLCENTERED", s, re.I)
            first_cc = int(m.group(1)) if m else 4
            n += 1
            vals = {}
            for v, name in enumerate(names, start=1):
                cnt = nc if v >= first_cc else nn
                block = []
                while len(block) < cnt:
                    if n >= len(text):
                        refuse("%s: zone %s ends before its variable %s" % (path, zname, name))
                    block.extend(float(x) for x in text[n].split())
                    n += 1
                if len(block) != cnt:
                    refuse("%s: zone %s, variable %s: %d values, %d expected" % (path, zname, name, len(block), cnt))
                vals[name] = block
            zones.append((zname, dims, vals))
            continue
        n += 1
    return names or [], zones


def cell_index(dims, i, j, k):
    ni, nj = max(dims[0] - 1, 1), max(dims[1] - 1, 1)
    return (i - 1) + ni * ((j - 1) + nj * (k - 1))


def wall_cell(f, i, j, k):
    """IO_Wall Extract_Properties_From_BC: the in-plane cell of a face's zone (faces 1/2 (1,j,k), 3/4 (i,1,k),
    5/6 (i,j,1))."""
    return {1: (1, j, k), 2: (1, j, k), 3: (i, 1, k), 4: (i, 1, k), 5: (i, j, 1), 6: (i, j, 1)}[f]


# ---------------------------------------------------------------------------------------------------------------
# prepare
# ---------------------------------------------------------------------------------------------------------------
def set_keys(lines, sec, updates):
    """lines of an INI section (header first): set each key of updates, appending the missing ones."""
    out, done = [lines[0]], set()
    for l in lines[1:]:
        k = l.split("=", 1)[0].strip() if "=" in l.split(";", 1)[0] else None
        if k in updates:
            out.append("%s = %s" % (k, updates[k]))
            done.add(k)
        else:
            out.append(l)
    while len(out) > 1 and not out[-1].strip():
        out.pop()
    for k, v in updates.items():
        if k not in done:
            out.append("%s = %s" % (k, v))
    return out


def steady_ini(src, n_iter, res):
    """The deck's [MOSE-*] sections, made steady; [MOSE-Coupled-Wall] dropped."""
    sections, cur = [], None
    for raw in open(src).read().split("\n"):
        m = re.match(r"\s*\[([^\]]+)\]", raw)
        if m:
            cur = [raw]
            sections.append((m.group(1).strip(), cur))
            continue
        if cur is not None:
            cur.append(raw)
    want = {
        "MOSE-Parameters": {"newrun": "true", "res-threshold": "%g" % res, "iter-threshold": "%d" % n_iter},
        "MOSE-Numerics": {"time-accurate": "false"},
        "MOSE-IO": {"wall-variables": "mech thermal"},
    }
    out, seen = ["; Steady adiabatic-wall MOSE run, written by hr_producer.py prepare from %s" % os.path.abspath(src),
                 "; the coupled deck's [MOSE-*] sections, steady, without [MOSE-Coupled-Wall].", ""], set()
    for name, lines in sections:
        if not name.startswith("MOSE-") or name == "MOSE-Coupled-Wall":
            continue
        seen.add(name)
        out += set_keys(lines, name, want.get(name, {})) + [""]
    for name, upd in want.items():
        if name not in seen:
            out += ["[%s]" % name] + ["%s = %s" % kv for kv in upd.items()] + [""]
    return "\n".join(out)


def prepare(args):
    deck, adir = os.path.abspath(args.deck), os.path.abspath(args.adiabatic)
    gas, solid = phases(deck)
    pairs, mpath, mlines, mrecs = pairs_of(deck, gas, solid)
    if os.path.exists(adir):
        refuse("%s exists: prepare writes a new directory" % adir)
    os.makedirs(os.path.join(adir, "INPUT"))
    idir = os.path.join(deck, "INPUT")
    copied, source = {}, {}
    for f in sorted(os.listdir(idir)):
        if f.startswith(gas) and f != gas + "bc.txt" and os.path.isfile(os.path.join(idir, f)):
            dst = os.path.join(adir, "INPUT", f[len(gas):])
            shutil.copyfile(os.path.join(idir, f), dst)
            copied[f[len(gas):]] = md5(dst)
            source[f] = md5(os.path.join(idir, f))
    source[gas + "bc.txt"] = md5(mpath)
    partners = set(p[1] for p in pairs)
    lines = list(mlines)
    for r in mrecs:
        if r["type"] == 103 and r["key"] in partners:
            h = lines[r["head"]]
            lines[r["head"]] = h[: h.rstrip().rfind("103")] + "301"
            lines[r["data"][0]] = ADIABATIC_301
    bc = os.path.join(adir, "INPUT", "bc.txt")
    open(bc, "w").write("\n".join(lines))
    copied["bc.txt"] = md5(bc)
    open(os.path.join(adir, "input.ini"), "w").write(steady_ini(os.path.join(deck, "input.ini"), args.iter, args.res))
    meta = {"tool": "hr_producer.py", "version": VERSION, "coupled_deck": deck, "gas_prefix": gas,
            "solid_prefix": solid, "iter": args.iter, "res": args.res, "md5_adiabatic_inputs": copied,
            "md5_deck_gas_inputs": source, "pairs_fuss307_mose103": [[list(a), list(b)] for a, b in pairs]}
    json.dump(meta, open(os.path.join(adir, "hr-producer.json"), "w"), indent=1)
    print("hr_producer prepare: %s (%d partner faces 301, q = 0; %d input files); run MOSE standalone there"
          % (adir, len(pairs), len(copied)))


# ---------------------------------------------------------------------------------------------------------------
# produce
# ---------------------------------------------------------------------------------------------------------------
def composition_ini(abl, nsc):
    """[HYDRA-Ablation] edge-gas under hydra's rules (MF_Lib_Ablation Setup_Ablation_Coupling)."""
    v = abl.get("edge-gas", "none")
    if v.lower() == "none":
        if nsc != 1:
            refuse("[HYDRA-Ablation] edge-gas is required with more than one MOSE species")
        return [1.0]
    try:
        y = [float(x) for x in v.split()]
    except ValueError:
        refuse("[HYDRA-Ablation] edge-gas: one mass fraction per MOSE species, blank-separated: %r" % v)
    if len(y) != nsc:
        refuse("[HYDRA-Ablation] edge-gas: %d values for %d MOSE species" % (len(y), nsc))
    if any(not (x >= 0.0) for x in y) or abs(sum(y) - 1.0) > 1e-10:
        refuse("[HYDRA-Ablation] edge-gas: the mass fractions must be >= 0 and sum to 1: %r" % v)
    return y


def qrad_of(args, keys):
    if args.qrad is not None and args.qrad_file is not None:
        refuse("--qrad and --qrad-file together")
    if args.qrad is not None:
        if not (args.qrad >= 0.0) or math.isinf(args.qrad):
            refuse("--qrad must be finite and >= 0")
        return {k: args.qrad for k in keys}, "uniform %.17g W/m2 (--qrad)" % args.qrad
    if args.qrad_file is None:
        return {k: 0.0 for k in keys}, "0 (no --qrad / --qrad-file)"
    q = {}
    for line in open(args.qrad_file):
        s = line.strip()
        if not s or s.startswith("#") or s.startswith("//"):
            continue
        t = s.replace(",", " ").split()
        try:
            k, v = tuple(int(x) for x in t[:5]), float(t[5])
        except (ValueError, IndexError):
            refuse("%s: a row is not \"b i j k f q_rad\": %s" % (args.qrad_file, s))
        if k not in keys:
            refuse("%s: a row names no 307 face: %s" % (args.qrad_file, s))
        if k in q:
            refuse("%s: a 307 face has two rows: %s" % (args.qrad_file, s))
        if not (v >= 0.0) or math.isinf(v):
            refuse("%s: q_rad must be finite and >= 0: %s" % (args.qrad_file, s))
        q[k] = v
    missing = [k for k in keys if k not in q]
    if missing:
        refuse("%s: no row for the 307 face %s" % (args.qrad_file, missing[0]))
    return q, "from %s" % os.path.abspath(args.qrad_file)


def produce(args):
    deck, adir = os.path.abspath(args.deck), os.path.abspath(args.adiabatic)
    jpath = os.path.join(adir, "hr-producer.json")
    if not os.path.isfile(jpath):
        refuse("%s: no hr-producer.json (run prepare first)" % adir)
    meta = json.load(open(jpath))
    for f, h in meta["md5_adiabatic_inputs"].items():
        p = os.path.join(adir, "INPUT", f)
        if not os.path.isfile(p) or md5(p) != h:
            refuse("%s: not the file prepare wrote (md5): the run is on other inputs" % p)
    for f, h in meta["md5_deck_gas_inputs"].items():
        p = os.path.join(deck, "INPUT", f)
        if not os.path.isfile(p) or md5(p) != h:
            refuse("%s: changed since prepare (md5): prepare and run again" % p)
    gas, solid = phases(deck)
    pairs, _, _, _ = pairs_of(deck, gas, solid)
    if [[list(a), list(b)] for a, b in pairs] != meta["pairs_fuss307_mose103"]:
        refuse("%s: the face pairs differ from those prepare recorded" % deck)
    ini = read_ini(os.path.join(deck, "input.ini"))
    abl = ini.get("HYDRA-Ablation", {})
    try:
        datum = float(abl.get("enthalpy-datum", "0.0").replace("d", "e").replace("D", "e"))
    except ValueError:
        refuse("[HYDRA-Ablation] enthalpy-datum is not a number: %r" % abl.get("enthalpy-datum"))
    thermo_path = os.path.join(deck, "INPUT", gas + "thermo.dat")
    th = Thermo(thermo_path)

    wnames, wzones = read_tec(os.path.join(adir, "OUTPUT", "wall.tec"))
    if "Tw" not in wnames:
        refuse("%s: no Tw column: run with [MOSE-IO] wall-variables containing 'thermal'"
               % os.path.join(adir, "OUTPUT", "wall.tec"))
    wall = {z[0]: z for z in wzones}
    fnames, fzones = read_tec(os.path.join(adir, "OUTPUT", "field.tec"))
    if "T" not in fnames:
        refuse("%s: no T column" % os.path.join(adir, "OUTPUT", "field.tec"))
    rho_names = ["rho(%d)" % (s + 1) for s in range(th.nsc)]
    if args.composition == "adiabatic" and any(r not in fnames for r in rho_names):
        refuse("%s: the species densities %s are not all there" % (os.path.join(adir, "OUTPUT", "field.tec"), rho_names))
    if args.pw_file is not None and "pw" not in wnames:
        refuse("%s: no pw column: run with [MOSE-IO] wall-variables containing 'mech'"
               % os.path.join(adir, "OUTPUT", "wall.tec"))

    def field_zone(b):
        for z in fzones:
            if z[0] in ("Block%d" % b, "B%d" % b):
                return z
        if b <= len(fzones):
            return fzones[b - 1]
        refuse("field.tec has no zone for block %d" % b)

    y_ini = composition_ini(abl, th.nsc) if args.composition == "ini" else None
    keys = [a for a, _ in pairs]
    q, qnote = qrad_of(args, keys)
    rows, taw_all, h298, pws = [], [], [], []
    for fkey, mkey in pairs:
        b, i, j, k, f = mkey
        zname = "B%dF%d" % (b, f)
        if zname not in wall:
            refuse("wall.tec has no zone %s: the partner %s is not a viscous wall of the adiabatic run (301 expected)"
                   % (zname, mkey))
        _, dims, vals = wall[zname]
        Is, Js, Ks = wall_cell(f, i, j, k)
        taw = vals["Tw"][cell_index(dims, Is, Js, Ks)]
        if not (math.isfinite(taw) and taw > 0.0):
            refuse("the partner %s of the 307 face %s: T_aw = %r (not an adiabatic 301 face?)" % (mkey, fkey, taw))
        if args.pw_file is not None:
            pw = vals["pw"][cell_index(dims, Is, Js, Ks)]
            if not (math.isfinite(pw) and pw > 0.0):
                refuse("the partner %s of the 307 face %s: p_w = %r in wall.tec" % (mkey, fkey, pw))
            pws.append((fkey, pw))
        if taw < th.Tmin or taw > th.Tmax - 1:
            refuse("the partner %s: T_aw = %.6f K outside [%d, %d] of %s (MOSE would clamp it silently)"
                   % (mkey, taw, th.Tmin, th.Tmax - 1, thermo_path))
        _, fdims, fvals = field_zone(b)
        c = cell_index(fdims, i, j, k)
        tcell = fvals["T"][c]
        if abs(taw - tcell) > 1e-13 * abs(tcell):
            refuse("the partner %s: wall Tw %.17g and boundary-cell T %.17g differ (wrong zone or cell?)"
                   % (mkey, taw, tcell))
        if y_ini is None:
            rho = [fvals[r][c] for r in rho_names]
            tot = 0.0
            for r in rho:
                tot = tot + r
            y = [r / tot for r in rho]
        else:
            y = y_ini
        hr = th.mixture_enthalpy(taw, y) + datum
        rows.append((fkey, hr, q[fkey], y))
        taw_all.append(taw)
        h298.append(th.mixture_enthalpy(298.15, y) + datum)

    resid = "none"
    rh = os.path.join(adir, "OUTPUT", "residual-history.dat")
    if os.path.isfile(rh):
        last = [l for l in open(rh).read().split("\n") if l.strip()]
        resid = " ".join(last[-1].split()) if last else "empty"
    out = args.output or os.path.join(deck, "INPUT", abl.get("wall-file", "none"))
    if os.path.basename(out) == "none":
        refuse("no output file: give -o or set [HYDRA-Ablation] wall-file in the coupled deck")
    if args.pw_file is not None and os.path.abspath(args.pw_file) == os.path.abspath(out):
        refuse("--pw-file %s is the wall-file itself" % args.pw_file)
    cols = "" if y_ini is not None else ", y_1..y_%d (h_ew's composition, %s)" % (th.nsc, " ".join(th.names))
    with open(out, "w") as fh:
        fh.write("// [HYDRA-Ablation] wall-file written by hr_producer.py v%d (hydra tools/): b i j k f of each FUSS 307 "
                 "face, h_r [J/kg], q_rad [W/m2]%s\n" % (VERSION, cols))
        fh.write("// adiabatic run: %s; last residual-history row: %s\n" % (adir, resid))
        fh.write("// T_aw [K]: min %.6f, max %.6f over %d faces\n" % (min(taw_all), max(taw_all), len(rows)))
        fh.write("// composition: %s\n" % ("[HYDRA-Ablation] edge-gas = %s" % abl.get("edge-gas", "none")
                                          if y_ini is not None else "each partner's boundary cell in the adiabatic run"))
        fh.write("// enthalpy-datum = %.17g J/kg; h_edge(298.15 K) + datum: min %.6e, max %.6e J/kg "
                 "(about 0 for an undissociated edge in the B' tables' datum)\n" % (datum, min(h298), max(h298)))
        fh.write("// thermo: %s md5 %s\n" % (thermo_path, md5(thermo_path)))
        fh.write("// q_rad: %s\n" % qnote)
        for fkey, hr, qr, y in rows:
            line = "%d %d %d %d %d %.17g %.17g" % (fkey + (hr, qr))
            if y_ini is None:
                line += "".join(" %.17g" % v for v in y)
            fh.write(line + "\n")
    print("hr_producer produce: %s (%d faces; T_aw %.4f..%.4f K; h_r %.6e..%.6e J/kg)"
          % (out, len(rows), min(taw_all), max(taw_all), min(r[1] for r in rows), max(r[1] for r in rows)))
    if args.pw_file is None:
        return
    wtec = os.path.join(adir, "OUTPUT", "wall.tec")
    with open(args.pw_file, "w") as fh:
        fh.write("// [HYDRA-Ablation] wall-pressure-file written by hr_producer.py v%d (hydra tools/): b i j k f of each FUSS "
                 "307 face, p_w [Pa]\n" % VERSION)
        fh.write("// adiabatic run: %s; last residual-history row: %s\n" % (adir, resid))
        fh.write("// p_w: each partner's wall pressure in %s (column pw), ONE snapshot (the run's last output): a steady "
                 "MOSE run's wall pressure still oscillates about its mean (test/coupled-307-n2stag's adiabatic run, "
                 "404 inlet: a decaying +-95 Pa, about 1e-3 of p_w); a constant reference, not a converged value\n"
                 % wtec)
        fh.write("// p_w [Pa]: min %.6f, max %.6f over %d faces\n" % (min(v for _, v in pws), max(v for _, v in pws),
                                                                     len(pws)))
        for fkey, pw in pws:
            fh.write("%d %d %d %d %d %.17g\n" % (fkey + (pw,)))
    print("hr_producer produce: %s (%d faces; p_w %.6f..%.6f Pa; [HYDRA-Ablation] wall-pressure-file)"
          % (args.pw_file, len(pws), min(v for _, v in pws), max(v for _, v in pws)))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd")
    sub.required = True                 # (Python 3.6: no required= keyword)
    p = sub.add_parser("prepare")
    p.add_argument("deck")
    p.add_argument("adiabatic")
    p.add_argument("--iter", type=int, default=200000)
    p.add_argument("--res", type=float, default=1e-8)
    p = sub.add_parser("produce")
    p.add_argument("deck")
    p.add_argument("adiabatic")
    p.add_argument("--qrad", type=float)
    p.add_argument("--qrad-file")
    p.add_argument("--composition", choices=("adiabatic", "ini"), default="adiabatic")
    p.add_argument("-o", "--output")
    p.add_argument("--pw-file")
    args = ap.parse_args(argv)
    try:
        (prepare if args.cmd == "prepare" else produce)(args)
    except Refusal as e:
        print("[ERROR] hr_producer: %s" % e, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
