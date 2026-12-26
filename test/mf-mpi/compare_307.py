#!/usr/bin/env python3
"""
FUSS's outputs of two runs of one coupled-307 deck, value by value, for the 1- vs N-rank
gate (c307_1vN.sh).

    usage: compare_307.py <run_A> <run_B> [--tol 1e-11] [--floor 1e-6]

run_A and run_B are case directories (their OUTPUT/ is read). The variables of the gate:

    T                      plate-field*.tec   Tecplot BLOCK zones, the cell-centred T
    Tw mdot_pg mdot_ch     plate-wall*.tec    the wall zones
    T_w mdot_pg mdot_ch    plate-seb.txt      a row per 307 face at every FUSS output; the rows
    (and the time column)                     are matched per face (b i j k f), in time order

A pair of values passes when |a - b| <= tol * max(|a|, |b|, floor * s), s the largest
|value| of that variable in run_A's file: a relative tolerance, which 0 = 0 passes and
which holds the values far below the variable's scale to tol * floor * s. A PASS or FAIL
line per variable and file group, with the worst ratio |a - b| / max(|a|, |b|, floor * s)
and where it is; exit 1 on any FAIL, and on a file, zone, face, row or value count that
differs between the runs.
"""
import argparse
import glob
import os
import re
import sys


class Mismatch(Exception):
    pass


def number(tok):
    return float(tok.replace("D", "E").replace("d", "e"))


def parse_tec(path):
    """[(zone title, {variable: [values]})] of a Tecplot ASCII file written BLOCK."""
    names, zones, cur = None, [], None
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            u = s.upper()
            if u.startswith("VARIABLES"):
                names = s.split("=", 1)[1].replace('"', " ").replace(",", " ").split()
                continue
            if u.startswith("ZONE"):
                cur = {"header": s, "vals": []}
                zones.append(cur)
                continue
            if u.startswith("DATASETAUXDATA"):
                continue    # FUSS's restart counters after the last zone: no values
            if cur is not None:
                cur["vals"].extend(number(t) for t in s.split())
    if names is None:
        raise Mismatch("%s: no VARIABLES line" % path)
    out = []
    for z in zones:
        h = z["header"]
        m = re.search(r'ZONE\s+T\s*=\s*"?([^",]+)', h, re.I)
        title = m.group(1).strip() if m else "?"
        dims = {}
        for key in ("I", "J", "K"):
            m = re.search(r"[\s,]%s\s*=\s*(\d+)" % key, h)
            dims[key] = int(m.group(1)) if m else 1
        loc = ["NODAL"] * len(names)
        m = re.search(r"VARLOCATION\s*=\s*\(([^)]*)\)", h, re.I)
        if m:
            for rng, kind in re.findall(r"\[([\d,\-\s]+)\]\s*=\s*(\w+)", m.group(1)):
                for part in rng.split(","):
                    lo, _, hi = part.strip().partition("-")
                    for v in range(int(lo), int(hi or lo) + 1):
                        loc[v - 1] = kind.upper()
        nodal = dims["I"] * dims["J"] * dims["K"]
        cell = max(dims["I"] - 1, 1) * max(dims["J"] - 1, 1) * max(dims["K"] - 1, 1)
        counts = [cell if l.startswith("CELL") else nodal for l in loc]
        if sum(counts) != len(z["vals"]):
            raise Mismatch("%s zone %s: %d values, its header says %d" % (path, title, len(z["vals"]), sum(counts)))
        data, k = {}, 0
        for name, n in zip(names, counts):
            data[name] = z["vals"][k:k + n]
            k += n
        out.append((title, data))
    return out


def parse_seb(path):
    """Column names, and per face (b, i, j, k, f) its rows in file order, of plate-seb.txt."""
    names, faces = None, {}
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                names = s[1:].split()
                continue
            if names is None:
                raise Mismatch("%s: a row before the header" % path)
            row = [number(t) for t in s.split()]
            key = tuple(int(row[names.index(c)]) for c in ("b", "i", "j", "k", "f"))
            faces.setdefault(key, []).append(row)
    if names is None:
        raise Mismatch("%s: no header line" % path)
    return names, faces


class Worst:
    """The worst ratio of a variable over a file group, and where it is."""

    def __init__(self, tol, floor):
        self.tol, self.floor = tol, floor
        self.ratio, self.where, self.n = 0.0, "", 0

    def add(self, a_vals, b_vals, where):
        """where(n): the place of value n (from 0), for the message."""
        if len(a_vals) != len(b_vals):
            raise Mismatch("%s: %d values against %d" % (where(0), len(a_vals), len(b_vals)))
        s = self.floor * max((abs(x) for x in a_vals), default=0.0)
        for n, (a, b) in enumerate(zip(a_vals, b_vals)):
            d = abs(a - b)
            if d == 0.0:
                continue
            den = max(abs(a), abs(b), s)
            r = d / den if den > 0.0 else float("inf")
            if not r <= self.ratio:          # a NaN gives r = inf
                self.ratio, self.where = r, "%s (%.17g vs %.17g)" % (where(n), a, b)
        self.n += len(a_vals)

    def line(self, label):
        ok = self.ratio <= self.tol
        at = " at %s" % self.where if self.where else ""
        return ok, "%s  %-30s %8d values, worst %.2e%s" % ("PASS" if ok else "FAIL", label, self.n, self.ratio, at)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    ap.add_argument("run_a")
    ap.add_argument("run_b")
    ap.add_argument("--tol", type=float, default=1e-11)
    ap.add_argument("--floor", type=float, default=1e-6)
    args = ap.parse_args()
    oa, ob = os.path.join(args.run_a, "OUTPUT"), os.path.join(args.run_b, "OUTPUT")
    lines, ok_all = [], True

    try:
        for pattern, wanted in (("plate-field*.tec", ["T"]), ("plate-wall*.tec", ["Tw", "mdot_pg", "mdot_ch"])):
            fa = sorted(os.path.basename(p) for p in glob.glob(os.path.join(oa, pattern)))
            fb = sorted(os.path.basename(p) for p in glob.glob(os.path.join(ob, pattern)))
            if not fa or fa != fb:
                raise Mismatch("%s: %s in A, %s in B" % (pattern, fa, fb))
            worst = {v: Worst(args.tol, args.floor) for v in wanted}
            for f in fa:
                za, zb = parse_tec(os.path.join(oa, f)), parse_tec(os.path.join(ob, f))
                if [t for t, _ in za] != [t for t, _ in zb]:
                    raise Mismatch("%s: zones %s in A, %s in B" % (f, [t for t, _ in za], [t for t, _ in zb]))
                for v in wanted:
                    # the scale of the floor is the variable's over the whole file: one Worst.add per file
                    a_all, b_all, at = [], [], []
                    for (t, da), (_, db) in zip(za, zb):
                        if v not in da or v not in db:
                            raise Mismatch("%s zone %s: no variable %s" % (f, t, v))
                        a_all += da[v]
                        b_all += db[v]
                        at += [(t, n + 1) for n in range(len(da[v]))]
                    worst[v].add(a_all, b_all, lambda n, f=f, at=at: "%s zone %s value %d" % ((f,) + at[min(n, len(at) - 1)]))
            for v in wanted:
                ok, ln = worst[v].line("%s  %s (%d files)" % (v, pattern, len(fa)))
                ok_all &= ok
                lines.append(ln)

        pa, pb = os.path.join(oa, "plate-seb.txt"), os.path.join(ob, "plate-seb.txt")
        na, fa = parse_seb(pa)
        nb, fb = parse_seb(pb)
        if na != nb or sorted(fa) != sorted(fb):
            raise Mismatch("plate-seb.txt: the columns or the faces differ")
        for v in ("time", "T_w", "mdot_pg", "mdot_ch"):
            c = na.index(v)
            w = Worst(args.tol, args.floor)
            a_all, b_all, at = [], [], []
            for key in sorted(fa):
                if len(fa[key]) != len(fb[key]):
                    raise Mismatch("plate-seb.txt face %s: %d rows in A, %d in B" % (key, len(fa[key]), len(fb[key])))
                a_all += [r[c] for r in fa[key]]
                b_all += [r[c] for r in fb[key]]
                at += [(" ".join(map(str, key)), n + 1) for n in range(len(fa[key]))]
            w.add(a_all, b_all, lambda n, at=at: "plate-seb.txt face %s row %d" % at[min(n, len(at) - 1)])
            ok, ln = w.line("%s  plate-seb.txt (%d faces)" % (v, len(fa)))
            ok_all &= ok
            lines.append(ln)
    except (Mismatch, OSError, ValueError) as e:
        lines.append("FAIL  %s" % e)
        ok_all = False

    print("\n".join(lines))
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
