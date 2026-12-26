#!/usr/bin/env python3
"""
P1: tools/hr_producer.py maps and converts exactly, no solver run.

    python3 hr_producer_check.py [SCRATCH]            (default /tmp/hr-producer-check-$USER)
    HR_PRODUCER_SELFTEST=1 python3 hr_producer_check.py [SCRATCH]

The coupled-307 deck (generate.py) and a variant whose 150 FUSS 307 records are in reverse order; for each, prepare, then a
SYNTHETIC adiabatic run in ORION's layout (OUTPUT/wall.tec zone B1F3 with Tw(i) = 300 + 0.37 i + 1e-3 i^2 K at the MOSE face
(1, i, 1, 1, 3), 300.371..378.0 K, and OUTPUT/field.tec with that T in the boundary cells), then produce. Expected, computed
here from the decks' connectivity records and nothing of the tool: one row per FUSS 307 face, in FUSS bc order,
h_r = 1004.5 Tw - 1004.5 * 298.15 to 1e-12 relative (the air table is cp T with cp = 1004.5; enthalpy-datum is
-1004.5 * 298.15), q_rad = 0, y_1 = 1. Then the tool's refusals, each with its text and exit 1.

The selftest makes three one-change copies of the tool and expects P1 to fail on each: (i) faces paired by position (and
the reciprocity check off), on the reversed deck: 150 of 150 rows wrong; (ii) the datum dropped: every row off by
1004.5 * 298.15; (iii) qw read for Tw: T_aw = 0, refused.
Prints PASS/FAIL lines; exits non-zero on a failure.
"""
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TOOL = os.path.join(ROOT, "tools", "hr_producer.py")
CP, T_REF = 1004.5, 298.15
NI, NJ = 150, 90                       # gas cells of the plate case (block 1)


def tw(i):
    return 300.0 + 0.37 * i + 1e-3 * i * i


def run(cmd):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    return p.returncode, p.stdout


def records(path):
    """[(header ints, data line)] of a bc.txt."""
    lines = open(path).read().split("\n")
    out = []
    for n, l in enumerate(lines):
        t = l.split()
        if len(t) == 6 and all(x.lstrip("-").isdigit() for x in t):
            out.append((tuple(int(x) for x in t), lines[n + 1] if n + 1 < len(lines) else ""))
    return out


def expected_rows(deck):
    """{FUSS 307 face: (position, MOSE partner)} from the deck's own records."""
    exp = {}
    for n, (h, data) in enumerate(r for r in records(os.path.join(deck, "INPUT", "plate-bc.txt")) if r[0][5] == 307):
        c = tuple(int(x) for x in data.replace(",", " ").split()[:5])
        exp[h[:5]] = (n, c)
    return exp


def reverse_307(deck, out):
    """A copy of deck with the 307 records of plate-bc.txt in reverse order (each record with its data line)."""
    shutil.copytree(deck, out)
    p = os.path.join(out, "INPUT", "plate-bc.txt")
    lines = open(p).read().split("\n")
    blocks, other, n = [], [], 0
    first = None
    while n < len(lines):
        t = lines[n].split()
        if len(t) == 6 and t[5] == "307":
            if first is None:
                first = len(other)
            blocks.append(lines[n:n + 2])
            n += 2
            continue
        other.append(lines[n])
        n += 1
    blocks.reverse()
    new = other[:first] + [l for b in blocks for l in b] + other[first:]
    open(p, "w").write("\n".join(new))


def write_outputs(adir, tw_of=tw, t_cell_of=None, thermal=True):
    """Synthetic OUTPUT/{wall,field}.tec in ORION's ASCII layout (BLOCK, nodal x y z, the rest cell centred, one value per
    line), the gas block 151 x 91 x 2 nodes; T of the boundary cells j = 1 = Tw (or t_cell_of)."""
    o = os.path.join(adir, "OUTPUT")
    os.makedirs(o, exist_ok=True)
    t_cell_of = t_cell_of or tw_of
    fmt = " %.15E"
    nn, nc = (NI + 1) * (NJ + 1) * 2, NI * NJ
    with open(os.path.join(o, "field.tec"), "w") as fh:
        fh.write(" VARIABLES = x y z   rho(1)   u   v   w   p   T   g   R\n")
        fh.write(" ZONE  T = Block1, I=%d, J=%d, K=2, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-11]=CELLCENTERED), "
                 "SOLUTIONTIME=0.100000000000000E+005, STRANDID = 0\n" % (NI + 1, NJ + 1))
        for _ in range(3):
            fh.write((fmt % 0.0 + "\n") * nn)
        cells = {"rho(1)": lambda i, j: 1.2, "u": lambda i, j: 0.0, "v": lambda i, j: 0.0, "w": lambda i, j: 0.0,
                 "p": lambda i, j: 102828.0, "T": lambda i, j: t_cell_of(i) if j == 1 else 293.0,
                 "g": lambda i, j: 1.4, "R": lambda i, j: 287.0}
        for v in ("rho(1)", "u", "v", "w", "p", "T", "g", "R"):
            fh.write("".join(fmt % cells[v](i, j) + "\n" for j in range(1, NJ + 1) for i in range(1, NI + 1)))
    names = '"y+" "tauX" "tauY" "tauZ" "pw"' + (' "Tw" "qw"' if thermal else "")
    nv = 3 + 5 + (2 if thermal else 0)
    with open(os.path.join(o, "wall.tec"), "w") as fh:
        fh.write(" VARIABLES = x y z %s\n" % names)
        fh.write(" ZONE  T = B1F3, I=%d, J=1, K=2, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-%d]=CELLCENTERED), "
                 "SOLUTIONTIME=0.100000000000000E+005, STRANDID = 0\n" % (NI + 1, nv))
        for _ in range(3):
            fh.write((fmt % 0.0 + "\n") * ((NI + 1) * 2))
        for _ in range(5):
            fh.write((fmt % 0.0 + "\n") * NI)
        if thermal:
            fh.write("".join(fmt % tw_of(i) + "\n" for i in range(1, NI + 1)))
            fh.write((fmt % 0.0 + "\n") * NI)
    open(os.path.join(o, "residual-history.dat"), "w").write("   10000   -0.1E+01    0.9E-08\n")


def check_p1(tool, deck, scratch, tag):
    """prepare + synthetic run + produce; the failures as a list of strings."""
    adir = os.path.join(scratch, "adiabatic-" + tag)
    out = os.path.join(scratch, "wall-" + tag + ".dat")
    rc, txt = run([sys.executable, tool, "prepare", deck, adir])
    if rc != 0:
        return ["prepare exit %d: %s" % (rc, txt.strip().split("\n")[-1])]
    write_outputs(adir)
    rc, txt = run([sys.executable, tool, "produce", deck, adir, "-o", out])
    if rc != 0:
        return ["produce exit %d: %s" % (rc, txt.strip().split("\n")[-1])]
    exp = expected_rows(deck)
    rows = [l.split() for l in open(out) if l.strip() and not l.startswith("//")]
    fails, seen, wrong = [], set(), 0
    if len(rows) != len(exp):
        fails.append("%d rows for %d FUSS 307 faces" % (len(rows), len(exp)))
    for n, r in enumerate(rows):
        key = tuple(int(x) for x in r[:5])
        if key not in exp:
            fails.append("a row names no 307 face: %s" % " ".join(r))
            continue
        if key in seen:
            fails.append("two rows for %s" % (key,))
        seen.add(key)
        pos, partner = exp[key]
        hr, qr, y = float(r[5]), float(r[6]), [float(v) for v in r[7:]]
        want = CP * tw(partner[1]) - CP * T_REF
        if pos != n:
            fails.append("row %d is the face of FUSS bc position %d" % (n, pos))
        if abs(hr - want) > 1e-12 * abs(want):
            wrong += 1
        if qr != 0.0 or y != [1.0]:
            fails.append("q_rad %r, y %r for %s" % (qr, y, key))
    if wrong:
        fails.append("%d of %d rows: h_r off the expected cp (Tw - 298.15) by more than 1e-12" % (wrong, len(rows)))
    return fails


def demo(name, cmd, text, results):
    rc, txt = run(cmd)
    ok = rc == 1 and text in txt
    results.append(ok)
    print("%s  refusal: %s (exit %d)%s" % ("PASS" if ok else "FAIL", name, rc,
                                           "" if ok else ": " + txt.strip().split("\n")[-1]))


def main():
    scratch = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "/tmp/hr-producer-check-%s" % os.environ.get("USER", "u"))
    if os.path.isdir(scratch):
        shutil.rmtree(scratch)
    os.makedirs(scratch)
    deck = os.path.join(scratch, "deck")
    rc, txt = run([sys.executable, os.path.join(HERE, "generate.py"), deck])
    if rc != 0:
        print("FAIL  generate.py: %s" % txt)
        return 1
    rev = os.path.join(scratch, "deck-reversed")
    reverse_307(deck, rev)

    if os.environ.get("HR_PRODUCER_SELFTEST") == "1":
        src = open(TOOL).read()
        reds = [
            ("(i) faces paired by position, reversed deck", rev, [
                ('        mk = connectivity(fpath, flines, r)\n',
                 '        mk = [x for x in mrecs if x["type"] == 103][len(pairs)]["key"]\n'),
                ('        if connectivity(mpath, mlines, m) != r["key"]:\n', '        if False:\n')]),
            ("(ii) the datum dropped", deck, [
                ('        hr = th.mixture_enthalpy(taw, y) + datum\n', '        hr = th.mixture_enthalpy(taw, y)\n')]),
            ("(iii) qw read for Tw", deck, [
                ('        taw = vals["Tw"][cell_index(dims, Is, Js, Ks)]\n',
                 '        taw = vals["qw"][cell_index(dims, Is, Js, Ks)]\n')]),
        ]
        rc = 0
        for n, (name, d, patches) in enumerate(reds):
            s = src
            for old, new in patches:
                assert s.count(old) == 1, ("selftest patch does not match once", old)
                s = s.replace(old, new)
            t = os.path.join(scratch, "red%d_hr_producer.py" % n)
            open(t, "w").write(s)
            fails = check_p1(t, d, scratch, "red%d" % n)
            print("%s  selftest %s: P1 %s" % ("PASS" if fails else "FAIL", name,
                                              "fails: " + "; ".join(fails[:2]) if fails else "passes (the gate is blind)"))
            rc |= 0 if fails else 1
        return rc

    results = []
    for tag, d in (("deck", deck), ("reversed", rev)):
        fails = check_p1(TOOL, d, scratch, tag)
        results.append(not fails)
        print("%s  P1 %s: %s" % ("PASS" if not fails else "FAIL", tag,
                                 "150 rows, FUSS bc order, h_r exact to 1e-12, q_rad 0, y 1" if not fails
                                 else "; ".join(fails[:3])))

    # Refusals, each on a copy of the deck's adiabatic dir
    a0 = os.path.join(scratch, "adiabatic-deck")
    P = [sys.executable, TOOL]

    def fresh(tag, **kw):
        a = os.path.join(scratch, "refuse-" + tag)
        shutil.copytree(a0, a)
        shutil.rmtree(os.path.join(a, "OUTPUT"))
        write_outputs(a, **kw)
        return a

    o = os.path.join(scratch, "refused.dat")
    demo("no Tw column", P + ["produce", deck, fresh("notw", thermal=False), "-o", o],
         "no Tw column", results)
    demo("a partner not a wall of the run (Tw = 0)",
         P + ["produce", deck, fresh("zero", tw_of=lambda i: 0.0 if i == 77 else tw(i)), "-o", o],
         "T_aw = 0.0", results)
    demo("a wall Tw that is not the boundary cell's T",
         P + ["produce", deck, fresh("cell", t_cell_of=lambda i: tw(i) + (1e-9 if i == 5 else 0.0)), "-o", o],
         "boundary-cell T", results)
    demo("T_aw above Tmax - 1 of the table",
         P + ["produce", deck, fresh("tmax", tw_of=lambda i: 4999.5 if i == 3 else tw(i)), "-o", o],
         "outside [0, 4999]", results)
    a = fresh("md5")
    with open(os.path.join(a, "INPUT", "thermo.dat"), "a") as fh:
        fh.write("\n")
    demo("a run on other inputs (thermo.dat changed)", P + ["produce", deck, a, "-o", o], "not the file prepare wrote",
         results)
    d2 = os.path.join(scratch, "deck-edge")
    shutil.copytree(deck, d2)
    with open(os.path.join(d2, "input.ini"), "a") as fh:
        fh.write("\n[HYDRA-Ablation]\nedge-gas = 0.9\n")
    a = fresh("edge")
    demo("an edge gas not summing to 1 (--composition ini)",
         P + ["produce", d2, a, "--composition", "ini", "-o", o], "sum to 1", results)
    d3 = os.path.join(scratch, "deck-conjugate")
    shutil.copytree(deck, d3)
    p = os.path.join(d3, "INPUT", "plate-bc.txt")
    s = open(p).read().split("\n")
    n = next(k for k, l in enumerate(s) if l.split()[-1:] == ["307"])
    s[n] = s[n][: s[n].rstrip().rfind("307")] + "103"
    s[n + 1] = " ".join(s[n + 1].replace(",", " ").split()[:9])
    open(p, "w").write("\n".join(s))
    demo("a conjugate (103) face beside the 307 ones",
         P + ["prepare", d3, os.path.join(scratch, "adiabatic-conjugate")], "conjugate (103) faces", results)
    d4 = os.path.join(scratch, "deck-unpaired")
    shutil.copytree(deck, d4)
    p = os.path.join(d4, "INPUT", "plate-bc.txt")
    s = open(p).read().split("\n")
    n = next(k for k, l in enumerate(s) if l.split()[-1:] == ["307"])
    t = s[n + 1].split()
    t[3] = "7"                                   # (bs is js ks fs): ks = 7 names no MOSE face
    s[n + 1] = "  ".join(t)
    open(p, "w").write("\n".join(s))
    demo("a 307 face that names no MOSE 103 face",
         P + ["prepare", d4, os.path.join(scratch, "adiabatic-unpaired")], "which is not a MOSE 103 face", results)
    print("%s  %d of %d" % ("PASS" if all(results) else "FAIL", sum(results), len(results)))
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
