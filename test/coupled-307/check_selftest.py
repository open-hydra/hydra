#!/usr/bin/env python3
"""
Self-test of items (g), (h) and (i) of check.py, without a run:

    python3 check_selftest.py [CHECK_PY]        (default: the check.py beside this file)

(g), the hand-over at every stage: the block of check.py from its "# (g)" comment to the "# (h)" one is run as it
stands on made-up hand-over files (3 steps, RK3, 4 faces): a green one, and reds that must each make (g) fail, without
a traceback: MOSE blowing FUSS's values of the stage before; values that never move; an entry of side G missing; an
entry of side F missing; an entry twice; a NaN; no handover-dump key in input.ini; no file; one bit of difference in
one value; an entry absent on both sides with a stray one beyond the run's steps; a row that is not
"F|G n k i T_w mdot"; a row of seven fields in the place of an entry; values that move only from a step to the
next, never between the stages of one.
(h), the mass flux handed on a type-1 deck: the block from the "# (h)" comment to the "# (i)" one, with check.py's
own reader of the wall and field files, on made-up files (4 faces; an older field file holding other values beside the
last): a green one; reds: the faces hand their own copy (the stage before's); the copy equals the cell's value on
every face (vacuous); no field file; no wall file of FUSS; one bit of difference on one face; the last field file
disagrees while the older agrees; a field block of another size, one of two layers of cells in k, a field file of two
blocks and faces on another side of the block, each with the last cells of the file agreeing; and a type-2 deck, on
which (h) prints nothing.
(i), the exchange iterated within each stage: the block from the "# (i)" comment to the final verdict, on made-up run
logs (5 report lines, each ending with the iteration's counts as hydra writes them, after a line that is not a report
line): a green one; reds: a line without the counts; one with text after them; a face-stage left at the cap; a
residual above the tolerance; a residual that is not a number; more retries than stage-iterations; no stage ever
retried (vacuous); no report line; a residual above the deck's own seb-tol; counts on a line of a deck with
stage-iterations = 0, and such a deck without a report line; greens on the edges: a residual equal to the tolerance,
as many retries as stage-iterations (30 without the key, 5 with it), one stage retried once in the whole run, the
deck's own seb-tol met (written with a Fortran d exponent), stage-iterations = 0 without counts, a residual printed
with a three-digit exponent, and the slope or the mean printed as asterisks on one line (the other lines pass the
test of the slope below). The trial reaching the coefficient: red, every line with at most two
retries and a slope of 0 or -2.22E-16 (a run whose trial never reaches the coefficient); green, one line with three
retries and the slope 0, or with two retries and the slope -1.01E-12; red, that slope at -1.00E-12, or not a number;
with stage-iterations = 2, green with a slope on one line, red without.
One line per case; exit 0 when every case is as expected, 1 otherwise.
"""
import contextlib
import glob
import io
import math
import os
import re
import shutil
import sys
import tempfile
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
INI = ("[HYDRA-Ablation]\nwall-file = x\nhandover-dump  = handover.txt\n\n[MOSE-Numerics]\n"
       "time-scheme           = RK3\ncfl = 0.5\n")
NS, NK, NF = 3, 3, 4
GARBAGE = ("G 600 3 130  1.0564808875650247E+003  1.50F 8 3 135  1G 15 2 1F 276 3 131  1.1003580229012018E+003  "
           "1.6809669195995189E-001")


def blocks(check_py):
    """The sources of items (g), (h) and (i) (dedented) and of the reader read_wall, cut at their marks."""
    with io.open(check_py, encoding="utf-8") as fh:
        src = fh.read().split("\n")

    def mark(test):
        hit = [i for i, l in enumerate(src) if test(l)]
        assert len(hit) == 1, hit
        return hit[0]
    g = mark(lambda l: l.strip().startswith("# (g) the hand-over"))
    h = mark(lambda l: l.strip().startswith("# (h) "))
    it = mark(lambda l: l.strip().startswith("# (i) "))
    end = mark(lambda l: l.strip() == 'print("PASS" if ok else "FAIL")')
    r0, r1 = mark(lambda l: l.startswith("def read_wall(")), mark(lambda l: l.startswith("def face_areas("))
    assert g < h < it < end and r0 < r1 < g, (g, h, it, end, r0, r1)
    dedent = lambda lines: "\n".join(l[4:] if l.startswith("    ") else l for l in lines)
    return dedent(src[g:h]), dedent(src[h:it]), dedent(src[it:end]), "\n".join(src[r0:r1])


def given(n, k, i):
    """What FUSS's stage k of step n gives face i: T_w moves at every stage."""
    return (900.0 - 0.37 * (3 * (n - 1) + k) - 0.01 * i, 0.1 + 0.001 * i)


def before(n, k):
    return (n, k - 1) if k > 1 else (n - 1, NK)


def rows(kind):
    r = []
    for n in range(1, NS + 1):
        for k in range(1, NK + 1):
            for i in range(1, NF + 1):
                f = given(n, k, i)
                if kind == "static":
                    f = (900.0 - 0.01 * i, 0.1)
                if kind == "stepwise":
                    f = given(n, 1, i)
                g = f
                if kind == "swap":
                    pn, pk = before(n, k)
                    g = (900.0, 0.0) if pn == 0 else given(pn, pk, i)
                if kind == "ulp" and (n, k, i) == (2, 2, 3):
                    g = (f[0] * (1.0 + 2.0 ** -52), f[1])
                if kind == "nan" and (n, k, i) == (3, 1, 2):
                    g = f = ("NaN", f[1])
                if kind == "keyset" and (n, k, i) == (2, 2, 2):
                    continue
                if not (kind == "missing F" and (n, k, i) == (3, 2, 1)):
                    r.append(("F", n, k, i) + tuple(f))
                if not (kind == "missing G" and (n, k, i) == (2, 3, 4)):
                    r.append(("G", n, k, i) + tuple(g))
                if kind == "dup" and (n, k, i) == (1, 2, 1):
                    r.append(("F", n, k, i) + tuple(f))
    if kind == "keyset":
        r += [("F", NS + 1, 1, 1) + given(NS + 1, 1, 1), ("G", NS + 1, 1, 1) + given(NS + 1, 1, 1)]
    return r


def write(path, kind):
    with open(path, "w") as fh:
        fh.write("// header\n// side n k i T_w mdot\n")
        for s, n, k, i, x, y in rows(kind):
            fh.write("%s %d %d %d %s %s%s\n" % (s, n, k, i, x if isinstance(x, str) else "%.16E" % x,
                                              y if isinstance(y, str) else "%.16E" % y,
                                              " 0.5" if kind == "seven" and (s, n, k, i) == ("F", 1, 1, 1) else ""))
        if kind == "garbage":
            fh.write(GARBAGE + "\n")


def run(code, name, kind, ini=INI, file=True, expect=True):
    """One case: (as expected?, its line)."""
    d = tempfile.mkdtemp(prefix="coupled307-g-")
    os.makedirs(os.path.join(d, "OUTPUT"))
    if file:
        write(os.path.join(d, "OUTPUT", "handover.txt"), kind)
    ns = {"re": re, "os": os, "math": math, "ini": ini, "case": d, "ok": True, "steps": NS,
          "last": ({"Tw": ["x"] * NF}, {}, 0.0, 0.0)}
    buf, crash = io.StringIO(), ""
    with contextlib.redirect_stdout(buf):
        try:
            exec(code, ns)
        except Exception:
            crash = traceback.format_exc().strip().split("\n")[-1]
    shutil.rmtree(d)
    got = "CRASH" if crash else ("PASS" if ns["ok"] else "FAIL")
    good = not crash and ns["ok"] == expect
    return good, "%-4s %-34s expect %-4s got %-5s | %s" % (
        "ok" if good else "BAD", name, "PASS" if expect else "FAIL", got,
        crash or buf.getvalue().strip().replace("\n", " || "))


NH = 4                                    # faces of the made-up type-1 files
TOP = [0.011, 0.012, 0.013, 0.014]        # the line integral of the last stage, in the cells under the faces
COPY = [0.011, 0.0125, 0.013, 0.0145]     # the faces' copy: the stage before's (differs on 2 faces)


def tec(path, names, zones):
    """A wall or field file as hydra and FUSS write them: one value a line, nodes first, then the cell variables."""
    with open(path, "w") as fh:
        fh.write(" VARIABLES = x y z  %s\n" % "   ".join(names))
        for name, (ni, nj, nk), time, cols in zones:
            fh.write(" ZONE  T = %s, I=%d, J=%d, K=%d, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,"
                     "[4-%d]=CELLCENTERED), SOLUTIONTIME=%.17E, STRANDID=1\n"
                     % (name, ni, nj, nk, 3 + len(names), time))
            for _ in range(3):
                fh.write("".join(" %.17E\n" % (0.1 * m) for m in range(ni * nj * nk)))
            for v in names:
                fh.write("".join(" %.17E\n" % x for x in cols[v]))


def run_h(code, reader, name, hand=TOP, top=TOP, copy=COPY, old=None, closure="type1", field=True, wall=True,
          ni=NH + 1, nk=2, nblock=1, zone="B1F4", expect=True, silent=False):
    """One case of (h): (as expected?, its line). The last NH cells of the last field file are top, whatever its
    shape; FUSS's wall file holds the copy in the zone of the faces and top in the other."""
    d = tempfile.mkdtemp(prefix="coupled307-h-")
    out = os.path.join(d, "OUTPUT")
    os.makedirs(out)
    flat = {"Tw": [900.0] * NH}
    tec(os.path.join(out, "hydra-wall.tec"), ["Tw", "mdot"],
        [("plate-" + zone, (NH + 1, 1, 2), 0.0, dict(flat, mdot=hand)),
         ("gas-B1F3", (NH + 1, 1, 2), 0.0, dict(flat, mdot=hand))])
    nc = (ni - 1) * 2 * (nk - 1)

    def block(last_cells):
        return {"T": [900.0] * nc, "mdot_pg": [0.5] * (nc - NH) + list(last_cells)}
    if field:
        other = old if old is not None else [x + 1.0 for x in top]
        for stem, time, cells in (("plate-field1", 1.0e-5, other), ("plate-field", 2.0e-5, top)):
            tec(os.path.join(out, stem + ".tec"), ["T", "mdot_pg"],
                [("Block%d" % b, (ni, 3, nk), time, block(cells)) for b in range(1, nblock + 1)])
    if wall:
        tec(os.path.join(out, "plate-wall.tec"), ["Tw", "mdot_pg"],
            [(z, (NH + 1, 1, 2), 2.0e-5, dict(flat, mdot_pg=copy if z == zone else top)) for z in ("B1F3", "B1F4")])
    ns = {"re": re, "os": os, "glob": glob, "math": math}
    exec(reader, ns)
    files = [os.path.join(out, "hydra-wall.tec")]
    z = ns["read_wall"](files[0])
    ns.update({"ini": "[FUSS-Pyrolysis]\ngas-closure       = %s\n" % closure, "case": d, "ok": True, "files": files,
               "last": (z["plate-" + zone], z["gas-B1F3"], 0.0, 0.0)})
    buf, crash = io.StringIO(), ""
    with contextlib.redirect_stdout(buf):
        try:
            exec(code, ns)
        except Exception:
            crash = traceback.format_exc().strip().split("\n")[-1]
    shutil.rmtree(d)
    text = buf.getvalue().strip().replace("\n", " || ")
    got = "CRASH" if crash else ("PASS" if ns["ok"] else "FAIL")
    good = not crash and ns["ok"] == expect and (text == "") == silent
    return good, "%-4s %-34s expect %-4s got %-5s | %s" % (
        "ok" if good else "BAD", name, "PASS" if expect else "FAIL", got, crash or text or "(nothing printed)")


REPORT = (" [hydra 307] step %d  t  %.7E  max dTw/Tw  7.930E-02  max d(rhoeUeCH)/rhoeUeCH  4.686E-03  held 0  mass "
          "FUSS  2.400838597E-04 MOSE  2.400838597E-04 kg/s (rel  0.00E+00)  suction 0  energy FUSS "
          "-1.621448302282502E+002 MOSE  2.373920581243969E+002 W (rel  1.68E+00)  max dC_raw/C  4.686E-03")
NI = 5                                    # report lines of the made-up run logs


def counts(most=3, mean="  1.250", capped=0, res=" 3.12E-09", m=" -1.53E+00"):
    """The end of a report line as hydra writes it: '(A,I0,A,F7.3,A,I0,A,ES9.2,A,ES10.2)'."""
    return "  iter max %d mean %s capped %d res %s m min %s" % (most, mean, capped, res, m)


def run_i(code, name, tails=None, ini="", n=NI, expect=True):
    """One case of (i): (as expected?, its line). tails: step -> the end of its report line (default counts())."""
    d = tempfile.mkdtemp(prefix="coupled307-i-")
    with open(os.path.join(d, "run.log"), "w") as fh:
        fh.write(" coupling step 1: MOSE and FUSS advance stage by stage\n")
        for step in range(1, n + 1):
            fh.write(REPORT % (step, 2.6398283e-07 * step) + (tails or {}).get(step, counts()) + "\n")
    ns = {"re": re, "os": os, "ini": ini, "case": d, "ok": True}
    buf, crash = io.StringIO(), ""
    with contextlib.redirect_stdout(buf):
        try:
            exec(code, ns)
        except Exception:
            crash = traceback.format_exc().strip().split("\n")[-1]
    shutil.rmtree(d)
    got = "CRASH" if crash else ("PASS" if ns["ok"] else "FAIL")
    good = not crash and ns["ok"] == expect
    return good, "%-4s %-34s expect %-4s got %-5s | %s" % (
        "ok" if good else "BAD", name, "PASS" if expect else "FAIL", got,
        crash or buf.getvalue().strip().replace("\n", " || "))


def main():
    code, code_h, code_i, reader = blocks(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "check.py"))
    cases = [("green", "green", {}),
             ("red: the stage before's values", "swap", {"expect": False}),
             ("red: nothing moves (vacuous)", "static", {"expect": False}),
             ("red: an entry of G missing", "missing G", {"expect": False}),
             ("red: an entry of F missing", "missing F", {"expect": False}),
             ("red: an entry twice", "dup", {"expect": False}),
             ("red: a NaN", "nan", {"expect": False}),
             ("red: no handover-dump key", "green",
              {"ini": INI.replace("handover-dump  = handover.txt\n", ""), "expect": False}),
             ("red: no file", "green", {"file": False, "expect": False}),
             ("red: one bit of difference", "ulp", {"expect": False}),
             ("red: an entry absent, one stray", "keyset", {"expect": False}),
             ("red: a malformed row", "garbage", {"expect": False}),
             ("red: a row of seven fields", "seven", {"expect": False}),
             ("red: moves only between steps", "stepwise", {"expect": False})]
    res = [run(code, name, kind, **kw) for name, kind, kw in cases]
    bit = [TOP[0], TOP[1] * (1.0 + 2.0 ** -52)] + TOP[2:]
    cases_h = [("(h) green", {}),
               ("(h) red: the face's copy handed", {"hand": COPY, "expect": False}),
               ("(h) red: copy = cell (vacuous)", {"copy": TOP, "expect": False}),
               ("(h) red: no field file", {"field": False, "expect": False}),
               ("(h) red: no wall file of FUSS", {"wall": False, "expect": False}),
               ("(h) red: one bit of difference", {"hand": bit, "expect": False}),
               ("(h) red: only the older file agrees", {"top": [x + 1.0 for x in TOP], "old": TOP, "expect": False}),
               ("(h) red: a block of another size", {"ni": NH + 2, "expect": False}),
               ("(h) red: two layers of cells in k", {"nk": 3, "expect": False}),
               ("(h) red: a field file of two blocks", {"nblock": 2, "expect": False}),
               ("(h) red: faces on another side", {"zone": "B1F3", "expect": False}),
               ("(h) a type-2 deck: silent", {"closure": "type2", "hand": COPY, "silent": True})]
    res_h = [run_h(code_h, reader, name, **kw) for name, kw in cases_h]
    k5, k0, tol12 = "[HYDRA-Ablation]\nstage-iterations = 5\n", "[HYDRA-Ablation]\nstage-iterations = 0\n", \
        "[FUSS-Ablation]\nseb-tol = 1.0d-12\n"
    idle = counts(most=0, mean="  0.000", res=" 0.00E+00", m="  0.00E+00")
    fine = counts(res=" 5.00E-13")
    # the trial never reaching the coefficient: two retries at most, the slope 0 (as a run of that fault prints them)
    flat = counts(most=2, mean="  1.987", res=" 1.14E-16", m="  0.00E+00")
    k2 = "[HYDRA-Ablation]\nstage-iterations = 2\n"

    def but(tail, step, other):
        """That tail on every step but one."""
        return dict([(n, tail) for n in range(1, NI + 1)] + [(step, other)])
    cases_i = [("(i) green", {}),
               ("(i) red: a line without the counts", {"tails": {3: ""}, "expect": False}),
               ("(i) red: text after the counts", {"tails": {3: counts() + " [hydra 307] step"}, "expect": False}),
               ("(i) red: a face-stage at the cap", {"tails": {3: counts(most=30, capped=1)}, "expect": False}),
               ("(i) red: above the tolerance", {"tails": {3: counts(res=" 1.01E-08")}, "expect": False}),
               ("(i) green: at the tolerance", {"tails": {3: counts(res=" 1.00E-08")}}),
               ("(i) red: a residual not a number", {"tails": {3: counts(res="      NaN")}, "expect": False}),
               ("(i) green: 30 retries, no key", {"tails": {3: counts(most=30)}}),
               ("(i) red: 31 retries, no key", {"tails": {3: counts(most=31)}, "expect": False}),
               ("(i) green: 5 retries at 5", {"ini": k5, "tails": {3: counts(most=5)}}),
               ("(i) red: 6 retries at 5", {"ini": k5, "tails": {3: counts(most=6)}, "expect": False}),
               ("(i) red: never retried (vacuous)", {"tails": but(idle, 1, idle), "expect": False}),
               ("(i) green: one stage retried once", {"tails": but(idle, 4, counts(most=1, mean="  0.002"))}),
               ("(i) red: no report line", {"n": 0, "expect": False}),
               ("(i) green: the deck's seb-tol met", {"ini": tol12, "tails": but(fine, 1, fine)}),
               ("(i) red: above the deck's seb-tol", {"ini": tol12, "tails": but(fine, 2, counts()), "expect": False}),
               ("(i) green: 0, no counts", {"ini": k0, "tails": but("", 1, "")}),
               ("(i) red: 0, counts on a line", {"ini": k0, "tails": but("", 3, counts()), "expect": False}),
               ("(i) red: 0, no report line", {"ini": k0, "n": 0, "expect": False}),
               ("(i) green: the slope off its field", {"tails": {3: counts(m="**********")}}),
               ("(i) green: the mean off its field", {"tails": {3: counts(mean="*******")}}),
               ("(i) green: a three-digit exponent", {"tails": {3: counts(res=" 1.00-123")}}),
               ("(i) red: the trial never reaches C", {"tails": but(flat, 2, counts(most=2, m=" -2.22E-16")),
                                                       "expect": False}),
               ("(i) green: three retries, m min 0", {"tails": but(flat, 4, counts(most=3, m="  0.00E+00"))}),
               ("(i) green: m min below -1e-12", {"tails": but(flat, 4, counts(most=2, m=" -1.01E-12"))}),
               ("(i) red: m min at -1e-12", {"tails": but(flat, 4, counts(most=2, m=" -1.00E-12")), "expect": False}),
               ("(i) red: m min not a number", {"tails": but(flat, 4, counts(most=2, m="       NaN")),
                                                "expect": False}),
               ("(i) green: two retries at 2, slope", {"ini": k2, "tails": but(flat, 5, counts(most=2, m=" -3.00E-03"))}),
               ("(i) red: two retries at 2, no slope", {"ini": k2, "tails": but(flat, 5, flat), "expect": False})]
    res_i = [run_i(code_i, name, **kw) for name, kw in cases_i]
    for _, line in res + res_h + res_i:
        print(line)
    n, nh, ni = (sum(1 for good, _ in r if good) for r in (res, res_h, res_i))
    good = n == len(res) and nh == len(res_h) and ni == len(res_i)
    print("%s  check.py self-test: (g) %d of %d cases as expected, (h) %d of %d, (i) %d of %d"
          % ("PASS" if good else "FAIL", n, len(res), nh, len(res_h), ni, len(res_i)))
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
