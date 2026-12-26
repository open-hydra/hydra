#!/usr/bin/env python3
"""
Gates of the coupled ablating wall on the conjugate flat plate:

    python3 check.py CASE_DIR [HR_FILE]    (a case made by generate.py and run by hydra-MF)

(a) wiring: in every OUTPUT/hydra-wall*.tec, each FUSS 307 face's T_w and mdot (zone plate-B1F4: FUSS's stored
    surface balance and the gas mass flux the face hands) equal, as printed (17 significant digits), what its MOSE
    partner reports (zone gas-B1F3: the wall temperature MOSE was handed and the mass flux its blowing kernel applied).
(b) mass: the sum of mdot * area over the 307 faces equals the sum over their partners to 1e-12 relative, in every file,
    and at every coupling step in hydra's report (run.log: "mass FUSS .. MOSE .. (rel ..)", report-diter = 1), where
    the partners' mdot is what MOSE passed, suction (the solid drawing gas in, mdot < 0) included.
(c) surface energy balance: |F| / max|term| <= 1e-7 on every row of OUTPUT/plate-seb.txt, and
    B'_pg = mdot_pg / (max(rho_e u_e C_H, 1e-6) beta) to 1e-14 relative (the chemistry is always on at 307).
(d) h_r round trip: the h_r of every plate-seb.txt row (column 14, 17 digits) equals, as a double, the h_r
    of its face's row in HR_FILE (default ref/plate-ablation-wall.adiabatic.dat, the file generate.py copies; give
    CASE_DIR/INPUT/plate-ablation-wall.dat for a --uniform-hr case): hydra reads the file by face, FUSS uses it unchanged.
(e) the coefficient is never held: "held 0" at every coupling step of hydra's report (the plate at
    900 K keeps |h_r - h_ew| far above the hold threshold).
(f) the energy line's arithmetic: at the step of every hydra-wall<n>.tec (n * coupling-diter;
    hydra-wall.tec = the last step), the report's MOSE energy equals sum mdot (cp T_w + enthalpy-datum) A over the
    partners, recomputed from the file's gas zone (T_w, mdot as printed, the areas of (b)) with the deck's air table
    (cp T, cp = 1004.5) and enthalpy-datum, to 1e-12 relative. The report's relative gap FUSS vs MOSE is printed, not
    bounded: MOSE blows air, FUSS emits TACOT's gas.
(g) the hand-over at every stage (OUTPUT/<[HYDRA-Ablation] handover-dump>): at every stage k of every coupling step
    n, the T_w and mdot each MOSE partner blows with (rows G, read right before MOSE's stage) equal, as printed (17
    significant digits: bit for bit), what FUSS's stage k gave its face (rows F, read right after FUSS's stage):
    the keys (n, k, face) of each side are the expected set (n over the report's coupling steps, k over MOSE's
    stages, every face), each once, finite; a row that is not "F|G n k i T_w mdot" is a failure of its own. Not
    vacuous: FUSS's T_w changes between two consecutive stages of one step (k-1 to k) at some face, else a
    hand-over one stage late would pass (the mass flux carries no stage information on this deck: the pressure
    solve sets it once per step). A failure also counts the differing entries that hold FUSS's values of the stage
    before (the hand-over one stage late) and prints the first.
(h) a type-1 deck only (generate.py --type1): the mass flux a face hands is the line integral of FUSS's last stage.
    At the end of the run, the mdot of every 307 face in hydra-wall.tec (what the face hands) equals, as a double,
    the mdot_pg of the face's cell in FUSS's last field file (plate-field*.tec: the integral its last stage left
    there). Not vacuous: FUSS's own last wall file (plate-wall*.tec: the face's copy of the integral, the stage
    before's, which its surface balance read) differs from the cell's value at some face, else a hand-over of the
    face's copy would pass.
(i) the exchange iterated within each stage ([HYDRA-Ablation] stage-iterations; 30 when the deck has no such key):
    every line of hydra's report ends with the iteration's counts ("iter max <n> mean <x> capped <n> res <r> m min
    <m>"), and on every line no face-stage is left at the cap (capped 0), the largest |T_FUSS - T_w|/T_w left (res)
    is within [FUSS-Ablation] seb-tol (1e-8 when the deck has no such key) and the most retries of a face (iter max)
    are within stage-iterations. Not vacuous: a stage was retried on some line (iter max >= 1), else a run that
    never iterates would pass. The trial reaches the coefficient: on some line a face-stage took more than two
    retries or m min is below -1e-12. A retry whose trial T_w never reaches the coefficient (MOSE's
    partner not handed the trial) leaves FUSS's input unchanged, and FUSS answers it with the same T_w bit for bit;
    f = T_FUSS - T_w is then linear in T_w with slope -1, the secant lands on the root at its second retry, and the
    slope of its last pair, m = 1 + df/dT_w, is 0 up to rounding (between temperatures within a factor 2 of each
    other every difference is exact and m is 0 exactly): no line shows either. 1e-12 stands four decades above
    the rounding of a double (2^-52 = 2.2e-16). m min reports negative slopes only, and with stage-iterations <= 2
    only m can show it.
    With stage-iterations = 0 in the deck, no line carries the counts.
Not vacuous: the last file must show every face blowing (mdot > 0 on both sides), and plate-seb.txt must have rows.
The faces are paired by position: the plate's top (b 1, f 4) and the gas bottom (b 1, f 3) are conforming, and both
zones list their cells along i. Exit 0 on PASS, 1 on FAIL.
"""
import glob
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src", "lib", "FUSS", "test", "pyrolysis", "tools"))
import abl_tools as at  # noqa: E402

TOL_MASS, TOL_SEB, TOL_BPG, TOL_EM = 1.0e-12, 1.0e-7, 1.0e-14, 1.0e-12
CP = 1004.5                      # J/(kg K), the air table of the deck (h = cp T)


def read_wall(path):
    """{zone name: {'ni','nk', var: [values as printed], 'xyz': [(x, y, z) nodal]}}"""
    lines = open(path).read().split("\n")
    names = [t.strip('"') for t in lines[0].split("=", 1)[1].split()]
    zs = [i for i, l in enumerate(lines) if l.lstrip().startswith("ZONE")]
    out = {}
    for n, z in enumerate(zs):
        name = re.search(r"T = ([^,]+),", lines[z]).group(1).strip()
        ni, nj, nk = (int(v) for v in re.search(r"I=(\d+), J=(\d+), K=(\d+)", lines[z]).groups())
        end = zs[n + 1] if n + 1 < len(zs) else len(lines)
        vals = [l.strip() for l in lines[z + 1:end] if l.strip()]
        nn, nc = ni * nj * nk, max(ni - 1, 1) * max(nj - 1, 1) * max(nk - 1, 1)
        d, off = {"ni": ni, "nj": nj, "nk": nk}, 0
        for v in names:
            m = nn if v in ("x", "y", "z") else nc
            d[v] = vals[off:off + m]
            off += m
        d["xyz"] = list(zip(*(map(float, d[c]) for c in ("x", "y", "z"))))
        out[name] = d
    return out


def face_areas(d):
    """Cell areas of a wall zone with one node layer in j (I x 1 x K nodes, K = 2)."""
    ni, nk = d["ni"], d["nk"]
    assert d["nj"] == 1 and nk == 2, "expected an I x 1 x 2 wall zone"
    p = d["xyz"]
    a = []
    for i in range(ni - 1):
        p1, p2, p3, p4 = p[i], p[i + 1], p[i + 1 + ni], p[i + ni]
        d1 = [p3[c] - p1[c] for c in range(3)]
        d2 = [p4[c] - p2[c] for c in range(3)]
        cr = (d1[1] * d2[2] - d1[2] * d2[1], d1[2] * d2[0] - d1[0] * d2[2], d1[0] * d2[1] - d1[1] * d2[0])
        a.append(0.5 * math.sqrt(sum(c * c for c in cr)))
    return a


def read_hr(path):
    """{(b, i, j, k, f): h_r} of a [HYDRA-Ablation] wall-file (rows "b i j k f h_r q_rad [y ..]")."""
    out = {}
    for line in open(path):
        s = line.strip()
        if not s or s.startswith("#") or s.startswith("//"):
            continue
        t = s.split()
        out[tuple(int(v) for v in t[:5])] = float(t[5])
    return out


def main():
    case = os.path.abspath(sys.argv[1])
    hr_file = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.join(HERE, "ref",
                                                                                  "plate-ablation-wall.adiabatic.dat")
    files = sorted(glob.glob(os.path.join(case, "OUTPUT", "hydra-wall*.tec")),
                   key=lambda f: int(re.search(r"hydra-wall(\d*)\.tec", f).group(1) or 10 ** 9))
    ok = True
    if not files:
        print("(a)(b) no OUTPUT/hydra-wall*.tec  FAIL")
        return 1
    worst_mass, mism_T, mism_m, ncell = 0.0, 0, 0, 0
    last = None
    ini = open(os.path.join(case, "input.ini")).read()
    datum = float(re.search(r"^enthalpy-datum\s*=\s*(\S+)", ini, re.M).group(1))
    diter = int(re.search(r"^coupling-diter\s*=\s*(\d+)", ini, re.M).group(1))
    e_files = []
    for f in files:
        z = read_wall(f)
        F = [v for k, v in z.items() if k.startswith("plate-")][0]
        M = [v for k, v in z.items() if k.startswith("gas-")][0]
        n = len(F["Tw"])
        assert n == len(M["Tw"]), "the two zones do not pair"
        ncell += n
        mism_T += sum(1 for c in range(n) if F["Tw"][c] != M["Tw"][c])
        mism_m += sum(1 for c in range(n) if F["mdot"][c] != M["mdot"][c])
        aF, aM = face_areas(F), face_areas(M)
        sF = sum(float(F["mdot"][c]) * aF[c] for c in range(n))
        sM = sum(float(M["mdot"][c]) * aM[c] for c in range(n))
        if sF != 0.0 or sM != 0.0:
            worst_mass = max(worst_mass, abs(sF - sM) / max(abs(sF), abs(sM)))
        last = (F, M, sF, sM)
        num = re.search(r"hydra-wall(\d*)\.tec", f).group(1)
        e_files.append((int(num) * diter if num else None,
                        sum(float(M["mdot"][c]) * (CP * float(M["Tw"][c]) + datum) * aM[c] for c in range(n))))
    good = mism_T == 0 and mism_m == 0
    ok &= good
    print("(a) wiring: %d files, %d faces: T_w differs on %d, mdot on %d (FUSS face vs its MOSE partner, as printed)  %s"
          % (len(files), ncell, mism_T, mism_m, "PASS" if good else "FAIL"))
    good = worst_mass <= TOL_MASS
    ok &= good
    print("(b) mass: sum mdot*A, 307 faces vs partners: worst %.3e relative over the files (<= %.0e); last %.6e vs %.6e kg/s"
          "  %s" % (worst_mass, TOL_MASS, last[2], last[3], "PASS" if good else "FAIL"))
    steps, worst_step, suck_steps, suck_max, held_steps = 0, 0.0, 0, 0, 0
    energy, pat_e = {}, re.compile(r"\[hydra 307\] step (\d+) .* energy FUSS +(\S+) MOSE +(\S+) W \(rel +(\S+)\)")
    pat = re.compile(r"\[hydra 307\] step (\d+) .* held +(\d+) .* mass FUSS +(\S+) MOSE +(\S+) kg/s \(rel +(\S+)\) +"
                     r"suction (\d+)")
    for line in open(os.path.join(case, "run.log")):
        me = pat_e.search(line)
        if me:
            energy[int(me.group(1))] = (float(me.group(2)), float(me.group(3)), float(me.group(4)))
        m = pat.search(line)
        if not m:
            continue
        steps += 1
        held_steps += 1 if int(m.group(2)) > 0 else 0
        worst_step = max(worst_step, float(m.group(5)))
        if int(m.group(6)) > 0:
            suck_steps += 1
            suck_max = max(suck_max, int(m.group(6)))
    good = steps > 0 and worst_step <= TOL_MASS
    ok &= good
    print("(b) mass, every coupling step: %d steps reported, worst %.3e relative (<= %.0e); suction on %d steps (up to %d "
          "faces)  %s" % (steps, worst_step, TOL_MASS, suck_steps, suck_max, "PASS" if good else "FAIL"))
    F, M = last[0], last[1]
    blowF = sum(1 for v in F["mdot"] if float(v) > 0.0)
    blowM = sum(1 for v in M["mdot"] if float(v) > 0.0)
    good = blowF == len(F["mdot"]) and blowM == len(M["mdot"])
    ok &= good
    print("(not vacuous) last file: %d of %d FUSS faces emit gas, %d of %d MOSE partners blow  %s"
          % (blowF, len(F["mdot"]), blowM, len(M["mdot"]), "PASS" if good else "FAIL"))
    rows = at.read_seb(case, "plate-")
    f_rel = bpg_rel = 0.0
    for r in rows:
        terms = [abs(r[k]) for k in at.SEB_TERMS]
        if max(terms) > 0.0:
            f_rel = max(f_rel, abs(r["F"]) / max(terms))
        bpg = r["mdot_pg"] / (max(r["rhoeUeCH0"], 1.0e-6) * r["beta"])
        bpg_rel = max(bpg_rel, abs(r["Bpg"] - bpg) / max(abs(bpg), 1.0e-300))
    good = len(rows) > 0 and f_rel <= TOL_SEB and bpg_rel <= TOL_BPG
    ok &= good
    print("(c) SEB: %d rows of plate-seb.txt: max |F|/max|term| %.3e (<= %.0e), B'pg identity %.3e (<= %.0e)  %s"
          % (len(rows), f_rel, TOL_SEB, bpg_rel, TOL_BPG, "PASS" if good else "FAIL"))
    hr = read_hr(hr_file)
    keys = [(r["b"], r["i"], r["j"], r["k"], r["f"]) for r in rows]
    missing = sorted(set(k for k in keys if k not in hr))
    differ = sorted(set(k for k, r in zip(keys, rows) if k in hr and r["h_r"] != hr[k]))
    good = len(rows) > 0 and not missing and not differ
    ok &= good
    print("(d) h_r round trip: %d rows of plate-seb.txt, %d faces, against %s: %d faces differ%s, %d without a row  %s"
          % (len(rows), len(set(keys)), os.path.relpath(hr_file, case) if hr_file.startswith(case) else
             os.path.basename(hr_file), len(differ), (" " + " ".join("(%d %d %d %d %d)" % k for k in differ[:4]))
             if differ else "", len(missing), "PASS" if good else "FAIL"))
    good = steps > 0 and held_steps == 0
    ok &= good
    print("(e) the coefficient never held: %d of %d coupling steps hold a face  %s"
          % (held_steps, steps, "PASS" if good else "FAIL"))
    last_step = max(energy) if energy else None
    worst_e, n_e, gaps = 0.0, 0, []
    for step, e_m in e_files:
        step = last_step if step is None else step
        if step not in energy:
            continue
        n_e += 1
        worst_e = max(worst_e, abs(energy[step][1] - e_m) / max(abs(e_m), 1e-300))
        gaps.append(energy[step][2])
    good = n_e == len(e_files) and n_e > 0 and worst_e <= TOL_EM
    ok &= good
    print("(f) energy line: MOSE's energy at %d of %d wall-file steps, recomputed: worst %.3e relative (<= %.0e); "
          "the FUSS/MOSE gap (rel, not bounded) %s  %s"
          % (n_e, len(e_files), worst_e, TOL_EM, "%.2f..%.2f" % (min(gaps), max(gaps)) if gaps else "-",
             "PASS" if good else "FAIL"))
    # (g) the hand-over at every stage: rows "side n k i T_w mdot" of [HYDRA-Ablation] handover-dump, compared as text
    m = re.search(r"^handover-dump\s*=\s*(\S+)", ini, re.M)
    ho = os.path.join(case, "OUTPUT", m.group(1)) if m else None
    if ho is None or not os.path.isfile(ho):
        ok = False
        print("(g) hand-over per stage: %s  FAIL" % ("input.ini sets no [HYDRA-Ablation] handover-dump" if ho is None
                                                      else "no OUTPUT/" + os.path.basename(ho)))
    else:
        side, dup, bad, malformed = {"F": {}, "G": {}}, 0, 0, []
        for nl, line in enumerate(open(ho), 1):
            t = line.split()
            if not t or t[0].startswith("//"):
                continue
            try:
                if len(t) != 6 or t[0] not in side:
                    raise ValueError
                key, val = (int(t[1]), int(t[2]), int(t[3])), (float(t[4]), float(t[5]))
            except ValueError:
                malformed.append((nl, line.strip()))
                continue
            dup += key in side[t[0]]
            side[t[0]][key] = (t[4], t[5])
            bad += not all(math.isfinite(x) for x in val)
        if malformed:
            print("(g) hand-over per stage: %d row(s) not \"F|G n k i T_w mdot\" (a side letter, three integers, two "
                  "reals), the first at line %d: %s  FAIL" % (len(malformed), malformed[0][0], malformed[0][1][:100]))
        F, G = side["F"], side["G"]
        ms = re.search(r"^\[MOSE-Numerics\][^\[]*?^time-scheme\s*=\s*RK(\d)", ini, re.M | re.S)
        nrk = int(ms.group(1)) if ms else 0
        nface = len(last[0]["Tw"])
        expect = set((n, k, i) for n in range(1, steps + 1) for k in range(1, nrk + 1) for i in range(1, nface + 1))
        prev = lambda k: (k[0], k[1] - 1, k[2]) if k[1] > 1 else (k[0] - 1, nrk, k[2])
        one = set(F) ^ set(G)
        stray = (set(F) | set(G)) - expect
        absent = expect - (set(F) & set(G))
        differ = sorted(k for k in set(F) & set(G) if F[k] != G[k])
        late = sum(1 for k in differ if prev(k) in F and G[k] == F[prev(k)])
        first = sum(1 for k in differ if k[:2] == (1, 1))
        within = [k for k in F if k[1] > 1 and (k[0], k[1] - 1, k[2]) in F]
        moved = [sum(1 for k in within if F[k][c] != F[(k[0], k[1] - 1, k[2])][c]) for c in (0, 1)]
        good = (len(expect) > 0 and set(F) == set(G) == expect and dup == 0 and bad == 0 and not malformed
                and not differ and moved[0] > 0)
        ok &= good
        print("(g) hand-over per stage: %d of %d entries (%d steps x %d stages x %d faces): MOSE's stage blows what "
              "FUSS's same stage gave, %d differ (%d at step 1 stage 1)%s, %d of them FUSS's of the stage before; "
              "%d on one side only, %d not expected, %d expected absent, %d "
              "twice, %d not finite; within a step FUSS's T_w moves at %d of %d stage pairs, mdot at %d (not vacuous: "
              "T_w)  %s"
              % (len(set(F) & set(G)), len(expect), steps, nrk, nface, len(differ), first,
                 " (first: step %d stage %d face %d, FUSS %s %s, MOSE %s %s)" % (differ[0] + F[differ[0]] + G[differ[0]])
                 if differ else "", late, len(one), len(stray), len(absent), dup, bad, moved[0], len(within), moved[1],
                 "PASS" if good else "FAIL"))
    # (h) type 1: what a face hands is the line integral of FUSS's last stage, the mdot_pg its cell holds
    if re.search(r"^gas-closure\s*=\s*type1", ini, re.M):
        def newest(pattern):
            """The zones of the OUTPUT file of that pattern with the largest SOLUTIONTIME ({} without one)."""
            found, when = glob.glob(os.path.join(case, "OUTPUT", pattern)), []
            for f in found:
                with open(f) as fh:
                    when.append(float(re.search(r"SOLUTIONTIME=\s*([^,\s]+)", fh.read(4000)).group(1)))
            return read_wall(found[when.index(max(when))]) if found else {}
        zone = [k for k in read_wall(files[-1]) if k.startswith("plate-")][0][len("plate-"):]
        hand = last[0]["mdot"]
        n = len(hand)
        fld = list(newest("plate-field*.tec").values())
        # one block, one layer of cells in k, the faces on its +j side: the last n cells, along i as the faces
        top = (fld[0]["mdot_pg"][-n:] if len(fld) == 1 and zone.endswith("F4") and fld[0]["nk"] == 2
               and fld[0]["ni"] - 1 == n else [])
        copy = newest("plate-wall*.tec").get(zone, {}).get("mdot_pg", [])
        off = [c for c in range(n) if not top or float(hand[c]) != float(top[c])]
        moved = sum(1 for c in range(n) if top and len(copy) == n and float(copy[c]) != float(top[c]))
        good = not off and moved > 0
        ok &= good
        print("(h) type 1, the mass flux handed: %d of %d faces hand the mdot_pg of their cell in FUSS's last field "
              "file%s; FUSS's last wall file (the face's copy, the stage before's) differs from the cell's at %d faces "
              "(not vacuous)  %s"
              % (n - len(off), n, " (first off: face %d, handed %s, cell %s)" % (off[0] + 1, hand[off[0]],
                                                                              top[off[0]] if top else "-")
                 if off else "", moved, "PASS" if good else "FAIL"))
    # (i) the exchange iterated within each stage: the counts that end the report's lines
    def num(text):
        """A real as Fortran prints it (1.00-123 is 1.00E-123); NaN for what is not one (a field of asterisks)."""
        try:
            return float(re.sub(r"(\d)([+-]\d+)$", r"\1E\2", re.sub("[dD]", "E", text)))
        except ValueError:
            return float("nan")
    key = re.search(r"^stage-iterations\s*=\s*(\d+)", ini, re.M)
    i_cap = int(key.group(1)) if key else 30                  # the key's default (hydra's Register_Ablation.f90)
    key = re.search(r"^seb-tol\s*=\s*(\S+)", ini, re.M)
    i_tol = num(key.group(1)) if key else 1.0e-8              # FUSS's default (its Config_Types_m.f90)
    i_slope = 1.0e-12             # a slope m below -i_slope is not the rounding of a T_FUSS that never moved
    pat_i = re.compile(r"  iter max (\d+) mean +(\S+) capped (\d+) res +(\S+) m min +(\S+)\s*$")
    with open(os.path.join(case, "run.log")) as fh:
        i_reps = [line for line in fh if "[hydra 307] step " in line]
    i_rows = [(int(m.group(1)), num(m.group(2)), int(m.group(3)), num(m.group(4)), num(m.group(5)))
              for m in (pat_i.search(line) for line in i_reps) if m]
    if i_cap > 0:
        n_cap = sum(1 for r in i_rows if r[2] > 0)
        n_res = sum(1 for r in i_rows if not (r[3] <= i_tol))          # a NaN counts
        n_over = sum(1 for r in i_rows if r[0] > i_cap)
        n_try = sum(1 for r in i_rows if r[0] >= 1)
        n_moved = sum(1 for r in i_rows if r[0] > 2 or r[4] < -i_slope)     # a NaN slope does not count
        slope = [r[4] for r in i_rows if r[4] == r[4]]
        good = len(i_rows) == len(i_reps) and n_cap == 0 and n_res == 0 and n_over == 0 and n_try > 0 and n_moved > 0
        ok &= good
        print("(i) the exchange iterated within each stage (stage-iterations %d): %d of %d report lines end with its "
              "counts; the most retries of a face %d (above %d on %d lines); a face-stage left at the cap on %d lines; "
              "|T_FUSS - T_w|/T_w left up to %.2e (above seb-tol %.0e, or not a number, on %d lines); a stage retried "
              "on %d lines (0: vacuous); the trial reached the coefficient (more than two retries, or m min below "
              "-%.0e) on %d lines (0: FUSS's T_w never moved with the trial); mean retries up to %.3f, most negative "
              "m %s  %s"
              % (i_cap, len(i_rows), len(i_reps), max([r[0] for r in i_rows] or [0]), i_cap, n_over, n_cap,
                 max([r[3] for r in i_rows if r[3] == r[3]] or [0.0]), i_tol, n_res, n_try, i_slope, n_moved,
                 max([r[1] for r in i_rows if r[1] == r[1]] or [0.0]), "%.2e" % min(slope) if slope else "-",
                 "PASS" if good else "FAIL"))
    else:
        good = len(i_reps) > 0 and not i_rows
        ok &= good
        print("(i) one exchange per stage (stage-iterations 0): %d of %d report lines end with the iteration's counts"
              "  %s" % (len(i_rows), len(i_reps), "PASS" if good else "FAIL"))
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
