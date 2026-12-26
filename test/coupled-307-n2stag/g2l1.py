#!/usr/bin/env python3
"""
G2 per coupling step of the hot-nitrogen case, from the faces: the energy-conservation number G2-net
and the enthalpy-consistency number G2-L1, on a hydra-MF run and a dense FUSS replay of its env-dump:

    python3 replay.py RUN --fuss FUSS --only dense         # RUN/replay/dense: G1's deck with [FUSS-IO] sol-diter = 1
    python3 g2l1.py RUN [--dense DIR] [--split T]

hydra's report line holds sums only, and its wall files come every coupling-diter couplings; the dense replay's
seb.txt has every 307 face's T_w and mdot_pg after every FUSS step, which at FUSS step n k are what hydra handed MOSE at
the end of coupling step n (the replay is G1's, whose FUSS state is the coupled run's: replay.py --only dense checks
that its seb.txt holds every seb.txt row of the coupled run). Per face, at each coupling step where every face blows:
- h_F = FUSS's h_g(p_w, T_w): INPUT/plate-gas.dat as FUSS's Gas_State reads it (linear in T between its rows, linear
  in p between its zones), p_w the env-dump's row of that FUSS step (what hydra handed FUSS);
- h_M = MOSE's h(T_w, y_pg(T_w)) + enthalpy-datum: check.py's readers (the deck's blown gas, MOSE's thermo.dat);
- the weight mdot A, A the MOSE partner's face area, as hydra's report.
    G2-net = |sum mdot A (h_F - h_M)| / sum mdot A        G2-L1 = sum mdot A |h_F - h_M| / sum mdot A
The proof, exact, at every such step: sum mdot A h_F and sum mdot A h_M equal the report's E_F and E_M to TOL_E of
sum |mdot A h| (round-off; the report prints 16 digits), and sum mdot A its mass to TOL_MASS (it prints 10). When a
step fails it, L1 is not trusted and the script FAILs. G2-net is the report's own number (check.py gates it); here it
is recomputed and printed beside L1.
G2-L1 is printed over all the steps and split at the faces' mass-weighted T_w, T_mw < SPLIT ("early") and >= SPLIT
("late"), default 1000 K: FUSS's ATC2 gas.dat is linear in T between 25-K nodes, and between them the equilibrium
enthalpy of the pyrolysis gas bows away from it by up to ~1e4 J/kg at 875-1000 K, where the composition changes
fastest; the early window holds that, on any species set, the late one the species set's own gap (README.md).
Bounds: G2_L1_MAX (all steps) or G2_L1_LATE_MAX (late window), set in README.md; None = reported.
Writes DIR/g2l1-steps.txt (one row per step). Exit 0 on PASS, 1 on FAIL.
"""
import importlib.util
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("check_n2stag", os.path.join(HERE, "check.py"))
ck = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ck)

TOL_E, TOL_MASS = 1.0e-14, 1.0e-9
SPLIT = 1000.0                                # [K]
# [J/kg] (README.md, "The bounds"): 1.2 x the largest value over the suction-free steps of the gate run that set it,
# 1.1057e4 (an earlier version of the coupler, not repeated on this tree), rounded up to two digits. One bound over all steps; the
# steps above T_mw = SPLIT are printed apart, not gated. Its red, the 10-species gas at the gate, reached 1.70 x it.
G2_L1_MAX = 1.4e4
G2_L1_LATE_MAX = None
PAT = re.compile(r"\[hydra 307\] step (\d+) +t +(\S+) .* mass FUSS +(\S+) MOSE +(\S+) kg/s \(rel +(\S+)\)"
                 r" +suction (\d+) +energy FUSS +(\S+) MOSE +(\S+) W")


def dense_steps(path):
    """[(t, {face: (T_w, mdot_pg)})] per FUSS step, in file order, from a dense seb.txt."""
    blocks, cur, tcur = [], None, None
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        t = line.split()
        tt = float(t[0])
        if tt != tcur:
            cur, tcur = {}, tt
            blocks.append((tt, cur))
        cur[tuple(int(v) for v in t[1:6])] = (float(t[6]), float(t[14]))
    return blocks


def main(argv):
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    run, dense, split, i = None, None, SPLIT, 0
    while i < len(argv):
        if argv[i] == "--dense":
            dense = os.path.abspath(argv[i + 1]); i += 2
        elif argv[i] == "--split":
            split = float(argv[i + 1]); i += 2
        else:
            run = os.path.abspath(argv[i]); i += 1
    dense = dense or os.path.join(run, "replay", "dense")
    seb = os.path.join(dense, "OUTPUT", "seb.txt")
    if not os.path.exists(seb):
        print("G2-L1: no %s (python3 replay.py %s --fuss FUSS --only dense)  FAIL" % (seb, run))
        return 1
    k = int(ck.ini_key(run, "HYDRA-Parameters", "FUSS-iter"))
    zones = ck.fuss_gas(os.path.join(run, "INPUT", "plate-gas.dat"))
    gas_name, y_pg = ck.blown_gas(run)
    thermo = ck.hrp.Thermo(os.path.join(run, "INPUT", "gas-thermo.dat"))
    datum = float(ck.ini_key(run, "HYDRA-Ablation", "enthalpy-datum"))
    pw = ck.dump_pw(os.path.join(run, "OUTPUT", ck.ini_key(run, "HYDRA-Ablation", "env-dump")))
    z = ck.c307.read_wall(ck.wall_files(run)[0])
    M = [v for key, v in z.items() if key.startswith("gas-")][0]
    faces = sorted(pw)                          # i = 1..40: the wall files' order
    A = dict(zip(faces, ck.c307.face_areas(M)))
    rep = {}
    for line in open(os.path.join(run, "run.log")):
        m = PAT.search(line)
        if m:
            rep[int(m.group(1))] = (float(m.group(2)), float(m.group(3)), int(m.group(6)), float(m.group(7)),
                                    float(m.group(8)))
    blocks = dense_steps(seb)
    worst = {"E_F": (0.0, None), "E_M": (0.0, None), "E_F-E_M": (0.0, None), "mass": (0.0, None)}
    rows, mismatch = [], 0
    for n in sorted(rep):
        if n * k > len(blocks):
            break
        t, st = blocks[n * k - 1]
        md = [st[f][1] for f in faces]
        if not all(v > 0.0 for v in md):
            mismatch += 1 if rep[n][2] == 0 else 0
            continue
        Tw = [st[f][0] for f in faces]
        w = [md[c] * A[f] for c, f in enumerate(faces)]
        hF = [ck.h_gas(zones, pw[f][n * k - 1], Tw[c]) for c, f in enumerate(faces)]
        hM = [thermo.mixture_enthalpy(Tw[c], y_pg(Tw[c])) + datum for c in range(len(faces))]
        S = sum(w)
        eF, eM = sum(wc * hc for wc, hc in zip(w, hF)), sum(wc * hc for wc, hc in zip(w, hM))
        scale = max(sum(abs(wc * hc) for wc, hc in zip(w, hF)), sum(abs(wc * hc) for wc, hc in zip(w, hM)))
        for key, d in (("E_F", abs(eF - rep[n][3])), ("E_M", abs(eM - rep[n][4])),
                       ("E_F-E_M", abs((eF - eM) - (rep[n][3] - rep[n][4])))):
            worst[key] = max(worst[key], (d / scale, n), key=lambda x: x[0])
        worst["mass"] = max(worst["mass"], (abs(S - rep[n][1]) / S, n), key=lambda x: x[0])
        d = [hF[c] - hM[c] for c in range(len(faces))]
        net = abs(sum(wc * dc for wc, dc in zip(w, d))) / S
        l1 = sum(wc * abs(dc) for wc, dc in zip(w, d)) / S
        Tm = sum(wc * Tc for wc, Tc in zip(w, Tw)) / S
        rows.append((n, t, Tm, min(Tw), max(Tw), net, l1, abs(rep[n][3] - rep[n][4]) / rep[n][1]))
    ok = bool(rows) and mismatch == 0
    print("G2-L1 %s (%s): %d coupling steps of %d FUSS steps (k %d), %d with every face blowing (from step %d, "
          "t %.4g s); steps the report calls suction-free with a face not blowing in the replay: %d"
          % (os.path.basename(run), gas_name, len(rep), len(blocks), k, len(rows), rows[0][0] if rows else 0,
             rows[0][1] if rows else 0.0, mismatch))
    good = rows and max(worst[key][0] for key in ("E_F", "E_M", "E_F-E_M")) <= TOL_E and worst["mass"][0] <= TOL_MASS
    ok &= bool(good)
    print("G2-L1 proof: the faces' sums against the report at every step, worst over the steps, of sum |mdot A h|: "
          "E_F %.2e (step %s), E_M %.2e (step %s), E_F - E_M %.2e (step %s) (<= %.0e); the mass %.2e relative "
          "(step %s; <= %.0e, the report prints 10 digits)  %s"
          % (worst["E_F"][0], worst["E_F"][1], worst["E_M"][0], worst["E_M"][1], worst["E_F-E_M"][0],
             worst["E_F-E_M"][1], TOL_E, worst["mass"][0], worst["mass"][1], TOL_MASS,
             "PASS" if good else "FAIL (L1 not trusted)"))
    if not rows:
        print("FAIL")
        return 1
    d_net = max(abs(r[5] - r[7]) / r[7] for r in rows if r[7] > 0.0)
    print("G2-net from the faces against the report's (which divides by its printed mass), worst relative difference "
          "%.2e" % d_net)

    def best(sel, col):
        return max(sel, key=lambda r: r[col]) if sel else None

    early = [r for r in rows if r[2] < split]
    late = [r for r in rows if r[2] >= split]
    for name, sel, col, bound in (("G2-net, all steps", rows, 5, None), ("G2-L1, all steps", rows, 6, G2_L1_MAX),
                                  ("G2-L1, T_mw < %g K" % split, early, 6, None),
                                  ("G2-L1, T_mw >= %g K" % split, late, 6, G2_L1_LATE_MAX)):
        r = best(sel, col)
        if r is None:
            print("%s: no step" % name)
            continue
        good = bound is None or r[col] <= bound
        ok &= good
        print("%s: %d steps, largest %.4e J/kg at step %d (t %.4g s, T_mw %.1f K, faces %.1f..%.1f K)  %s"
              % (name, len(sel), r[col], r[0], r[1], r[2], r[3], r[4],
                 "reported" if bound is None else ("<= %.4g  %s" % (bound, "PASS" if good else "FAIL"))))
    out = os.path.join(dense, "g2l1-steps.txt")
    with open(out, "w") as fh:
        fh.write("# step t T_mw T_w,min T_w,max G2-net G2-L1 G2-net(report)   [s, K, J/kg]\n")
        for r in rows:
            fh.write("%5d %.10e %.4f %.4f %.4f %.6e %.6e %.6e\n" % r)
    print("G2-L1 per step: %s" % out)
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
