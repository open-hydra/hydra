#!/usr/bin/env python3
"""
Gates of the hot-nitrogen stagnation case on a hydra-MF run of a deck made by generate.py:

    python3 check.py CASE_DIR [--t-end T] [--hr HR_FILE]

The readers and the per-file gates are test/coupled-307/check.py's, on this case's faces (plate b 1 f 4, gas b 1 f 3):
G2, mass: (a) wiring (T_w and mdot of each FUSS 307 face equal, as printed, its MOSE partner's in every hydra-wall*.tec)
    and (b) the sum of mdot * area over the 307 faces equals the partners' to 1e-12 relative, in every file and at every
    coupling step of hydra's report (report-diter = 1).
G2-net, energy: the interface's enthalpy mismatch per kilogram, |E_F - E_M| / |sum mdot A| from
    hydra's report (energy FUSS E_F, MOSE E_M, mass FUSS), on every coupling step with no face sucking: the gas both
    sides exchange is then the solid's pyrolysis gas only (energy conservation). Gated at G2_NET_MAX J/kg, set from the
    measured runs. Its per-face companion G2-L1 = sum mdot A |h_F - h_M| / sum mdot A (enthalpy consistency: faces of
    opposite sign cannot cancel) needs the faces at every step, which hydra does not write: g2l1.py, on a dense FUSS
    replay of the run's env-dump (replay.py --only dense; README.md). The report's relative gap |E_F - E_M| /
    max(|E_F|, |E_M|) is printed, not bounded: h of the pyrolysis gas crosses 0 near 1360 K in the formation datum,
    E_F < 0 < E_M on most steps, so that ratio sits near 1-2 whatever the composition. The steps with suction are
    reported apart: what a sucking face loses (MOSE's cell gas, N2) FUSS takes in as its own gas, a
    mismatch no blown composition changes.
G2, energy arithmetic (exact): at every hydra-wall<n>.tec whose MOSE partners all blow, the report's E_M equals
    sum mdot (h(T_w, y_pg(T_w)) + enthalpy-datum) A recomputed from the file's gas zone, y_pg the deck's blown gas
    ([MOSE-Coupled-Wall] pyrolysis-gas-file's rows interpolated linearly in T_w as MOSE's Pyrolysis_Gas does, or
    pyrolysis-gas) and h MOSE's thermo.dat as FLINT's f_tabT interpolates it (tools/hr_producer.py), to 1e-12 relative;
    and its E_F equals sum mdot h_g(p_w, T_w) A from the plate zone, h_g FUSS's gas table (INPUT/plate-gas.dat) as its
    Gas_State reads it, p_w the env-dump's row of the step's last FUSS step (else MOSE's), A MOSE's face areas, to
    1e-12 relative: the per-face decomposition that G2-L1 rests on.
G7: every row of OUTPUT/plate-seb.txt closes, |F| / max|term| <= 1e-7, and B'pg = mdot_pg / (rho_e u_e C_H0 beta) to
    1e-14 relative.
P2: the h_r of every plate-seb.txt row equals its face's row in HR_FILE (default ref/plate-ablation-wall.adiabatic.dat).
Wall-pressure identity p_w: with [HYDRA-Ablation] wall-pressure-file set and an env-dump written, every row of the dump
    after the setup row hands its face exactly the file's p_w: the plate saw a constant pressure, measured, not set.
Run checks: held 0 at every coupling step; the warning of [HYDRA-Ablation] coefficient-relaxation printed once, before
    the first report line, when the deck's factor is below 1 (never at 1): FUSS advances in physical time here, and
    the relaxed coefficient lags MOSE's while it changes; the steps with suction counted (reported); every face blowing
    (mdot > 0 on both sides) in the last file; FUSS's clock past T (default 2 s); and T_w(T) on every face within
    1500-2500 K, interpolated linearly in time between the plate-seb.txt rows that bracket T. The window is GATED only
    for T >= 30 s (the .slow run). It is the radiative-equilibrium design (1637 K), which the 2-cm TACOT plate does not
    reach in 2 s (README.md: the gate run's T_w at 2 s); below 30 s it is reported.
The stagnation face's T_w(T) and mdot_pg(T) (i = 1) are printed for G6 and G5; so is the trend of MOSE's density
residual over the run (reported). Exit 0 on PASS, 1 on FAIL.
"""
import importlib.util
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("check307", os.path.join(HERE, "..", "coupled-307", "check.py"))
c307 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(c307)
at = c307.at
_spec = importlib.util.spec_from_file_location("hr_producer", os.path.join(HERE, "..", "..", "tools", "hr_producer.py"))
hrp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(hrp)

TOL_MASS, TOL_SEB, TOL_BPG, TOL_EM = 1.0e-12, 1.0e-7, 1.0e-14, 1.0e-12
RELAX_WARNING = "while FUSS advances in physical time"   # the key words of hydra-MF's warning of the factor
# [J/kg]: G2-net's bound, 1.2 x the largest value over the suction-free steps of the gate run that set it, rounded up
# to two digits: 1.2 x 1.1057e4 = 1.3268e4 -> 1.4e4 (README.md, "The bounds": an earlier version of the coupler, not repeated on this tree).
# Its red, the pure-H2 file at the gate, exceeds it by three orders; the 10-species gas at the gate by 1.63 x.
G2_NET_MAX = 1.4e4
TW_BAND = (1500.0, 2500.0)
TW_BAND_FROM = 30.0                          # [s]: the window is gated from this t_end on, reported below it


def wall_files(case):
    files = c307.glob.glob(os.path.join(case, "OUTPUT", "hydra-wall*.tec"))
    return sorted(files, key=lambda f: int(re.search(r"hydra-wall(\d*)\.tec", f).group(1) or 10 ** 9))


def at_time(rows, key, t_end):
    """{face: value at t_end} interpolated linearly between the two seb rows of each face that bracket t_end."""
    by = {}
    for r in rows:
        by.setdefault((r["b"], r["i"], r["j"], r["k"], r["f"]), []).append((r["time"], r[key]))
    out = {}
    for face, s in by.items():
        s.sort()
        for (t0, v0), (t1, v1) in zip(s, s[1:]):
            if t0 <= t_end <= t1:
                out[face] = v0 + (v1 - v0) * (t_end - t0) / (t1 - t0) if t1 > t0 else v1
                break
    return out


def gas_trend(case):
    """Reported: MOSE's density residual over the four quarters of the run (geometric means of OUTPUT/gas-residual-
    history.dat). The gas of this case rings when its iteration is unstable (a growing residual; see README.md), and
    then hydra's per-step d(rhoeUeCH)/rhoeUeCH measures that noise, not the coupling (G6)."""
    path = os.path.join(case, "OUTPUT", "gas-residual-history.dat")
    if not os.path.exists(path):
        print("run: no %s" % path)
        return
    r = []
    for line in open(path):
        w = line.split()
        if len(w) > 2 and not w[0][0].isalpha():
            r.append(float(w[2]))
    n = len(r) // 4
    if n == 0:
        print("run: gas residual: %d rows, too few for quarters" % len(r))
        return
    q = [math.exp(sum(math.log(max(v, 1e-300)) for v in r[k * n:(k + 1) * n]) / n) for k in range(4)]
    print("run: gas density residual, geometric mean of each quarter of %d rows: %s; last/second %.3g (reported)"
          % (len(r), " ".join("%.3e" % v for v in q), q[3] / q[1]))


def ini_key(case, section, key):
    """[section] key of CASE/input.ini, or None (the last value wins, as in hydra's reader)."""
    sec, val = None, None
    for line in open(os.path.join(case, "input.ini")):
        t = line.split(";", 1)[0].strip()
        if t.startswith("[") and t.endswith("]"):
            sec = t[1:-1].strip()
        elif sec == section and "=" in t and t.split("=", 1)[0].strip() == key:
            val = t.split("=", 1)[1].strip()
    return val


def fuss_gas(path):
    """FUSS's gas table (INPUT/<solid>-gas.dat, "T p M h mu" zones by pressure): [(p, rows)] by increasing p."""
    zones, cur = [], None
    for line in open(path):
        if line.startswith("ZONE"):
            cur = (float(re.search(r"p=([0-9.Ee+-]+)", line).group(1)), [])
            zones.append(cur)
            continue
        t = line.split()
        if cur is not None and len(t) == 5:
            try:
                cur[1].append([float(v) for v in t])
            except ValueError:
                pass
    return sorted(zones)


def h_gas(zones, p, T):
    """h_g(p, T) as FUSS's Gas_State reads its table: linear in T between the rows (every 1 K from the first), linear
    in p between the zones."""
    def look(rows):
        i = int(T - rows[0][0])
        a, b = rows[i], rows[i + 1]
        return a[3] + (T - a[0]) / (b[0] - a[0]) * (b[3] - a[3])
    ps = [z[0] for z in zones]
    ip = len(ps) - 2
    while ip > 0 and p < ps[ip]:
        ip -= 1
    wp = (p - ps[ip]) / (ps[ip + 1] - ps[ip])
    return (1.0 - wp) * look(zones[ip][1]) + wp * look(zones[ip + 1][1])


def dump_pw(path):
    """{face: [p_w after FUSS step 1, 2, ...]} from hydra's env-dump (its first row per face is the setup's)."""
    out, face = {}, None
    for line in open(path):
        if line.startswith("// face"):
            face = tuple(int(v) for v in line.split()[2:7])
            out[face] = []
        elif face is not None and line.strip() and not line.startswith("//"):
            out[face].append(float(line.split()[1]))
    return {f: v[1:] for f, v in out.items()}


def blown_gas(case):
    """(name, y(T)): the deck's [MOSE-Coupled-Wall] blown gas, as MOSE's Pyrolysis_Gas gives it at T."""
    fname, fixed = ini_key(case, "MOSE-Coupled-Wall", "pyrolysis-gas-file"), \
        ini_key(case, "MOSE-Coupled-Wall", "pyrolysis-gas")
    if fname in (None, "none"):
        y = [float(v) for v in fixed.split()]
        return "pyrolysis-gas", lambda T: y
    Ts, Ys = [], []
    for line in open(os.path.join(case, "INPUT", "gas-" + fname)):
        w = line.split()
        if not w or w[0].startswith(("#", "//")) or w[0] == "species":
            continue
        Ts.append(float(w[0]))
        Ys.append([float(v) for v in w[1:]])

    def y_of(T):
        if not T > Ts[0]:
            return Ys[0]
        if T >= Ts[-1]:
            return Ys[-1]
        lo, hi = 0, len(Ts) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if Ts[mid] <= T:
                lo = mid
            else:
                hi = mid
        w = (T - Ts[lo]) / (Ts[hi] - Ts[lo])
        return [a + w * (b - a) for a, b in zip(Ys[lo], Ys[hi])]
    return "pyrolysis-gas-file " + fname, y_of


def pw_identity(case):
    """The wall-pressure identity: (rows compared, rows that differ, faces) of the env-dump against the wall-pressure-file, or None."""
    pwf, dump = ini_key(case, "HYDRA-Ablation", "wall-pressure-file"), ini_key(case, "HYDRA-Ablation", "env-dump")
    if pwf in (None, "none"):
        return None
    ref = {}
    for line in open(os.path.join(case, "INPUT", pwf)):
        w = line.split()
        if w and not w[0].startswith(("//", "#")):
            ref[tuple(int(v) for v in w[:5])] = float(w[5])
    if dump in (None, "none") or not os.path.exists(os.path.join(case, "OUTPUT", dump)):
        return ("no env-dump", ref)
    n = bad = 0
    face, first = None, False
    for line in open(os.path.join(case, "OUTPUT", dump)):
        if line.startswith("// face"):
            face, first = tuple(int(v) for v in line.split()[2:7]), True
            continue
        if line.startswith("//") or not line.strip() or face is None:
            continue
        if first:                                    # the row at FUSS's start time, without values (its setup)
            first = False
            continue
        n += 1
        bad += 0 if float(line.split()[1]) == ref.get(face) else 1
    return (n, bad, ref)


def main(argv):
    args, t_end, hr_file = [], 2.0, os.path.join(HERE, "ref", "plate-ablation-wall.adiabatic.dat")
    i = 0
    while i < len(argv):
        if argv[i] == "--t-end":
            t_end = float(argv[i + 1]); i += 2
        elif argv[i] == "--hr":
            hr_file = os.path.abspath(argv[i + 1]); i += 2
        else:
            args.append(argv[i]); i += 1
    case = os.path.abspath(args[0])
    files = wall_files(case)
    if not files:
        print("G2 no OUTPUT/hydra-wall*.tec  FAIL")
        return 1
    ok = True
    worst_mass, mism_T, mism_m, ncell, last = 0.0, 0, 0, 0, None
    gas_name, y_pg = blown_gas(case)
    thermo = hrp.Thermo(os.path.join(case, "INPUT", "gas-thermo.dat"))
    datum = float(ini_key(case, "HYDRA-Ablation", "enthalpy-datum"))
    diter = int(ini_key(case, "HYDRA-IO", "coupling-diter"))
    e_files = []
    for f in files:
        z = c307.read_wall(f)
        F = [v for k, v in z.items() if k.startswith("plate-")][0]
        M = [v for k, v in z.items() if k.startswith("gas-")][0]
        n = len(F["Tw"])
        assert n == len(M["Tw"]), "the two zones do not pair"
        ncell += n
        mism_T += sum(1 for c in range(n) if F["Tw"][c] != M["Tw"][c])
        mism_m += sum(1 for c in range(n) if F["mdot"][c] != M["mdot"][c])
        aF, aM = c307.face_areas(F), c307.face_areas(M)
        sF = sum(float(F["mdot"][c]) * aF[c] for c in range(n))
        sM = sum(float(M["mdot"][c]) * aM[c] for c in range(n))
        if sF != 0.0 or sM != 0.0:
            worst_mass = max(worst_mass, abs(sF - sM) / max(abs(sF), abs(sM)))
        last = (F, M, sF, sM)
        if all(float(v) > 0.0 for v in M["mdot"]):
            num = re.search(r"hydra-wall(\d*)\.tec", f).group(1)
            e_files.append((int(num) * diter if num else None, F, M, aM))
    good = mism_T == 0 and mism_m == 0
    ok &= good
    print("G2 wiring: %d files, %d faces: T_w differs on %d, mdot on %d (FUSS face vs its MOSE partner, as printed)  %s"
          % (len(files), ncell, mism_T, mism_m, "PASS" if good else "FAIL"))
    good = worst_mass <= TOL_MASS
    ok &= good
    print("G2 mass, files: sum mdot*A, 307 faces vs partners: worst %.3e relative (<= %.0e); last %.6e vs %.6e kg/s  %s"
          % (worst_mass, TOL_MASS, last[2], last[3], "PASS" if good else "FAIL"))
    steps, worst_step, suck_steps, suck_max, held_steps, gaps = 0, 0.0, 0, 0, 0, []
    energy, dh_blow, dh_suck = {}, [], []
    pat_e = re.compile(r"\[hydra 307\] step (\d+) .* energy FUSS +(\S+) MOSE +(\S+) W \(rel +(\S+)\)")
    pat = re.compile(r"\[hydra 307\] step (\d+) +t +(\S+) .* held +(\d+) .* mass FUSS +(\S+) MOSE +(\S+) kg/s "
                     r"\(rel +(\S+)\) +suction (\d+)")
    for line in open(os.path.join(case, "run.log")):
        me = pat_e.search(line)
        if me:
            gaps.append((int(me.group(1)), float(me.group(4))))
            energy[int(me.group(1))] = (float(me.group(2)), float(me.group(3)))
        m = pat.search(line)
        if not m:
            continue
        step, t_step, sF_step = int(m.group(1)), float(m.group(2)), float(m.group(4))
        if me and sF_step != 0.0:
            dh = abs(float(me.group(2)) - float(me.group(3))) / abs(sF_step)
            (dh_blow if int(m.group(7)) == 0 else dh_suck).append((dh, step, t_step))
        steps += 1
        held_steps += 1 if int(m.group(3)) > 0 else 0
        worst_step = max(worst_step, float(m.group(6)))
        if int(m.group(7)) > 0:
            suck_steps += 1
            suck_max = max(suck_max, int(m.group(7)))
    good = steps > 0 and worst_step <= TOL_MASS
    ok &= good
    print("G2 mass, every coupling step: %d steps reported, worst %.3e relative (<= %.0e)  %s"
          % (steps, worst_step, TOL_MASS, "PASS" if good else "FAIL"))
    if gaps:
        g = [v for _, v in gaps]
        print("G2 energy, the report's relative gap (printed, not bounded): step %d %.4e, step %d %.4e, range %.4e..%.4e"
              % (gaps[0][0], gaps[0][1], gaps[-1][0], gaps[-1][1], min(g), max(g)))
        if dh_suck:
            w = max(dh_suck)
            print("G2 energy, steps with suction (reported): %d steps, |E_F - E_M| / |sum mdot A| up to "
                  "%.4e J/kg (step %d, t %.4g s)" % (len(dh_suck), w[0], w[1], w[2]))
        if dh_blow:
            w, lo = max(dh_blow), min(dh_blow)
            good = G2_NET_MAX is None or w[0] <= G2_NET_MAX
            print("G2-net (%s), steps without suction: %d steps from step %d (t %.4g s), |E_F - E_M| / |sum mdot A| "
                  "%.4e..%.4e J/kg, largest at step %d (t %.4g s), last %.4e (%s)  %s"
                  % (gas_name, len(dh_blow), dh_blow[0][1], dh_blow[0][2], lo[0], w[0], w[1], w[2], dh_blow[-1][0],
                     "no bound yet, reported" if G2_NET_MAX is None else "<= %.4g" % G2_NET_MAX,
                     "PASS" if good else "FAIL"))
        else:
            good = False
            print("G2 energy: no coupling step without suction  FAIL")
        ok &= good
    else:
        print("G2 energy: no energy line in run.log  FAIL")
        ok = False
    last_step = max(energy) if energy else None
    kf = int(ini_key(case, "HYDRA-Parameters", "FUSS-iter"))
    zones = fuss_gas(os.path.join(case, "INPUT", "plate-gas.dat"))
    dump = ini_key(case, "HYDRA-Ablation", "env-dump")
    pw_dump = dump_pw(os.path.join(case, "OUTPUT", dump)) \
        if dump not in (None, "none") and os.path.exists(os.path.join(case, "OUTPUT", dump)) else None
    worst_f, worst_e, n_e = 0.0, 0.0, 0
    for step, F, M, aM in e_files:
        step = last_step if step is None else step
        if step not in energy:
            continue
        n_e += 1
        Tw, md = [float(v) for v in M["Tw"]], [float(v) for v in M["mdot"]]
        # FUSS's p_w: the env-dump's row of the step's last FUSS step (what hydra handed it), else MOSE's
        pw = [pw_dump[face][step * kf - 1] for face in sorted(pw_dump)] if pw_dump else [float(v) for v in M["pw"]]
        e_m = sum(md[c] * (thermo.mixture_enthalpy(Tw[c], y_pg(Tw[c])) + datum) * aM[c] for c in range(len(Tw)))
        e_f = sum(float(F["mdot"][c]) * h_gas(zones, pw[c], float(F["Tw"][c])) * aM[c] for c in range(len(Tw)))
        worst_e = max(worst_e, abs(energy[step][1] - e_m) / max(abs(e_m), 1e-300))
        worst_f = max(worst_f, abs(energy[step][0] - e_f) / max(abs(e_f), 1e-300))
    good = n_e > 0 and worst_e <= TOL_EM and worst_f <= TOL_EM
    ok &= good
    print("G2 energy arithmetic (%s): at %d wall-file steps where every partner blows, MOSE's energy recomputed from the "
          "faces (its thermo, the blown gas at T_w) worst %.3e relative, FUSS's (its gas table at p_w, T_w) %.3e "
          "(<= %.0e)  %s" % (gas_name, n_e, worst_e, worst_f, TOL_EM, "PASS" if good else "FAIL"))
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
    print("G7 SEB: %d rows of plate-seb.txt: max |F|/max|term| %.3e (<= %.0e), B'pg identity %.3e (<= %.0e)  %s"
          % (len(rows), f_rel, TOL_SEB, bpg_rel, TOL_BPG, "PASS" if good else "FAIL"))
    hr = c307.read_hr(hr_file)
    keys = [(r["b"], r["i"], r["j"], r["k"], r["f"]) for r in rows]
    missing = sorted(set(k for k in keys if k not in hr))
    differ = sorted(set(k for k, r in zip(keys, rows) if k in hr and r["h_r"] != hr[k]))
    good = len(rows) > 0 and not missing and not differ
    ok &= good
    print("P2 h_r round trip: %d faces against %s: %d differ, %d without a row  %s"
          % (len(set(keys)), os.path.basename(hr_file), len(differ), len(missing), "PASS" if good else "FAIL"))
    pwid = pw_identity(case)
    if pwid is None:
        print("wall-pressure identity p_w: no wall-pressure-file (MOSE's p_w handed live)")
    elif pwid[0] == "no env-dump":
        print("wall-pressure identity p_w: wall-pressure-file set (%d faces), no env-dump to check it on" % len(pwid[1]))
    else:
        good = pwid[0] > 0 and pwid[1] == 0
        ok &= good
        print("wall-pressure identity p_w: %d env-dump rows over %d faces, %d differ from the wall-pressure-file  %s"
              % (pwid[0], len(pwid[2]), pwid[1], "PASS" if good else "FAIL"))
    good = steps > 0 and held_steps == 0
    ok &= good
    print("run: the coefficient held on %d of %d coupling steps  %s" % (held_steps, steps, "PASS" if good else "FAIL"))
    omega = float(ini_key(case, "HYDRA-Ablation", "coefficient-relaxation") or 1.0)
    log = list(open(os.path.join(case, "run.log")))
    warns = [n for n, line in enumerate(log) if RELAX_WARNING in line]
    first = next((n for n, line in enumerate(log) if "[hydra 307] step" in line), None)
    want = 1 if omega < 1.0 else 0
    good = len(warns) == want and (want == 0 or (first is not None and warns[0] < first))
    ok &= good
    print("run: the warning of coefficient-relaxation %g printed %d time(s)%s (once, before the first report line, when "
          "below 1; else never)  %s" % (omega, len(warns), "" if not warns or first is None else
                                         (", before the first report line" if warns[0] < first else ", after it"),
                                         "PASS" if good else "FAIL"))
    print("run: suction on %d coupling steps (up to %d faces; reported)" % (suck_steps, suck_max))
    F, M = last[0], last[1]
    blowF = sum(1 for v in F["mdot"] if float(v) > 0.0)
    blowM = sum(1 for v in M["mdot"] if float(v) > 0.0)
    good = blowF == len(F["mdot"]) and blowM == len(M["mdot"])
    ok &= good
    print("run: last file: %d of %d FUSS faces emit gas, %d of %d MOSE partners blow  %s"
          % (blowF, len(F["mdot"]), blowM, len(M["mdot"]), "PASS" if good else "FAIL"))
    t_last = max(r["time"] for r in rows) if rows else 0.0
    tw = at_time(rows, "T_w", t_end)
    md = at_time(rows, "mdot_pg", t_end)
    inband = all(TW_BAND[0] <= v <= TW_BAND[1] for v in tw.values())
    good = t_last >= t_end and len(tw) == len(set(keys)) and (inband or t_end < TW_BAND_FROM)
    ok &= good
    if tw:
        stag = min(tw, key=lambda k: k[1])
        print("run: FUSS clock %.6g s (>= %g); T_w(%g s) %.2f..%.2f K over %d faces (in %g..%g K: %s%s)  %s"
              % (t_last, t_end, t_end, min(tw.values()), max(tw.values()), len(tw), TW_BAND[0], TW_BAND[1],
                 "yes" if inband else "no", "" if t_end >= TW_BAND_FROM else
                 "; reported, gated from t_end %g s" % TW_BAND_FROM, "PASS" if good else "FAIL"))
        print("stagnation face %s at t = %g s: T_w %.6f K, mdot_pg %.6e kg/(m2 s)" % (stag, t_end, tw[stag], md[stag]))
    else:
        print("run: FUSS clock %.6g s, no seb rows bracket t = %g s  FAIL" % (t_last, t_end))
    gas_trend(case)
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
