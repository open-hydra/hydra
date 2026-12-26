#!/usr/bin/env python3
"""
G6 of the hot-nitrogen case, coupling convergence, on hydra-MF runs of generate.py decks that
differ only in FUSS-iter k and MOSE-iter N:

    python3 g6.py RUN [RUN ...] [--red RUN] [--t-end T] [--from T0] [--ref REF] [--test RUN]
    python3 g6.py <run_5_50> <run_5_100> <run_2_50> --red <run_5_5> --test <run_1_50>

The fit uses (5, 50), (5, 100) and (2, 50); (1, 50) is held out of it, as --test; (5, 5) is only the red. No --ref file
is committed.

For each RUN (k and N read from its input.ini): T_w(T) of the stagnation face (plate b 1 i 1 f 4, interpolated in time
between the plate-seb.txt rows that bracket T, as check.py does; default T = 2 s), and hydra's per-step proxy, the
largest `max dTw/Tw` and the coefficient's jump of the [hydra 307] lines (report-diter = 1) with t >= T0 (default
0.2 s: before it the wall heats by tens of K per coupling step on every (k, N), ~90 K in the first 2.25 ms at the
cold-wall flux, so the proxy reads the start-up, not the coupling). The jump is `max dC_raw/C` where the line has it
(with coefficient-relaxation: MOSE's raw coefficient against the one handed at the step before), else `max
d(rhoeUeCH)/rhoeUeCH`: with [HYDRA-Ablation] coefficient-relaxation omega < 1 the latter is omega times the raw jump, and
a gate on it would pass by construction.
Gates (set from the case's runs, never tighter than measured; the values below are those of the runs that set them,
with an earlier version of the coupler, not repeated on this tree):
- order: with three RUNs or more, T_w(T) converges smoothly in k/N (FUSS steps per MOSE iteration): every two
  consecutive slopes (the RUNs sorted by k/N) agree within SLOPE_TOL = 10 %. This gates smooth convergence, not first
  order: a sequence of slopes each 7.7 % steeper than the last passes it (below). The least-squares intercept
  T_inf and each RUN's offset from it are printed; when the convergence is slower than first order, both are
  underestimates. Measured: 1151.8 / 1220.7 / 1235.6 K at k/N 0.10 / 0.05 / 0.04, slopes -1377.5 and -1493.3 K, 7.7 %
  apart, T_inf 1290.8 K.
- red: the --red RUN (N = 5) decouples. It holds C (hydra's `held` > 0) on at least half its couplings, and on more
  than RED_FACTOR = 10 times the largest fraction of any RUN. Measured: 799/800 against 0/800.
  Its T_w(T) is printed, not gated: a frozen C near the physical one heats the plate to a T_w near the RUNs' (1132.9 K
  against 1151.8-1268.0 K), so T_w does not discriminate.
- with --ref, every RUN whose (k, N) the file lists stays within its band of the T_w(T) recorded there.
- with --test RUN, a run at a k/N the fit does not use: the least-squares line of the RUNs predicts
  its T_w(T), T_inf + slope k/N, between the extrapolations of the lines through consecutive RUNs (sorted by k/N);
  the measured T_w(T) must lie in that range widened by the fit's largest residual. Measured:
  (1, 50) predicted 1263.0 K, range 1261.5..1266.1 K, measured 1268.0 K: FAIL. Not first order
  over the measured range, k/N 0.02-0.1: each consecutive slope is 7.7 % steeper than the last (-1377.5, -1493.3,
  -1617.7 K per unit k/N); the three fit RUNs alone could not show it, since the 10 % slope check passes such a
  sequence.
The per-step proxy is printed per RUN, not gated: the largest dTw/Tw and raw coefficient jump from T0.
- From 1 s it is <= 0.33 % for N/k >= 20.
- Before that it is dominated by faces turning from suction to blowing. MOSE's wall gas then swaps N2 <-> pyrolysis
  gas, so h_ew and C jump by construction.
The old spread rule (the red outside 1.2 x the RUNs' spread) is printed too. Exit 0 on PASS, 1 on FAIL.
"""
import importlib.util
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("check_n2stag", os.path.join(HERE, "check.py"))
ck = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ck)

PROXY_MAX = 0.01                             # printed for comparison only (not gated)
SLOPE_TOL, RED_FACTOR = 0.10, 10.0
STAG = (1, 1, 60, 1, 4)                      # plate b i j k f of the stagnation face (i = 1, the surface row j = NJS)
PAT = re.compile(r"\[hydra 307\] step (\d+) +t +(\S+) +max dTw/Tw +(\S+) +max d\(rhoeUeCH\)/rhoeUeCH +(\S+)")
PAT_RAW = re.compile(r"max dC_raw/C +(\S+)")


def ini_kn(run):
    kn = {}
    for line in open(os.path.join(run, "input.ini")):
        m = re.match(r"\s*(FUSS-iter|MOSE-iter)\s*=\s*(\d+)", line)
        if m:
            kn[m.group(1)] = int(m.group(2))
    return kn["FUSS-iter"], kn["MOSE-iter"]


def proxy(run, t0):
    """(steps, steps from t0, max dTw/Tw from t0, its t, max dC/C from t0, its t, max of both over the run)."""
    n = n0 = 0
    best_t, best_c, whole = (0.0, None), (0.0, None), 0.0
    for line in open(os.path.join(run, "run.log")):
        m = PAT.search(line)
        if not m:
            continue
        n += 1
        raw = PAT_RAW.search(line)
        t, dt, dc = float(m.group(2)), float(m.group(3)), float(raw.group(1) if raw else m.group(4))
        whole = max(whole, dt, dc)
        if t < t0:
            continue
        n0 += 1
        if dt > best_t[0]:
            best_t = (dt, t)
        if dc > best_c[0]:
            best_c = (dc, t)
    return n, n0, best_t, best_c, whole


def held_fraction(run):
    """(couplings with a held face, couplings) from hydra's [hydra 307] lines of RUN/run.log."""
    n = h = 0
    for line in open(os.path.join(run, "run.log")):
        m = re.search(r"\[hydra 307\] step \d+ .* held +(\d+)", line)
        if m:
            n += 1
            h += 1 if int(m.group(1)) > 0 else 0
    return h, n


def main(argv):
    runs, red, t_end, t0, ref, test = [], None, 2.0, 0.2, None, None
    i = 0
    while i < len(argv):
        a = argv[i]
        if a in ("--red", "--t-end", "--from", "--ref", "--test"):
            v = argv[i + 1]
            i += 2
            if a == "--red":
                red = os.path.abspath(v)
            elif a == "--t-end":
                t_end = float(v)
            elif a == "--from":
                t0 = float(v)
            elif a == "--test":
                test = os.path.abspath(v)
            else:
                ref = os.path.abspath(v)
        else:
            runs.append(os.path.abspath(a))
            i += 1
    if not runs or red in runs or (test and test in runs):
        print(__doc__)
        return 1
    ok, tw, red_tw, held = True, {}, None, {}
    for run in runs + ([red] if red else []):
        k, N = ini_kn(run)
        n, n0, (dt, tt), (dc, tc), whole = proxy(run, t0)
        rows = ck.c307.at.read_seb(run, "plate-")
        v = ck.at_time(rows, "T_w", t_end).get(STAG)
        is_red = run == red
        worst = max(dt, dc)
        held[run] = held_fraction(run)
        if is_red:
            red_tw = v
            print("G6 red (k, N) = (%d, %d) %s: %d coupling steps, %d from t = %g s: max dTw/Tw %.3e (t %s), max dC/C"
                  " %.3e (t %s) (whole run %.3e; printed, not gated); T_w(%g s) at the stagnation face %s"
                  % (k, N, os.path.basename(run), n, n0, t0, dt, "%.4f" % tt if tt else "-", dc,
                     "%.4f" % tc if tc else "-", whole, t_end, "%.3f K" % v if v is not None else "MISSING (run short)"))
            continue
        good = n0 > 0 and v is not None
        ok &= good
        if v is not None:
            tw[(k, N)] = v
        print("G6 (k, N) = (%d, %d) %s: %d coupling steps, %d from t = %g s: max dTw/Tw %.3e (t %s), max dC/C %.3e"
              " (t %s) (whole run %.3e; proxy %s 1 %%, printed); held on %d of %d couplings; T_w(%g s) at the stagnation"
              " face %s  %s"
              % (k, N, os.path.basename(run), n, n0, t0, dt, "%.4f" % tt if tt else "-",
                 dc, "%.4f" % tc if tc else "-", whole, "<=" if worst <= PROXY_MAX else ">", held[run][0], held[run][1],
                 t_end, "%.3f K" % v if v is not None else "MISSING (run short)", "PASS" if good else "FAIL (no T_w)"))
    s = None
    if len(tw) > 1:
        s = max(tw.values()) - min(tw.values())
        print("G6 spread of T_w(%g s) over %d runs: %.3f K (%.3e relative); 1.2 x spread = %.3f K"
              % (t_end, len(tw), s, s / max(tw.values()), 1.2 * s))
    if len(tw) >= 3:
        pts = sorted((k / float(N), v) for (k, N), v in tw.items())
        sl = [(b[1] - a[1]) / (b[0] - a[0]) for a, b in zip(pts, pts[1:])]
        mx = sum(x for x, _ in pts) / len(pts); my = sum(y for _, y in pts) / len(pts)
        b1 = sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, _ in pts)
        tinf = my - b1 * mx
        dev = max(abs(a - b) / max(abs(a), abs(b)) for a, b in zip(sl, sl[1:]))
        good = dev <= SLOPE_TOL
        ok &= good
        print("G6 order: T_w(%g s) against k/N, slopes %s K per unit k/N, consecutive slopes %.1f %% apart (<= %.0f %%);"
              " least-squares intercept T_inf %.1f K; RUNs %s below it  %s"
              % (t_end, " ".join("%.1f" % v for v in sl), 100 * dev, 100 * SLOPE_TOL, tinf,
                 " ".join("%.1f %%" % (100 * (tinf - y) / tinf) for _, y in pts), "PASS" if good else "FAIL"))
        if test:
            k, N = ini_kn(test)
            x = k / float(N)
            v = ck.at_time(ck.c307.at.read_seb(test, "plate-"), "T_w", t_end).get(STAG)
            pred = tinf + b1 * x
            lines = [a[1] + (b[1] - a[1]) / (b[0] - a[0]) * (x - a[0]) for a, b in zip(pts, pts[1:])]
            res = max(abs(y - (tinf + b1 * xx)) for xx, y in pts)
            lo, hi = min(lines) - res, max(lines) + res
            good = v is not None and lo <= v <= hi
            ok &= good
            print("G6 test (k, N) = (%d, %d) %s, k/N %.4g: predicted T_w(%g s) %.1f K (least squares; consecutive lines "
                  "%s K, largest residual %.2f K: %.1f..%.1f K), measured %s  %s"
                  % (k, N, os.path.basename(test), x, t_end, pred, " ".join("%.1f" % w for w in lines), res, lo, hi,
                     "%.3f K (%+.2f K)" % (v, v - pred) if v is not None else "MISSING (run short)",
                     "PASS" if good else "FAIL"))
    else:
        ok = False
        print("G6 order: %d RUN(s) with T_w(%g s); three or more are needed  FAIL" % (len(tw), t_end))
    recorded, band = {}, None
    if ref:
        for line in open(ref):
            w = line.split()
            if not w or w[0].startswith("#"):
                continue
            if w[0] == "band":
                band = float(w[1])
            else:
                recorded[(int(w[0]), int(w[1]))] = float(w[2])
        for kn, v in sorted(tw.items()):
            if kn not in recorded:
                continue
            good = band is not None and abs(v - recorded[kn]) <= band
            ok &= good
            print("G6 (k, N) = %s: T_w %.3f K vs %.3f K recorded, |diff| %.3f K (<= band %s K)  %s"
                  % (kn, v, recorded[kn], abs(v - recorded[kn]), band, "PASS" if good else "FAIL"))
    if red:
        rh, rn = held[red]
        fr = rh / float(max(rn, 1))
        fmax = max(h / float(max(n, 1)) for r, (h, n) in held.items() if r != red)
        good = rn > 0 and fr >= 0.5 and fr > RED_FACTOR * fmax
        ok &= good
        print("G6 red: held on %d of %d couplings (%.3f; decoupled needs >= 0.5 and > %g x the largest RUN's %.4f)  %s"
              % (rh, rn, fr, RED_FACTOR, fmax, "PASS" if good else "FAIL"))
        if red_tw is not None and s is not None:
            d = min(abs(red_tw - x) for x in tw.values())
            print("G6 red: T_w %.3f K, %.3f K from the nearest run's (1.2 x spread %.3f K; printed, not gated)"
                  % (red_tw, d, 1.2 * s))
    print("G6 %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
