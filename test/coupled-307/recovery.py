#!/usr/bin/env python3
"""
P3, the recovery factor of the adiabatic-wall MOSE run behind ref/plate-ablation-wall.adiabatic.dat.

    python3 recovery.py ADIABATIC_DIR [--band LO HI] [--Pr1]

r(x) = (T_aw - T_e)/(T0 - T_e) per partner face, from OUTPUT/wall.tec (zone B1F3, Tw by name; x the face centre):
T0 = 295.34 K (the 401 inlet's total temperature), T_e = T0/(1 + 0.2 M^2) = 292.996 K at Mach 0.2 (p0/p = 102828/1e5, the
outlet's back pressure), T0 - T_e = 2.344 K. For a laminar flat plate with constant properties r = Pr^1/2 = 0.837 at
Pr = 0.700 (cp 1004.5, mu 1.79352e-4, k 0.25737), T_aw = 294.957 K. Its job: catch a producer or run that delivers the
edge temperature (r = 0) or the total one (r = 1). The gate: every face of 0.2 <= x <= 0.8 m within [LO, HI] (default the
band measured on the adiabatic run, plus a margin; see the README). --Pr1: the variant with k = cp mu (Pr = 1), where
Crocco-Busemann gives T_aw = T0 (r = 1): reported, not gated.
"""
import math
import os
import re
import sys

T0 = 295.34
MACH, GAMMA = 0.2, 1.4
T_E = T0 / (1.0 + 0.5 * (GAMMA - 1.0) * MACH ** 2)
BAND = (0.83, 0.85)              # the measured band plus a margin (README); see main()


def read_zone(path, zone):
    """{var: [values]} and dims of one zone of an ORION ASCII (BLOCK) file."""
    lines = open(path).read().split("\n")
    names = [v.strip('"') for v in lines[0].split("=", 1)[1].split()]
    zs = [n for n, l in enumerate(lines) if l.lstrip().startswith("ZONE")]
    for n, z in enumerate(zs):
        if re.search(r"T = %s," % zone, lines[z]):
            ni, nj, nk = (int(v) for v in re.search(r"I=(\d+), J=(\d+), K=(\d+)", lines[z]).groups())
            end = zs[n + 1] if n + 1 < len(zs) else len(lines)
            vals = [float(l) for l in lines[z + 1:end] if l.strip()]
            nn, nc = ni * nj * nk, max(ni - 1, 1) * max(nj - 1, 1) * max(nk - 1, 1)
            out, off = {}, 0
            for v in names:
                m = nn if v in ("x", "y", "z") else nc
                out[v] = vals[off:off + m]
                off += m
            return out, (ni, nj, nk)
    raise SystemExit("%s: no zone %s" % (path, zone))


def main():
    args = sys.argv[1:]
    pr1 = "--Pr1" in args
    args = [a for a in args if a != "--Pr1"]
    band = BAND
    if "--band" in args:
        k = args.index("--band")
        band = (float(args[k + 1]), float(args[k + 2]))
        del args[k:k + 3]
    adir = os.path.abspath(args[0])
    z, (ni, nj, nk) = read_zone(os.path.join(adir, "OUTPUT", "wall.tec"), "B1F3")
    x = [0.25 * (z["x"][i] + z["x"][i + 1] + z["x"][i + ni] + z["x"][i + 1 + ni]) for i in range(ni - 1)]
    taw = z["Tw"]
    r = [(t - T_E) / (T0 - T_E) for t in taw]
    sel = [n for n in range(len(x)) if 0.2 <= x[n] <= 0.8]
    lo, hi = min(r[n] for n in sel), max(r[n] for n in sel)
    print("adiabatic run %s: T0 %.3f K, T_e %.3f K (Mach %.1f), T0 - T_e %.4f K" % (adir, T0, T_E, MACH, T0 - T_E))
    for n in list(range(0, len(x), 15)) + [len(x) - 1]:
        print("   x %.4f m  T_aw %.6f K  r %.4f" % (x[n], taw[n], r[n]))
    print("   0.2 <= x <= 0.8 m (%d faces): r %.4f .. %.4f, T_aw %.4f .. %.4f K" % (
        len(sel), lo, hi, min(taw[n] for n in sel), max(taw[n] for n in sel)))
    if pr1:
        dev = max(abs(taw[n] - T0) for n in sel) / (T0 - T_E)
        print("Pr = 1 (reported, not gated): max |T_aw - T0|/(T0 - T_e) = %.4f over 0.2 <= x <= 0.8 m "
              "(Crocco-Busemann: 0)" % dev)
        return 0
    ok = band[0] <= lo and hi <= band[1]
    print("P3 recovery factor: r in [%.4f, %.4f] on 0.2 <= x <= 0.8 m, band [%.2f, %.2f] (Pr^1/2 = %.4f)  %s"
          % (lo, hi, band[0], band[1], math.sqrt(0.7), "PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
