#!/usr/bin/env python3
"""
G1 and G5's CS1 run of the hot-nitrogen stagnation case, on a finished
hydra-MF run of a deck made by generate.py with [HYDRA-Ablation] env-dump set:

    python3 replay.py RUN_DIR --fuss FUSS [--work DIR] [--only g1|cs1|dense] [--cs1-sol-dtime DT]
    python3 replay.py RUN_DIR --stages --check SHARED_STEP_CHECK [--work DIR] [--freeze-stages] [--begin-from-stage]
    python3 replay.py --build-fuss DIR [--hydra-build BUILD_DIR]

FUSS is a standalone FUSS of the commit hydra compiles, built with hydra's flags (no -flto) on hydra's ORION and FiNeR:
--build-fuss makes one (below). Each run takes one thread; G1 and CS1 run side by side. The decks go to DIR/g1 and
DIR/cs1 (default RUN_DIR/replay).

G1, replay identity (exact). The solid deck of RUN_DIR alone: the <solid>- files of INPUT/ without the prefix (hydra's
    wall-file left out), the B' table, MESH/, the [FUSS-*] sections of input.ini with [FUSS-Parameters] iter-threshold =
    the dump's FUSS steps and time-threshold off, and the dump in INPUT/ as [FUSS-Ablation] coupled-env-file (one block
    per 307 face). FUSS must reproduce every FUSS output of the coupled run byte for byte:
    - field and wall files matched by SOLUTIONTIME. hydra's coupling-step postprocess writes extra files at the end of
      coupling steps (and shifts the numbering): those times have no standalone file, and each must be the FUSS clock at
      the end of a coupling step (a dump row of a multiple of FUSS-iter);
    - seb.txt and energy-budget.txt (rows at the output times), darcy.txt and residual-history.dat (rows at every step)
      row by row, after the rows hydra writes twice are dropped (its coupling-step postprocess calls FUSS's again) and the
      rows at its extra output times are set aside; bc306-state.dat (rewritten at every output) whole.
    Refused: a time-accurate coupled run (hydra imposed its shared step, which a standalone FUSS does not take; the
    dump's third line says so; when the dump is the stage-by-stage form the refusal names --stages, below), a restart,
    a dump that is not one block of steps + 1 rows per face.
    FUSS_GATE_SELFTEST=1 writes one value of the dump 1e-12 relative off (rhoeUeCH of the first step, first face) and
    runs G1 alone: G1 must FAIL. Not 1 ulp: on this case FUSS absorbs it. Measured on a 10-coupling run (an earlier
    version of the coupler):
    1 ulp and 1e-15 relative left every output identical, 1e-13 moved FUSS's own step sequence (every file differs).
    The likely absorber [inferred] is the SEB Newton solve, which returns the same T_w for so small a change.
G1 per stage (--stages). The same identity on hydra-MF's stage-by-stage path (a time-accurate run, the same RK2 or
    RK3 in MOSE and FUSS), where FUSS takes new exchange values at every stage: its env-dump is the stage-by-stage form
    ("// stages S steps M", then per face the rows "n k dt p_w rhoeUeCH h_r q_rad" of every step n: k = 0 the values
    handed before FUSS's Begin, which takes all four, then k = 1 .. S the last handed for each stage). The deck is
    G1's solid deck without coupled-env-file, the dump beside its input.ini, [FUSS-Parameters] iter-threshold = M;
    FUSS's test program (test/unit/shared_step_check replay env-dump.dat, --check) drives Shared_Step_Begin, _Stage
    and _End with the dump's dt, the values before Begin and those of each stage, and FUSS's postprocess as hydra-MF's
    coupling loop calls it. A stage hydra-MF evaluated again ([HYDRA-Ablation] stage-iterations) is replayed as ONE
    stage with its last values: the identity then also says that FUSS keeps nothing of the evaluations before the
    last. Compared as G1 (every step ends a coupling step here: FUSS-iter is 1 on this path); the FUSS clock is the
    sum of the dump's dt from 0 (a new run). Reds: --freeze-stages gives every stage the values of the step's first
    (it must FAIL from the first step on); --begin-from-stage gives Begin the values of the step's first stage in
    place of those before it (it must FAIL on a run whose first stage was evaluated again and whose Begin reads more
    than p_w: a new run of FUSS's gas-closure type2, whose first step runs a provisional pass of its stages at
    Begin; with one evaluation per stage the two rows are equal and it passes); FUSS_GATE_SELFTEST=1 writes the
    first step's first stage rhoeUeCH of the first face 1e-12 relative off (it must FAIL).
CS1 (G5's run). The same solid deck with every 307 face retyped 306, line 2 `0  T_inf  <B' table>  <env file>` (lambda
    0), the env file of a face holding the dump's last values of that face, `t p_w rhoeUeCH h_r q_rad 1 0 T_inf`
    (FUSS docs/user/boundary-conditions.md, "Env table"; chem 1, hconv 0 and T_edge = T_inf are what FUSS gives a 307
    face, Mod_Recession.f90 Ablation_Update_Env, and its 306 check refuses T_edge = 0), at t = 0 and at the coupled
    run's end: FUSS refuses an env table of fewer than two rows, and equal rows give the value exactly. It runs to the
    coupled run's end time (time-threshold;
    FUSS stops at the first step past it), writes its solution every DT (default t_end / 1000) and overwrites its
    files, so that its seb.txt is dense. G5: T_w(t) and mdot_pg(t) of the stagnation face (the smallest i) at the
    coupled run's plate-seb.txt rows, against CS1's interpolated linearly in t. Reported, not gated (the
    band is set from the measured run).
--only dense (not run by default): G1's deck in DIR/dense with [FUSS-IO] sol-diter = 1 and sol-overwrite = true, so
    that its seb.txt has a row per 307 face after every FUSS step (T_w, mdot_pg: what hydra hands MOSE at the end of
    each coupling step; g2l1.py reads it for G2-L1). Its check: the run ends at the dump's last row, and every
    row of the coupled run's seb.txt (hydra's duplicates dropped) is a row of the dense one, character for character
    (the extra outputs leave FUSS's state alone). FUSS_GATE_SELFTEST=1 applies to it too: the check must FAIL
    (measured on the gate run that set the gates: it fails on the run's end time, the 1e-12 change moving FUSS's step
    sequence; by hand, 640 of the coupled run's 640 seb.txt rows are then absent).
Exit 0 when G1 passes and CS1 ran (--only dense: when the dense run passes its check), 1 otherwise, 2 on a refusal.

--build-fuss DIR copies the FUSS the hydra build compiled (BUILD_DIR's cache: FUSS_SOURCE_DIR, else
    FETCHCONTENT_SOURCE_DIR_FUSS; the checkout's src/lib/FUSS only when the cache names neither; no .git, build*/, bin/)
    to DIR/FUSS, and hydra's ORION (the cache's ORION_SOURCE_DIR, else lib/ORION) and FiNeR (FiNeR_SOURCE_DIR, else
    lib/third_party/FiNeR) into its lib/ (and MORPH into its lib/MORPH, MORPH_PATH, when hydra has it: the cache's
    MORPH_PATH, else src/lib/MORPH), each source only read, prints which sources it took, and builds it
    there (REPLAY_BUILD_J jobs, default 8), as FUSS's CMake writes its executables into the source tree's bin/:
    ORION_PATH and FINER_PATH = those copies, the compilers, build type, options and
    CMAKE_Fortran_FLAGS{,_RELEASE,_TESTING,_DEBUG} of hydra's build tree (BUILD_DIR/CMakeCache.txt, default
    <checkout>/build/MF; all four, or FUSS's SetFortranFlags.cmake adds -flto), FUSS_EXE_SUFFIX=-nolto. It then
    compares the compile lines (flags and defines, the -J module directory aside) of the FUSS library, ORION, FiNeR,
    FiNeR's five dependencies and MORPH's library with hydra's, and prints the executable, DIR/FUSS/bin/FUSS-nolto, and
    FUSS's test program shared_step_check of the same build (the --check of --stages; whether it has the replay mode).
"""
import hashlib
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
# FUSS's text outputs: rows at its output times (time column), rows at every step, files rewritten whole
AT_OUTPUTS = {"seb.txt": 0, "energy-budget.txt": 0}
EVERY_STEP = ("darcy.txt", "residual-history.dat")
WHOLE = ("bc306-state.dat",)


class Refusal(Exception):
    pass


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()[:8]


# ------------------------------------------------------------------------------------------------------------------
# input.ini
# ------------------------------------------------------------------------------------------------------------------
def ini_blocks(text):
    """[(section or None, lines)] in file order; None holds the lines before the first section."""
    blocks = [(None, [])]
    for line in text.split("\n"):
        m = re.match(r"\s*\[([^\]]+)\]", line)
        if m:
            blocks.append((m.group(1).strip(), [line]))
        else:
            blocks[-1][1].append(line)
    return blocks


def ini_key(line):
    body = line.split(";", 1)[0]
    return body.split("=", 1)[0].strip() if "=" in body else None


def ini_get(blocks, section, key, default=None):
    for sec, lines in blocks:
        if sec == section:
            for line in lines[1:]:
                if ini_key(line) == key:
                    return line.split(";", 1)[0].split("=", 1)[1].strip()
    return default


def ini_set(lines, key, value):
    """Set key in a section's lines (its header first): the existing line replaced, or one added after the last."""
    out, done = list(lines), False
    for n, line in enumerate(out[1:], 1):
        if ini_key(line) == key:
            out[n] = "%-21s = %s" % (key, value)
            done = True
    if not done:
        last = max(n for n, line in enumerate(out) if line.strip())
        out.insert(last + 1, "%-21s = %s" % (key, value))
    return out


def fuss_ini(blocks, header, keys):
    """The [FUSS-*] sections with keys {section: {key: value}} set (a missing section appended), as text."""
    out, seen = [header], set()
    for sec, lines in blocks:
        if sec is None or not sec.startswith("FUSS-"):
            continue
        if sec in seen:
            raise Refusal("input.ini: section [%s] twice (FUSS keeps the first only)" % sec)
        seen.add(sec)
        for key, value in keys.get(sec, {}).items():
            lines = ini_set(lines, key, value)
        while len(lines) > 1 and not lines[-1].strip():
            lines = lines[:-1]
        out.append("\n".join(lines) + "\n")
    for sec in [s for s in keys if s not in seen]:
        lines = ["[%s]" % sec]
        for key, value in keys[sec].items():
            lines = ini_set(lines, key, value)
        out.append("\n".join(lines) + "\n")
    return "\n".join(out)


# ------------------------------------------------------------------------------------------------------------------
# The coupled run and the decks
# ------------------------------------------------------------------------------------------------------------------
def solid_prefix(run):
    """The phase prefix of the FUSS solid (its phase file says solid-bulk) and the prefixes of the other phases."""
    solid, other = [], []
    for f in sorted(os.listdir(os.path.join(run, "INPUT"))):
        if f.endswith("-phase.txt"):
            first = open(os.path.join(run, "INPUT", f)).readline().split()
            (solid if first and first[0] == "solid-bulk" else other).append(f[:-len("phase.txt")])
    if len(solid) != 1:
        raise Refusal("%s/INPUT: %d solid-bulk phase files, one expected" % (run, len(solid)))
    return solid[0], other


def face_of(line):
    return tuple(int(v) for v in line.split()[2:7])


def read_dump(path):
    """{face: [(t, row text)]} in file order, the faces in file order and the step count of line 2."""
    lines = open(path).read().split("\n")
    m = re.match(r"// (\d+) FUSS steps", lines[1]) if len(lines) > 3 else None
    if not m:
        raise Refusal("%s: line 2 does not give the FUSS steps (not an env-dump?)" % path)
    nsteps = int(m.group(1))
    if lines[2].startswith("// no replay"):
        raise Refusal("%s: %s" % (os.path.basename(path), lines[2][3:]))
    blocks, order, cur = {}, [], None
    for l in lines[4:]:
        if l.startswith("// face"):
            cur = face_of(l)
            if cur in blocks:
                raise Refusal("%s: face %s twice" % (path, cur))
            blocks[cur] = []
            order.append(cur)
        elif l.strip() and not l.startswith("//"):
            if cur is None:
                raise Refusal("%s: a row before the first // face line" % path)
            blocks[cur].append((float(l.split()[0]), l))
    if not order:
        raise Refusal("%s: no // face block" % path)
    t0 = [t for t, _ in blocks[order[0]]]
    for face in order:
        if len(blocks[face]) != nsteps + 1:
            raise Refusal("%s: face %s has %d rows, %d steps + 1 expected" % (path, face, len(blocks[face]), nsteps))
        if [t for t, _ in blocks[face]] != t0:
            raise Refusal("%s: face %s has another clock than face %s" % (path, face, order[0]))
    return blocks, order, nsteps


def is_stage_dump(path):
    """The dump is the stage-by-stage form: a "// stages S steps M" line in its head (False when there is no file)."""
    return os.path.exists(path) and any(l.startswith("// stages ") for l in open(path).read().split("\n")[:4])


def read_stage_dump(path):
    """The stage-by-stage form: {face: [row text]} in file order (per step the row k = 0, before FUSS's Begin, then
    the S stages'), the faces in file order, the steps M, the stages S and each step's dt (the same on every face and
    row; refused otherwise)."""
    lines = open(path).read().split("\n")
    m = next((re.match(r"// stages (\d+) steps (\d+)$", l) for l in lines[:4] if l.startswith("// stages ")), None)
    if not m:
        raise Refusal("%s: no '// stages S steps M' line in its head (not a stage-by-stage env-dump)" % path)
    S, M = int(m.group(1)), int(m.group(2))
    blocks, order, cur = {}, [], None
    for l in lines[4:]:
        if l.startswith("// face"):
            cur = face_of(l)
            if cur in blocks:
                raise Refusal("%s: face %s twice" % (path, cur))
            blocks[cur] = []
            order.append(cur)
        elif l.strip() and not l.startswith("//"):
            if cur is None:
                raise Refusal("%s: a row before the first // face line" % path)
            blocks[cur].append(l)
    if not order:
        raise Refusal("%s: no // face block" % path)
    R = S + 1                           # rows per step and face: k = 0 (before Begin), then the S stages
    want = ["%d %d" % (n, k) for n in range(1, M + 1) for k in range(R)]
    dts = [blocks[order[0]][n * R].split()[2] for n in range(M)] if len(blocks[order[0]]) == M * R else []
    for face in order:
        rows = blocks[face]
        if [" ".join(r.split()[:2]) for r in rows] != want:
            raise Refusal("%s: face %s does not hold the rows n k = 1..%d x 0..%d in order (k = 0: the values before "
                          "FUSS's Begin)" % (path, face, M, S))
        if any(rows[n * R + k].split()[2] != dts[n] for n in range(M) for k in range(R)):
            raise Refusal("%s: face %s has another dt than face %s" % (path, face, order[0]))
    return blocks, order, M, S, [float(d) for d in dts]


SELFTEST_REL = 1.0e-12          # the selftest's perturbation, relative: 10x the smallest that G1 measurably caught


def fmt17(x):
    """A double as the dump writes it: 17 significant digits, a three-digit exponent."""
    m, e = ("%.16E" % x).split("E")
    return "%sE%+04d" % (m, int(e))


def solid_deck(run, out, prefix, others, skip):
    """INPUT/ (the solid's files without the prefix, the files of no phase as they are) and MESH/ of the run in out."""
    os.makedirs(os.path.join(out, "INPUT"))
    os.makedirs(os.path.join(out, "OUTPUT"))
    for f in sorted(os.listdir(os.path.join(run, "INPUT"))):
        src = os.path.join(run, "INPUT", f)
        if f in skip or not os.path.isfile(src) or any(f.startswith(p) for p in others):
            continue
        shutil.copy2(src, os.path.join(out, "INPUT", f[len(prefix):] if f.startswith(prefix) else f))
    if os.path.isdir(os.path.join(run, "MESH")):
        shutil.copytree(os.path.join(run, "MESH"), os.path.join(out, "MESH"))


def bc_records(path):
    """The 307 records of a FUSS bc.txt: [(line index of the record, (b, i, j, k, f), T_inf, B' file)]."""
    lines = open(path).read().split("\n")
    recs = []
    for n, l in enumerate(lines):
        t = l.split()
        if len(t) == 6 and all(re.match(r"-?\d+$", v) for v in t) and t[5] == "307":
            d = lines[n + 1].replace(",", " ").split()
            if len(d) != 11:
                raise Refusal("%s: the 307 record at line %d is not 11 values" % (path, n + 2))
            recs.append((n, tuple(int(v) for v in t[:5]), d[9], d[10]))
    return lines, recs


def g1_deck(run, work, ini, prefix, others, dump_name, blocks, order, nsteps, selftest, name="g1", io=None):
    deck = os.path.join(work, name)
    solid_deck(run, deck, prefix, others, {ini_get(ini, "HYDRA-Ablation", "wall-file", ""), dump_name})
    lines = open(os.path.join(run, "OUTPUT", dump_name)).read().split("\n")
    note = ""
    if selftest:
        face = order[0]
        k = next(n for n, l in enumerate(lines) if l.startswith("// face") and face_of(l) == face) + 2
        row = blocks[face][1][1]
        if lines[k] != row:
            raise Refusal("selftest: the dump's first step row of face %s not found" % (face,))
        a, b = [m.span() for m in re.finditer(r"\S+", row)][2]
        new = fmt17(float(row[a:b]) * (1.0 + SELFTEST_REL))
        lines[k] = row[:a] + new + row[b:]
        note = "selftest: face %s, the first step's rhoeUeCH %s -> %s (%.0e relative)" % (face, row[a:b], new, SELFTEST_REL)
    open(os.path.join(deck, "INPUT", "env-dump.dat"), "w").write("\n".join(lines))
    keys = {"FUSS-Parameters": {"iter-threshold": str(nsteps), "time-threshold": "1.0e30"},
            "FUSS-Ablation": {"coupled-env-file": "env-dump.dat"}}
    keys.update(io or {})
    open(os.path.join(deck, "input.ini"), "w").write(fuss_ini(
        ini, "; %s: FUSS alone replays the env-dump of %s (replay.py)\n" % (name.upper(), run), keys))
    return deck, note


def g1s_deck(run, work, ini, prefix, others, dump_name, blocks, order, M, selftest):
    """G1 per stage: the solid deck without coupled-env-file, the dump beside its input.ini, iter-threshold = M."""
    deck = os.path.join(work, "g1s")
    solid_deck(run, deck, prefix, others, {ini_get(ini, "HYDRA-Ablation", "wall-file", ""), dump_name})
    lines = open(os.path.join(run, "OUTPUT", dump_name)).read().split("\n")
    note = ""
    if selftest:
        face = order[0]
        k = next(n for n, l in enumerate(lines) if l.startswith("// face") and face_of(l) == face) + 2
        row = blocks[face][1]           # after the row k = 0 (before Begin)
        if lines[k] != row or row.split()[:2] != ["1", "1"]:
            raise Refusal("selftest: the dump's first stage row of face %s not found" % (face,))
        a, b = [m.span() for m in re.finditer(r"\S+", row)][4]
        new = fmt17(float(row[a:b]) * (1.0 + SELFTEST_REL))
        lines[k] = row[:a] + new + row[b:]
        note = "selftest: face %s, the first step's first stage rhoeUeCH %s -> %s (%.0e relative)" % (
            face, row[a:b], new, SELFTEST_REL)
    open(os.path.join(deck, "env-dump.dat"), "w").write("\n".join(lines))
    keys = {"FUSS-Parameters": {"iter-threshold": str(M), "time-threshold": "1.0e30"}}
    for sec, lines_ in ini:
        if sec == "FUSS-Ablation" and any(ini_key(l) == "coupled-env-file" for l in lines_[1:]):
            raise Refusal("input.ini: [FUSS-Ablation] coupled-env-file is set (hydra-MF refuses it; FUSS would read "
                          "it)")
    open(os.path.join(deck, "input.ini"), "w").write(fuss_ini(
        ini, "; G1 per stage: FUSS's shared_step_check replays the stage-by-stage env-dump of %s (replay.py --stages)\n"
        % run, keys))
    return deck, note


def run_check(exe, deck, freeze, begin_stage):
    log = open(os.path.join(deck, "run.log"), "w")
    env = dict(os.environ, OMP_NUM_THREADS="1", KMP_STACKSIZE="100M", OMP_STACKSIZE="100M")
    args = [exe, "replay", "env-dump.dat"] + (["--freeze-stages"] if freeze else []) + (
        ["--begin-from-stage"] if begin_stage else [])
    return subprocess.Popen(["bash", "-c", 'ulimit -s unlimited; exec "$0" "$@"'] + args, cwd=deck, stdout=log,
                            stderr=subprocess.STDOUT, env=env)


def cs1_deck(run, work, ini, prefix, others, dump_name, blocks, order, sol_dtime):
    deck = os.path.join(work, "cs1")
    solid_deck(run, deck, prefix, others, {ini_get(ini, "HYDRA-Ablation", "wall-file", ""), dump_name})
    bc = os.path.join(deck, "INPUT", "bc.txt")
    lines, recs = bc_records(bc)
    if sorted(face for _, face, _, _ in recs) != sorted(order):
        raise Refusal("bc.txt's 307 faces are not the dump's faces")
    t_end = blocks[order[0]][-1][0]
    for n, face, tinf, bprime in recs:
        name = "env-b%d-i%d-j%d-k%d-f%d.dat" % face
        v = blocks[face][-1][1].split()
        row = "  ".join(v[1:5]) + "  1  0  " + tinf          # chem, hconv, T_edge: a 307 face's (Ablation_Update_Env)
        open(os.path.join(deck, "INPUT", name), "w").write(
            "// CS1: face %d %d %d %d %d held at the coupled run's last exchange values (its "
            "env-dump row at %s s)\n// t p_w rhoeUeCH0 h_r q_rad chem hconv T_edge\n %s  %s\n %s  %s\n"
            % (face + (v[0], fmt17(0.0), row, fmt17(t_end), row)))
        head = lines[n].rstrip()
        lines[n] = head[:-3] + "306"
        lines[n + 1] = "  0  %s  %s  %s" % (tinf, bprime, name)
    open(bc, "w").write("\n".join(lines))
    open(os.path.join(deck, "input.ini"), "w").write(fuss_ini(
        ini, "; CS1: the solid deck of %s, its 307 faces typed 306 at the coupled run's last "
             "exchange values, to its end time (replay.py)\n" % run,
        {"FUSS-Parameters": {"iter-threshold": "1000000000", "time-threshold": repr(t_end)},
         "FUSS-IO": {"sol-dtime": repr(sol_dtime), "sol-overwrite": "true"}}))
    return deck, t_end


def run_fuss(exe, deck):
    log = open(os.path.join(deck, "run.log"), "w")
    env = dict(os.environ, OMP_NUM_THREADS="1", KMP_STACKSIZE="100M", OMP_STACKSIZE="100M")
    return subprocess.Popen(["bash", "-c", 'ulimit -s unlimited; exec "$0"', exe], cwd=deck, stdout=log,
                            stderr=subprocess.STDOUT, env=env)


def fuss_failed(deck, rc):
    errs = [l.strip() for l in open(os.path.join(deck, "run.log"), errors="replace") if "[ERROR]" in l]
    return "; ".join((["rc %d" % rc] if rc else []) + errs[:2])


# ------------------------------------------------------------------------------------------------------------------
# G1: the comparison
# ------------------------------------------------------------------------------------------------------------------
def soltime(path):
    with open(path) as fh:
        for l in fh:
            m = re.search(r"SOLUTIONTIME\s*=\s*([^,\s]+)", l)
            if m:
                return m.group(1)
    return None


def family(f):
    m = re.match(r"(.*?)\d*\.tec$", f)
    return m.group(1) if m else None


# FUSS ends every field file with its restart counters, DATASETAUXDATA
# records. One counts hydra's coupling-step postprocess, which calls FUSS's own (TODO = 2: one more numbered solution,
# FUSS Wrap_Postprocess.f90 "elseif ( obj_sim_param%TODO == 2 )"): FUSS_OUTPUT_NUMBER. A standalone replay makes no
# such calls, so G1 compares every byte but that record (FUSS_LAST_OUTPUT_TIME differs only in hydra's
# coupling-step files, which G1 does not pair; in every pair of the n2stag
# gate run it is the file's own SOLUTIONTIME); CYCLE, FUSS_ITERATION, FUSS_GRID_LEVEL, FUSS_LAST_OUTPUT_TIME and
# FUSS_RES_REFERENCE are compared.
G1_COUNTERS_SKIPPED = (b"DATASETAUXDATA FUSS_OUTPUT_NUMBER ",)


def g1_bytes(path):
    return b"".join(l for l in open(path, "rb").read().splitlines(True) if not l.lstrip().startswith(G1_COUNTERS_SKIPPED))


def compare_tec(hyd, rep, prefix, coupling_ends):
    """Field and wall files: each standalone file against every hydra file of its family at its SOLUTIONTIME."""
    ok, out, extra = True, [], set()
    rfiles = sorted(f for f in os.listdir(rep) if f.endswith(".tec"))
    hfiles = sorted(f[len(prefix):] for f in os.listdir(hyd) if f.startswith(prefix) and f.endswith(".tec"))
    for fam in sorted(set(family(f) for f in rfiles + hfiles)):
        rt = {f: soltime(os.path.join(rep, f)) for f in rfiles if family(f) == fam}
        ht = {f: soltime(os.path.join(hyd, prefix + f)) for f in hfiles if family(f) == fam}
        pairs, differ, unmatched = 0, [], []
        for f, t in sorted(rt.items()):
            match = [h for h in sorted(ht) if ht[h] == t]
            if not match:
                unmatched.append(f)
            for h in match:
                pairs += 1
                if g1_bytes(os.path.join(rep, f)) != g1_bytes(os.path.join(hyd, prefix + h)):
                    differ.append("%s/%s%s" % (f, prefix, h))
        only = sorted(set(ht.values()) - set(rt.values()), key=float)
        stray = [t for t in only if float(t) not in coupling_ends]
        extra.update(float(t) for t in only)
        good = bool(rt) and not differ and not unmatched and not stray
        ok &= good
        out.append("G1 %s files: %d standalone, %d pairs at equal SOLUTIONTIME, %d differ%s%s; %d hydra-only time(s)%s"
                   "  %s" % (fam, len(rt), pairs, len(differ), (" (" + " ".join(differ[:4]) + ")") if differ else "",
                             ("; no hydra file at the time of " + " ".join(unmatched)) if unmatched else "",
                             len(only), (" " + " ".join(only) + (", each the end of a coupling step" if not stray else
                                         ", NOT the end of a coupling step: " + " ".join(stray))) if only else "",
                             "PASS" if good else "FAIL"))
    return ok, out, extra


def rows_of(path):
    text = open(path).read()
    return text.split("\n")[:-1] if text.endswith("\n") else text.split("\n")


def dedupe(rows):
    seen, out, twice = set(), [], 0
    for l in rows:
        if l in seen and not l.startswith("#"):
            twice += 1
            continue
        seen.add(l)
        out.append(l)
    return out, twice


def compare_text(hyd, rep, prefix, extra):
    ok, out = True, []
    for f in sorted(f for f in os.listdir(rep) if not f.endswith(".tec")):
        if not os.path.exists(os.path.join(hyd, prefix + f)):
            ok = False
            out.append("G1 %s: no %s%s in the coupled run  FAIL" % (f, prefix, f))
            continue
        r, h = rows_of(os.path.join(rep, f)), rows_of(os.path.join(hyd, prefix + f))
        if f in WHOLE:
            good = r == h
            what = "%d lines, the whole file %s" % (len(r), "identical" if good else "DIFFERS")
        else:
            r, rtwice = dedupe(r)
            h, twice = dedupe(h)
            aside = 0
            if f in AT_OUTPUTS and extra:
                col, keep = AT_OUTPUTS[f], []
                for l in h:
                    t = l.split()
                    if not l.startswith("#") and len(t) > col and float(t[col]) in extra:
                        aside += 1
                    else:
                        keep.append(l)
                h = keep
            good = h == r
            first = next((n for n, (a, b) in enumerate(zip(r, h)) if a != b), min(len(r), len(h)))
            nr = sum(1 for l in r if not l.startswith("#"))
            what = "%d rows (+%d header)%s; hydra's: %d written twice, %d at its extra output times; %s" % (
                nr, len(r) - nr, (" (%d written twice)" % rtwice) if rtwice else "", twice, aside,
                ("row by row identical" if good else "DIFFER from row %d" % (first + 1))
                + ("" if f in AT_OUTPUTS or f in EVERY_STEP else " (not a FUSS output this tool knows)"))
        ok &= good
        out.append("G1 %s: %s  %s" % (f, what, "PASS" if good else "FAIL"))
    return ok, out


def g1_compare(run, deck, prefix, dump_name, coupling_ends):
    hyd, rep = os.path.join(run, "OUTPUT"), os.path.join(deck, "OUTPUT")
    ok1, out1, extra = compare_tec(hyd, rep, prefix, coupling_ends)
    ok2, out2 = compare_text(hyd, rep, prefix, extra)
    known = set(os.listdir(rep))
    left = sorted(f for f in os.listdir(hyd) if f.startswith(prefix) and f != dump_name
                  and not f.endswith(".tec") and f[len(prefix):] not in known)
    out = out1 + out2 + ["G1 FUSS outputs of the coupled run without a standalone counterpart: %s  %s"
                         % (" ".join(left) if left else "none", "PASS" if not left else "FAIL")]
    return ok1 and ok2 and not left, out


# ------------------------------------------------------------------------------------------------------------------
# G5
# ------------------------------------------------------------------------------------------------------------------
def seb_series(path, face):
    head = open(path).readline().lstrip("#").split()
    c = {n: k for k, n in enumerate(head)}
    s = {}
    for l in open(path):
        t = l.split()
        if t and not l.startswith("#") and tuple(int(v) for v in t[1:6]) == face:
            s[float(t[c["time"]])] = (float(t[c["T_w"]]), float(t[c["mdot_pg"]]))
    return sorted((t,) + v for t, v in s.items())


def g5(run, deck, prefix, face, env_row):
    a = seb_series(os.path.join(run, "OUTPUT", prefix + "seb.txt"), face)
    b = seb_series(os.path.join(deck, "OUTPUT", "seb.txt"), face)
    t_end = a[-1][0] if a else 0.0
    out = ["G5 (reported; the band is set from the measured run): stagnation face %s, CS1's env "
           "p_w rhoeUeCH h_r q_rad = %s; the coupled run's %d seb rows against CS1's %d (%.6g..%.6g s, linear in t)"
           % (face, " ".join(env_row), len(a), len(b), b[0][0] if b else 0.0, b[-1][0] if b else 0.0),
           "   %-13s %-12s %-12s %-11s %-13s %-13s %-11s" % ("t [s]", "T_w coupled", "T_w CS1", "dT_w/T_w",
                                                            "mdot coupled", "mdot CS1", "dmdot/mdot")]
    worst = [0.0, 0.0, 0.0, 0.0]
    for t, tw, md in a:
        k = next((k for k in range(len(b) - 1) if b[k][0] <= t <= b[k + 1][0]), None)
        if k is None:
            out.append("   %-13.6e outside CS1's rows" % t)
            continue
        (t0, w0, m0), (t1, w1, m1) = b[k], b[k + 1]
        x = (t - t0) / (t1 - t0) if t1 > t0 else 1.0
        wc, mc = w0 + x * (w1 - w0), m0 + x * (m1 - m0)
        dw = (wc - tw) / tw
        dm = (mc - md) / md if md != 0.0 else None
        out.append("   %-13.6e %-12.4f %-12.4f %+-11.3e %-13.6e %-13.6e %s"
                   % (t, tw, wc, dw, md, mc, "%+-11.3e" % dm if dm is not None else "n/a (0)"))
        n = 0 if t < 0.5 * t_end else 2
        worst[n] = max(worst[n], abs(dw))
        worst[n + 1] = max(worst[n + 1], abs(dm) if dm is not None else 0.0)
    out.append("G5 worst |dT_w|/T_w %.3e, |dmdot|/mdot %.3e for t < %.4g s; %.3e, %.3e for t >= %.4g s  (reported)"
               % (worst[0], worst[1], 0.5 * t_end, worst[2], worst[3], 0.5 * t_end))
    return out


# ------------------------------------------------------------------------------------------------------------------
# --build-fuss
# ------------------------------------------------------------------------------------------------------------------
def git_head(path):
    try:
        h = subprocess.check_output(["git", "-C", path, "rev-parse", "--short", "HEAD"], stderr=subprocess.DEVNULL)
        d = subprocess.check_output(["git", "-C", path, "status", "--short", "--untracked-files=no"],
                                    stderr=subprocess.DEVNULL)
        return h.decode().strip() + ("-dirty" if d.strip() else "")
    except (OSError, subprocess.CalledProcessError):
        return "not a git checkout"


def compile_line(path):
    if not os.path.exists(path):
        return None
    lines = open(path).read().split("\n")
    get = lambda k: next((l.split("=", 1)[1] for l in lines if l.startswith(k + " =")), "")
    return re.sub(r"\s-J\S+", "", get("Fortran_FLAGS")).split() + ["|"] + get("Fortran_DEFINES").split()


def build_fuss(dest, build_dir):
    cache = os.path.join(build_dir, "CMakeCache.txt")
    if not os.path.exists(cache):
        raise Refusal("no %s: hydra's build tree gives the flags (--hydra-build)" % cache)
    c = {}
    for l in open(cache):
        m = re.match(r"([A-Za-z_][A-Za-z0-9_]*):[A-Z]+=(.*)$", l.rstrip("\n"))
        if m:
            c[m.group(1)] = m.group(2)
    keys = ["CMAKE_Fortran_COMPILER", "CMAKE_C_COMPILER", "CMAKE_CXX_COMPILER", "CMAKE_BUILD_TYPE", "CMAKE_Fortran_FLAGS",
            "CMAKE_Fortran_FLAGS_RELEASE", "CMAKE_Fortran_FLAGS_TESTING", "CMAKE_Fortran_FLAGS_DEBUG", "USE_OPENMP",
            "USE_MPI", "USE_TECIO"]
    miss = [k for k in keys if k not in c]
    if miss:
        raise Refusal("%s lacks %s" % (cache, " ".join(miss)))
    src = os.path.join(dest, "FUSS")
    if os.path.exists(src):
        raise Refusal("%s exists: give an empty DIR" % src)
    fuss, orion, finer, morph = (os.path.join(ROOT, "src", "lib", "FUSS"), os.path.join(ROOT, "lib", "ORION"),
                                 os.path.join(ROOT, "lib", "third_party", "FiNeR"),
                                 os.path.join(ROOT, "src", "lib", "MORPH"))
    # hydra takes the solvers by release range, or a local tree with -DFETCHCONTENT_SOURCE_DIR_<NAME>: the FUSS it
    # compiled is in its cache (FUSS_SOURCE_DIR; the option's FETCHCONTENT_SOURCE_DIR_FUSS), src/lib/FUSS only when the
    # cache names neither; MORPH likewise (MORPH_PATH, which hydra hands FUSS)
    fuss_key = next((k for k in ("FUSS_SOURCE_DIR", "FETCHCONTENT_SOURCE_DIR_FUSS") if c.get(k)), None)
    fuss = c[fuss_key] if fuss_key else fuss
    morph_key = "MORPH_PATH" if c.get("MORPH_PATH") else None
    morph = os.path.normpath(c["MORPH_PATH"]) if morph_key else morph
    finer = c.get("FiNeR_SOURCE_DIR") or finer
    # hydra takes ORION by release range (cmake/SemVerDeps.cmake, FetchContent): the checkout it compiled and the
    # directory it built it in are in its cache (ORION_SOURCE_DIR, ORION_BINARY_DIR); lib/ORION is that checkout only
    # when no -DFETCHCONTENT_SOURCE_DIR_ORION was given.
    orion = c.get("ORION_SOURCE_DIR", orion)
    orion_bin = os.path.relpath(c["ORION_BINARY_DIR"], build_dir) if "ORION_BINARY_DIR" in c \
        else os.path.join("lib", "ORION")
    # MORPH: hydra's submodule, which hydra hands FUSS through MORPH_PATH (FUSS's own lib/MORPH is not checked out)
    has_morph = os.path.exists(os.path.join(morph, "CMakeLists.txt"))
    print("build-fuss: FUSS %s (%s; %s), ORION %s (%s), FiNeR %s%s; flags of %s"
          % (fuss, git_head(fuss), "the cache's " + fuss_key if fuss_key else "the checkout's: the cache names no FUSS",
             orion, git_head(orion), git_head(finer),
             ", MORPH %s (%s; %s)" % (morph, git_head(morph),
                                      "the cache's MORPH_PATH" if morph_key else "the checkout's") if has_morph else "",
             cache))
    shutil.copytree(fuss, src, ignore=shutil.ignore_patterns(".git", "build*", "bin", "__pycache__"))
    libs = [("ORION", orion), (os.path.join("third_party", "FiNeR"), finer)] + ([("MORPH", morph)] if has_morph else [])
    for sub, lib in libs:
        d = os.path.join(src, "lib", sub)
        if os.path.isdir(d):
            shutil.rmtree(d)                       # FUSS's own submodule directory, in the copy
        shutil.copytree(lib, d, ignore=shutil.ignore_patterns(".git"))
    bdir = os.path.join(src, "build-nolto")
    # FUSS from v1.0.0 on reads neither ORION_PATH nor FINER_PATH: ORION and FiNeR are
    # FetchContent sources (cmake/AddLibraries.cmake). These copies carry no .git, so the ORION copy is "of no release"
    # and FUSS_PIN_CHECK's default FATAL_ERROR would stop the configure: it is hydra's own ORION (its compile line is
    # compared below), hence WARNING. A FUSS that reads only the first two warns about the rest (CMake).
    cmd = ["cmake", "-S", src, "-B", bdir, "-DORION_PATH=%s/" % os.path.join(src, "lib", "ORION"),
           "-DFINER_PATH=%s/" % os.path.join(src, "lib", "third_party", "FiNeR"), "-DFUSS_EXE_SUFFIX=-nolto",
           "-DFETCHCONTENT_SOURCE_DIR_ORION=%s" % os.path.join(src, "lib", "ORION"),
           "-DFETCHCONTENT_SOURCE_DIR_FINER=%s" % os.path.join(src, "lib", "third_party", "FiNeR"),
           "-DFUSS_PIN_CHECK=WARNING"] \
        + (["-DMORPH_PATH=%s/" % os.path.join(src, "lib", "MORPH")] if has_morph else []) \
        + ["-D%s=%s" % (k, c[k]) for k in keys]
    log = os.path.join(dest, "build-fuss.log")
    with open(log, "w") as fh:
        fh.write(" ".join("'%s'" % a for a in cmd) + "\n")
        fh.flush()
        if subprocess.call(cmd, stdout=fh, stderr=subprocess.STDOUT) != 0:
            raise Refusal("cmake configure failed: %s" % log)
        jobs = os.environ.get("REPLAY_BUILD_J", "8")
        if subprocess.call(["cmake", "--build", bdir, "-j", jobs], stdout=fh, stderr=subprocess.STDOUT) != 0:
            raise Refusal("cmake build failed: %s" % log)
    exe = os.path.join(src, "bin", "FUSS-nolto")
    ok = os.path.exists(exe)
    deps = "lib/third_party/FiNeR/src/third_party/%s/src/lib"         # hydra's tree: FiNeR adds them
    # where FUSS's own configure built each library: <project>_BINARY_DIR in its cache (before upstream v1.0.0:
    # lib/ORION, lib/third_party/FiNeR[/src/third_party/<dep>]; from v1.0.0 on FetchContent's _deps/*-build)
    mc = {}
    for l in open(os.path.join(bdir, "CMakeCache.txt")):
        m = re.match(r"([A-Za-z_][A-Za-z0-9_]*):[A-Z]+=(.*)$", l.rstrip("\n"))
        if m:
            mc[m.group(1)] = m.group(2)
    mine = lambda name, sub, old: os.path.join(os.path.relpath(mc[name + "_BINARY_DIR"], bdir), sub) \
        if name + "_BINARY_DIR" in mc else old
    pairs = [("FUSSL", "src/lib", "src/lib/FUSS/src/lib"),
             ("ORION", mine("ORION", "src/fortran/lib", "lib/ORION/src/fortran/lib"),
              os.path.join(orion_bin, "src", "fortran", "lib")),
             ("FiNeR", mine("FiNeR", "src/lib", "lib/third_party/FiNeR/src/lib"), "lib/third_party/FiNeR/src/lib")]
    pairs += [(t, mine(t, "src/lib", deps % t), deps % t) for t in ("PENF", "FACE", "FLAP", "BeFoR64", "StringiFor")]
    if has_morph:
        pairs.append(("MORPHL", "lib/MORPH/src/lib", "src/lib/FUSS/lib/MORPH/src/lib"))
    for t, mine, hyd in pairs:
        a = compile_line(os.path.join(bdir, mine, "CMakeFiles", t + ".dir", "flags.make"))
        b = compile_line(os.path.join(build_dir, hyd, "CMakeFiles", t + ".dir", "flags.make"))
        good = a is not None and a == b
        ok &= good
        print("build-fuss: %-10s compile line %s hydra's  %s%s" % (t, "equals" if good else "DIFFERS from",
              "PASS" if good else "FAIL", "" if good else "\n   mine:    %s\n   hydra's: %s"
              % (" ".join(a or ["none"]), " ".join(b or ["none"]))))
    print("build-fuss: %s%s  %s" % (exe, " (md5 %s)" % md5(exe) if os.path.exists(exe) else " missing",
                                    "PASS" if ok else "FAIL"))
    # FUSS's test program of the same build (FUSS builds its tests when it is the top project): --stages's --check
    chk = next((p for p in (os.path.join(src, "bin", "shared_step_check"),
                            os.path.join(bdir, "test", "shared_step_check"),
                            os.path.join(bdir, "bin", "shared_step_check")) if os.access(p, os.X_OK)), None)
    if chk:
        usage = subprocess.run([chk, "usage"], cwd=dest, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT).stdout.decode("utf-8", "replace")
        print("build-fuss: %s (md5 %s), %s" % (chk, md5(chk), "with the replay mode (--stages --check)"
                                               if "replay DUMP" in usage else
                                               "WITHOUT the replay mode: --stages cannot use it"))
    else:
        print("build-fuss: no shared_step_check in %s or %s (--stages needs it)" % (os.path.join(src, "bin"), bdir))
    return 0 if ok else 1


# ------------------------------------------------------------------------------------------------------------------
# G1 per stage (--stages)
# ------------------------------------------------------------------------------------------------------------------
def replay_stages(run, exe, work, freeze, begin_stage):
    selftest = os.environ.get("FUSS_GATE_SELFTEST", "0") == "1"
    if not os.access(exe, os.X_OK):
        raise Refusal("no shared_step_check executable %s" % exe)
    ini = ini_blocks(open(os.path.join(run, "input.ini")).read())
    dump_name = ini_get(ini, "HYDRA-Ablation", "env-dump", "none")
    if dump_name == "none":
        raise Refusal("%s/input.ini sets no [HYDRA-Ablation] env-dump" % run)
    if ini_get(ini, "FUSS-Parameters", "newrun", "true").lower() != "true":
        raise Refusal("a restart ([FUSS-Parameters] newrun = false): the replay starts FUSS from its initial field")
    path = os.path.join(run, "OUTPUT", dump_name)
    if not is_stage_dump(path):
        raise Refusal("--stages: %s is not the stage-by-stage form (no '// stages' line in its head)" % dump_name)
    prefix, others = solid_prefix(run)
    blocks, order, M, S, dts = read_stage_dump(path)
    t_rows, t = [0.0], 0.0              # FUSS's clock from a new run's 0: each Shared_Step_End sets t0 + dt
    for dt in dts:
        t = t + dt
        t_rows.append(t)
    coupling_ends = set(t_rows[1:])     # one FUSS step per coupling step on the stage path
    work = os.path.abspath(work or os.path.join(run, "replay"))
    if os.path.exists(os.path.join(work, "g1s")):
        shutil.rmtree(os.path.join(work, "g1s"))
    os.makedirs(work, exist_ok=True)
    print("replay.py --stages: %s: %d coupled faces, %d steps of %d stages, FUSS clock 0..%.17g s" %
          (run, len(order), M, S, t_rows[-1]))
    print("replay.py --stages: %s (md5 %s) replay env-dump.dat%s%s, 1 thread; deck %s" %
          (exe, md5(exe), " --freeze-stages" if freeze else "", " --begin-from-stage" if begin_stage else "",
           os.path.join(work, "g1s")))
    deck, note = g1s_deck(run, work, ini, prefix, others, dump_name, blocks, order, M, selftest)
    if note:
        print(note)
    rc = run_check(exe, deck, freeze, begin_stage).wait()
    bad = fuss_failed(deck, rc)
    done = any("shared_step_check: replay done" in l for l in open(os.path.join(deck, "run.log"), errors="replace"))
    fin = os.path.join(deck, "OUTPUT", "field.tec")
    t_fin = float(soltime(fin)) if os.path.exists(fin) else None
    good = not bad and done and t_fin == t_rows[-1]
    print("G1 per stage, run: %s%s; its last field at t = %r s, the FUSS clock after the dump's last step %r s  %s"
          % (bad or "rc 0, no [ERROR]", "" if done else ", no 'replay done' line", t_fin, t_rows[-1],
             "PASS" if good else "FAIL"))
    ok = good
    if not bad and t_fin is not None:          # a run that ended: every difference is listed
        g, lines = g1_compare(run, deck, prefix, dump_name, coupling_ends)
        ok &= g
        for l in lines:
            print(l)
    if freeze:
        print("(--freeze-stages: every stage given the values of the step's first, so G1 must FAIL)")
    if begin_stage:
        print("(--begin-from-stage: Begin given the values of the step's first stage, so G1 must FAIL on a new type-2 "
              "run whose first stage was evaluated again)")
    if selftest:
        print("(FUSS_GATE_SELFTEST=1: one value of the dump 1e-12 relative off, so G1 must FAIL)")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


# ------------------------------------------------------------------------------------------------------------------
def main(argv):
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    opts, args, flags, i = {}, [], set(), 0
    while i < len(argv):
        a = argv[i]
        if a in ("--stages", "--freeze-stages", "--begin-from-stage"):
            flags.add(a)
            i += 1
        elif a in ("--fuss", "--work", "--only", "--cs1-sol-dtime", "--build-fuss", "--hydra-build", "--check"):
            if i + 1 >= len(argv):
                raise Refusal("%s needs a value" % a)
            opts[a] = argv[i + 1]
            i += 2
        elif a.startswith("--"):
            raise Refusal("unknown option %s" % a)
        else:
            args.append(a)
            i += 1
    if "--build-fuss" in opts:
        dest = os.path.abspath(opts["--build-fuss"])
        os.makedirs(dest, exist_ok=True)
        return build_fuss(dest, os.path.abspath(opts.get("--hydra-build", os.path.join(ROOT, "build", "MF"))))
    if "--stages" in flags:
        if len(args) != 1 or "--check" not in opts or set(opts) - {"--check", "--work"}:
            raise Refusal("usage: replay.py RUN_DIR --stages --check SHARED_STEP_CHECK [--work DIR] [--freeze-stages] "
                          "[--begin-from-stage]")
        return replay_stages(os.path.abspath(args[0]), os.path.abspath(opts["--check"]), opts.get("--work"),
                             "--freeze-stages" in flags, "--begin-from-stage" in flags)
    if flags or "--check" in opts:
        raise Refusal("--check, --freeze-stages and --begin-from-stage go with --stages")
    if len(args) != 1 or "--fuss" not in opts or opts.get("--only", "g1") not in ("g1", "cs1", "dense"):
        raise Refusal("usage: replay.py RUN_DIR --fuss FUSS [--work DIR] [--only g1|cs1|dense] [--cs1-sol-dtime DT]")
    run, exe, only = os.path.abspath(args[0]), os.path.abspath(opts["--fuss"]), opts.get("--only")
    selftest = os.environ.get("FUSS_GATE_SELFTEST", "0") == "1"
    if not os.access(exe, os.X_OK):
        raise Refusal("no FUSS executable %s" % exe)
    ini = ini_blocks(open(os.path.join(run, "input.ini")).read())
    dump_name = ini_get(ini, "HYDRA-Ablation", "env-dump", "none")
    if dump_name == "none":
        raise Refusal("%s/input.ini sets no [HYDRA-Ablation] env-dump" % run)
    if is_stage_dump(os.path.join(run, "OUTPUT", dump_name)):
        raise Refusal("a stage-by-stage env-dump (hydra-MF's stage path): replay it with --stages --check "
                      "SHARED_STEP_CHECK")
    if ini_get(ini, "HYDRA-Parameters", "time-accurate", "false").lower() != "false":
        raise Refusal("a time-accurate coupled run without the stage-by-stage dump ('// stages' line): hydra imposed "
                      "its shared step, a standalone FUSS takes its own")
    if ini_get(ini, "FUSS-Parameters", "newrun", "true").lower() != "true":
        raise Refusal("a restart ([FUSS-Parameters] newrun = false): the replay starts FUSS from its initial field")
    prefix, others = solid_prefix(run)
    blocks, order, nsteps = read_dump(os.path.join(run, "OUTPUT", dump_name))
    kf = int(ini_get(ini, "HYDRA-Parameters", "FUSS-iter", "1"))
    t_rows = [t for t, _ in blocks[order[0]]]
    coupling_ends = set(t_rows[c] for c in range(kf, nsteps + 1, kf))
    t_end = t_rows[-1]
    sol = float(opts.get("--cs1-sol-dtime", t_end / 1000.0))
    work = os.path.abspath(opts.get("--work", os.path.join(run, "replay")))
    todo = [d for d in ("g1", "cs1") if only in (None, d) and not (selftest and d == "cs1")] \
        + (["dense"] if only == "dense" else [])
    for d in todo:
        if os.path.exists(os.path.join(work, d)):
            shutil.rmtree(os.path.join(work, d))
    os.makedirs(work, exist_ok=True)
    print("replay.py: %s: %d coupled faces, %d FUSS steps (%d per coupling), FUSS clock %.17g..%.17g s" %
          (run, len(order), nsteps, kf, t_rows[0], t_end))
    print("replay.py: FUSS %s (md5 %s), 1 thread per run; decks in %s" % (exe, md5(exe), work))
    procs = {}
    if "g1" in todo:
        d1, note = g1_deck(run, work, ini, prefix, others, dump_name, blocks, order, nsteps, selftest)
        if note:
            print(note)
        procs["g1"] = (d1, run_fuss(exe, d1))
    if "cs1" in todo:
        d2, _ = cs1_deck(run, work, ini, prefix, others, dump_name, blocks, order, sol)
        procs["cs1"] = (d2, run_fuss(exe, d2))
    if "dense" in todo:
        d3, note = g1_deck(run, work, ini, prefix, others, dump_name, blocks, order, nsteps, selftest, "dense",
                           {"FUSS-IO": {"sol-diter": "1", "sol-overwrite": "true"}})
        if note:
            print(note)
        procs["dense"] = (d3, run_fuss(exe, d3))
    rc = {k: p.wait() for k, (d, p) in procs.items()}
    ok = True
    if "g1" in procs:
        d1 = procs["g1"][0]
        bad = fuss_failed(d1, rc["g1"])
        fin = os.path.join(d1, "OUTPUT", "field.tec")
        t_fin = float(soltime(fin)) if os.path.exists(fin) else None
        good = not bad and t_fin == t_end
        ok &= good
        print("G1 run: %s; its last field at t = %r s, the dump's last row at %r s  %s"
              % (bad or "rc 0, no [ERROR]", t_fin, t_end, "PASS" if good else "FAIL"))
        if not bad and t_fin is not None:          # a run that ended: every difference is listed
            g, lines = g1_compare(run, d1, prefix, dump_name, coupling_ends)
            ok &= g
            for l in lines:
                print(l)
    if "cs1" in procs:
        d2 = procs["cs1"][0]
        bad = fuss_failed(d2, rc["cs1"])
        fin = os.path.join(d2, "OUTPUT", "field.tec")
        t_fin = float(soltime(fin)) if os.path.exists(fin) else None
        good = not bad and t_fin is not None and t_fin >= t_end
        ok &= good
        print("CS1 run: %s; to t = %r s (the coupled run's end %r s), its solution every %.6g s  %s"
              % (bad or "rc 0, no [ERROR]", t_fin, t_end, sol, "PASS" if good else "FAIL"))
        if good:
            face = min(order, key=lambda f: f[1])
            for l in g5(run, d2, prefix, face, blocks[face][-1][1].split()[1:5]):
                print(l)
    if "dense" in procs:
        d3 = procs["dense"][0]
        bad = fuss_failed(d3, rc["dense"])
        fin = os.path.join(d3, "OUTPUT", "field.tec")
        t_fin = float(soltime(fin)) if os.path.exists(fin) else None
        good = not bad and t_fin == t_end
        ok &= good
        print("DENSE run: %s; its last field at t = %r s, the dump's last row at %r s  %s"
              % (bad or "rc 0, no [ERROR]", t_fin, t_end, "PASS" if good else "FAIL"))
        seb = os.path.join(d3, "OUTPUT", "seb.txt")
        if good:
            dense = set(l for l in rows_of(seb) if not l.startswith("#"))
            hyd, twice = dedupe([l for l in rows_of(os.path.join(run, "OUTPUT", prefix + "seb.txt"))
                                 if not l.startswith("#")])
            missing = [l for l in hyd if l not in dense]
            good = len(hyd) > 0 and not missing
            ok &= good
            print("DENSE seb.txt: %d rows (a row per face and FUSS step); the coupled run's %d rows (%d written twice "
                  "dropped): %d not among them  %s"
                  % (len(dense), len(hyd), twice, len(missing), "PASS" if good else "FAIL"))
        print("DENSE: %s (python3 g2l1.py %s --dense %s)" % (seb, run, d3))
    if selftest:
        print("(FUSS_GATE_SELFTEST=1: one value of the dump 1e-12 relative off, so %s must FAIL)"
              % ("the dense run's check" if "dense" in procs else "G1"))
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv[1:]))
    except Refusal as exc:
        print("[replay.py] refused: %s" % exc)
        sys.exit(2)
