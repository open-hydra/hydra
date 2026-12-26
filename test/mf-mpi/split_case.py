#!/usr/bin/env python3
"""
Split the blocks of a hydra-MF case (one MOSE gas block, one FUSS solid block) into
equal blocks, for the 1- vs N-rank comparisons under MPI.

    usage: split_case.py <case_dir> <out_dir> --fuss NBIxNBJ --mose NBIxNBJ
                         [--mose-ranks R1,R2,...]

WHY
---
The coupled cases of hydra-MF (test/MF/flatplate-Tw, test/coupled-307) hold one block per
solver, so under N ranks one rank holds all the FUSS work and one all the MOSE work.
This tool writes a multi-block twin: the same mesh, the same initial fields and the same
boundary conditions, each solver's block cut into blocks joined by 101 connections, and
every coupled record (103, 307) re-pointed at its partner's new block and cell. Given
--mose-ranks, MOSE's blocks go to the ranks named (a decomposition map, [MOSE-IO]
decomposition-map), so that the coupled partners can be put on other ranks than the
FUSS blocks: FUSS gives its blocks to the ranks in block order (FUSS_Mod_MPI
partition_blocks: b1 -> rank 0, b2 -> rank 1, ...), and nothing moves them.

WHAT IT WRITES
--------------
Each block is cut at cell boundaries into nbi blocks along i and nbj along j, equal shares
(refused when the cells do not divide evenly); K is not cut. Blocks are numbered per
solver row-major, b = 1 + bi + nbi*bj, as each solver numbers its own blocks in its
bc.txt; the zone titles of the ic.tec files and the mesh carry the global number (the
source's order of the solvers, each solver's blocks consecutive).

  INPUT/<p>-ic.tec   one zone per block, for each solver. The VARIABLES line is copied;
                     each zone header is the source's with only the title's number and
                     I/J/K changed. Nodal values, then the cell-centred ones, one value
                     per line: the source's own STRINGS, re-arranged, never re-formatted,
                     so every value is bit-identical to the unsplit case's.
  MESH/mesh.tec      the same way (the solvers do not read it; it is kept consistent).
  INPUT/<p>-bc.txt   block-major, faces 1..6 in order, each (block, face) contiguous (the
                     solvers walk the records by the counts n_bf(b,f)). Within a face the
                     records follow the order of the SOURCE face, restricted to the block.
                       outer face: the source record's type and parameter line, re-indexed;
                                   a 103 or 307 record's partner (bs is js ks, the first
                                   four values of its parameter line) re-mapped through the
                                   OTHER solver's split, a 101's through its own; the rest
                                   of the line copied verbatim;
                       cut face:   type 101, parameter line "bs is js ks fs 1 0 0 1" (the
                                   neighbour block's adjacent cell and face, identity
                                   orientation, as FUSS's test/tools/split_blocks.py).
  INPUT/<wall files> the rows of [HYDRA-Ablation] wall-file and wall-pressure-file
                     ("b i j k f ..."), re-indexed through FUSS's split, the rest of each
                     row and the comment lines copied verbatim.
  INPUT/<m>-map.txt  with --mose-ranks: MOSE's decomposition map (the format of ATLAS's
                     MDB, "new parent i0 i1 j0 j1 k0 k1 ni nj nk cells rank", which MOSE_Mod_MPI
                     read_decomposition_map reads), and input.ini gets [MOSE-IO]
                     decomposition-map = map.txt.
  input.ini          copied (with the key above); every other INPUT/ file copied.

WHAT IT REFUSES
---------------
More than one block per solver in the source; a bc.txt that does not cover every boundary
cell of its block exactly once, face by face in order 1..6; records with donor lists (102,
104); multigrid (bc files per level), probes and a decomposition map already in the
source; ic.tec zones that are not DATAPACKING=BLOCK.

Python 3.6, standard library only.
"""

import argparse
import os
import re
import shutil
import sys

# Records with one parameter line after the header, by solver (the count passes of
# FUSS's and MOSE's IO_BC Read_BCfile); 102 and 104 carry donor lists and are refused;
# every other type has none.
ONE_LINE = {
    "FUSS": {101, 103, 301, 302, 303, 304, 305, 306, 307},
    "MOSE": {101, 103, 201, 301, 302, 401, 402, 403, 404, 405, 406, 407, 408, 410, 420,
             501, 502, 503, 504, 505, 506},
}
REMAP_OTHER = {103, 307}      # the partner is in the other solver
REMAP_SAME = {101}            # the partner is in the same solver
OPPOSITE = {1: 2, 2: 1, 3: 4, 4: 3, 5: 6, 6: 5}


def die(msg):
    sys.stderr.write("split_case.py: " + msg + "\n")
    sys.exit(1)


def parse_split(text, what):
    m = re.fullmatch(r"(\d+)x(\d+)", text)
    if not m:
        die("%s: give NBIxNBJ (e.g. 2x1), not %r" % (what, text))
    nbi, nbj = int(m.group(1)), int(m.group(2))
    if nbi < 1 or nbj < 1:
        die("%s: the counts must be >= 1" % what)
    return nbi, nbj


# --- Tecplot ASCII, BLOCK packing ------------------------------------------------------

def read_tec(path):
    """VARIABLES line, zone headers and the value strings of each zone."""
    text = open(path).read().split("\n")
    if not text[0].lstrip().upper().startswith("VARIABLES"):
        die("%s: line 1 is not a VARIABLES line" % path)
    variables = text[0]
    zones = []
    cur = None
    for line in text[1:]:
        s = line.strip()
        if not s:
            continue
        if s.upper().startswith("ZONE"):
            cur = {"header": line, "values": []}
            zones.append(cur)
            continue
        if cur is None:
            die("%s: values before the first ZONE line" % path)
        tok = s.split()
        # One value per line: the line itself, its leading blank or sign included, so the
        # file is re-arranged, never re-written; several per line: the values, one per line
        cur["values"].extend([line] if len(tok) == 1 else [" " + t for t in tok])
    for z in zones:
        h = z["header"]
        if "DATAPACKING=BLOCK" not in h.replace(" ", "").upper():
            die("%s: a zone is not DATAPACKING=BLOCK: %s" % (path, h.strip()))
        dims = []
        for key in ("I", "J", "K"):
            m = re.search(r"\b%s\s*=\s*(\d+)" % key, h)
            if not m:
                die("%s: no %s= in a zone header: %s" % (path, key, h.strip()))
            dims.append(int(m.group(1)))
        z["dims"] = dims
        loc = {}
        m = re.search(r"VARLOCATION\s*=\s*\((.*?)\)", h)
        if m:
            for a, b, kind in re.findall(r"\[(\d+)(?:-(\d+))?\]\s*=\s*(NODAL|CELLCENTERED)", m.group(1)):
                for v in range(int(a), int(b or a) + 1):
                    loc[v] = kind
        nvar = max(loc) if loc else 3
        z["loc"] = [loc.get(v, "NODAL") for v in range(1, nvar + 1)]
        ni, nj, nk = dims
        nn = ni * nj * nk
        nc = (ni - 1) * (nj - 1) * max(nk - 1, 1)
        need = sum(nn if k == "NODAL" else nc for k in z["loc"])
        if len(z["values"]) != need:
            die("%s: a zone holds %d values, its header says %d" % (path, len(z["values"]), need))
        m = re.search(r"\bT\s*=\s*\"?B(\d+)-", h)
        z["global"] = int(m.group(1)) if m else None
    return variables, zones


def zone_title_number(header, new_number, mesh):
    """The header with the number of its title replaced (B<g>-.. or Block<g>)."""
    if mesh:
        out, n = re.subn(r"(\bT\s*=\s*\"?Block)(\d+)", lambda m: m.group(1) + str(new_number), header, count=1)
    else:
        out, n = re.subn(r"(\bT\s*=\s*\"?B)(\d+)(-)", lambda m: m.group(1) + str(new_number) + m.group(3), header, count=1)
    if n != 1:
        die("no block number in the zone title of: %s" % header.strip())
    return out


def zone_dims(header, ni, nj, nk):
    for key, val in (("I", ni), ("J", nj), ("K", nk)):
        header = re.sub(r"(\b%s\s*=\s*)\d+" % key, lambda m: m.group(1) + str(val), header, count=1)
    return header


def split_zone(z, sp):
    """The value strings of each new block of zone z, split as sp says (cells)."""
    ni, nj, nk = z["dims"]
    ci, cj, ck = ni - 1, nj - 1, max(nk - 1, 1)
    nn = ni * nj * nk
    nc = ci * cj * ck
    offs = []
    o = 0
    for kind in z["loc"]:
        offs.append((o, kind))
        o += nn if kind == "NODAL" else nc
    vals = z["values"]
    out = []
    for blk in sp.blocks():
        i0, i1, j0, j1 = blk["cells"]
        piece = []
        for o, kind in offs:
            if kind == "NODAL":
                for k in range(nk):
                    for j in range(j0 - 1, j1 + 1):
                        base = o + k * ni * nj + j * ni
                        piece.extend(vals[base + i0 - 1: base + i1 + 1])
            else:
                for k in range(ck):
                    for j in range(j0 - 1, j1):
                        base = o + k * ci * cj + j * ci
                        piece.extend(vals[base + i0 - 1: base + i1])
        out.append((blk, piece))
    return out


# --- the split of one solver's block ---------------------------------------------------

class Split:
    def __init__(self, ni, nj, nk, nbi, nbj, solver):
        if ni % nbi or nj % nbj:
            die("%s: %d x %d cells do not divide into %d x %d blocks" % (solver, ni, nj, nbi, nbj))
        self.ni, self.nj, self.nk = ni, nj, nk
        self.nbi, self.nbj = nbi, nbj
        self.si, self.sj = ni // nbi, nj // nbj
        self.solver = solver

    def nblocks(self):
        return self.nbi * self.nbj

    def blocks(self):
        for bj in range(self.nbj):
            for bi in range(self.nbi):
                yield {"b": 1 + bi + self.nbi * bj, "bi": bi, "bj": bj,
                       "cells": (bi * self.si + 1, (bi + 1) * self.si, bj * self.sj + 1, (bj + 1) * self.sj)}

    def cell(self, b, i, j, k):
        """(new block, i, j, k) of the source cell (b, i, j, k)."""
        if b != 1 or not (1 <= i <= self.ni and 1 <= j <= self.nj and 1 <= k <= self.nk):
            die("%s: cell (%d %d %d %d) is not in the source block" % (self.solver, b, i, j, k))
        bi, bj = (i - 1) // self.si, (j - 1) // self.sj
        return 1 + bi + self.nbi * bj, i - bi * self.si, j - bj * self.sj, k


# --- bc.txt ------------------------------------------------------------------------------

INT9 = re.compile(r"^\s*((?:-?\d+\s+){8}-?\d+)(.*)$")


def read_bc(path, solver):
    lines = open(path).read().split("\n")
    recs = []
    n = 0
    while n < len(lines):
        line = lines[n]
        if not line.strip():
            n += 1
            continue
        tok = line.split()
        try:
            hdr = [int(t) for t in tok]
        except ValueError:
            die("%s line %d: not a record header: %s" % (path, n + 1, line))
        if len(hdr) != 6:
            die("%s line %d: not a record header (b i j k f type): %s" % (path, n + 1, line))
        typ = hdr[5]
        if typ in (102, 104):
            die("%s line %d: type %d carries a donor list, not split" % (path, n + 1, typ))
        npar = 1 if typ in ONE_LINE[solver] else 0
        params = lines[n + 1: n + 1 + npar]
        if len(params) != npar:
            die("%s: the last record has no parameter line" % path)
        recs.append({"b": hdr[0], "i": hdr[1], "j": hdr[2], "k": hdr[3], "f": hdr[4], "type": typ,
                     "params": params})
        n += 1 + npar
    return recs


def check_cover(recs, ni, nj, nk, path):
    """Every boundary cell exactly once, face by face in order 1..6."""
    want = {1: nj * nk, 2: nj * nk, 3: ni * nk, 4: ni * nk, 5: ni * nj, 6: ni * nj}
    seen = {}
    order = []
    for r in recs:
        if r["b"] != 1:
            die("%s: a record of block %d (the source must hold one block)" % (path, r["b"]))
        f = r["f"]
        if not order or order[-1] != f:
            order.append(f)
        key = (r["i"], r["j"], r["k"], f)
        if key in seen:
            die("%s: two records for cell (%d %d %d) face %d" % ((path,) + key))
        seen[key] = r
        fixed = {1: r["i"] == 1, 2: r["i"] == ni, 3: r["j"] == 1, 4: r["j"] == nj, 5: r["k"] == 1, 6: r["k"] == nk}[f]
        if not fixed:
            die("%s: cell (%d %d %d) is not on face %d" % ((path,) + key))
    if order != [1, 2, 3, 4, 5, 6]:
        die("%s: the faces are not in order 1..6, each contiguous: %s" % (path, order))
    for f in range(1, 7):
        got = sum(1 for k in seen if k[3] == f)
        if got != want[f]:
            die("%s: face %d has %d records, it has %d cells" % (path, f, got, want[f]))


def fmt_hdr(b, i, j, k, f, typ):
    return "%8d%8d%8d%8d%8d%8d" % (b, i, j, k, f, typ)


def remap_params(line, sp, path):
    m = INT9.match(line)
    if not m:
        die("%s: a connectivity line does not start with 9 integers: %s" % (path, line))
    v = [int(t) for t in m.group(1).split()]
    nb, ni_, nj_, nk_ = sp.cell(v[0], v[1], v[2], v[3])
    v[0:4] = [nb, ni_, nj_, nk_]
    return "".join("%8d" % x for x in v) + m.group(2)


def split_bc(recs, sp, sp_other, path):
    out = []
    by_face = {f: [r for r in recs if r["f"] == f] for f in range(1, 7)}
    for blk in sp.blocks():
        b, bi, bj = blk["b"], blk["bi"], blk["bj"]
        i0, i1, j0, j1 = blk["cells"]
        for f in range(1, 7):
            outer = {1: bi == 0, 2: bi == sp.nbi - 1, 3: bj == 0, 4: bj == sp.nbj - 1, 5: True, 6: True}[f]
            if outer:
                for r in by_face[f]:
                    if not (i0 <= r["i"] <= i1 and j0 <= r["j"] <= j1):
                        continue
                    _, li, lj, lk = sp.cell(1, r["i"], r["j"], r["k"])
                    out.append(fmt_hdr(b, li, lj, lk, f, r["type"]))
                    for p in r["params"]:
                        if r["type"] in REMAP_OTHER:
                            p = remap_params(p, sp_other, path)
                        elif r["type"] in REMAP_SAME:
                            p = remap_params(p, sp, path)
                        out.append(p)
                continue
            # a cut: 101 to the neighbour's adjacent cell, its opposite face
            if f in (1, 2):
                nbr = b - 1 if f == 1 else b + 1
                cells = [(i0 if f == 1 else i1, j, k) for k in range(1, sp.nk + 1) for j in range(j0, j1 + 1)]
                adj = lambda i, j, k: (i - 1 if f == 1 else i + 1, j, k)
            else:
                nbr = b - sp.nbi if f == 3 else b + sp.nbi
                cells = [(i, j0 if f == 3 else j1, k) for k in range(1, sp.nk + 1) for i in range(i0, i1 + 1)]
                adj = lambda i, j, k: (i, j - 1 if f == 3 else j + 1, k)
            for (i, j, k) in cells:
                _, li, lj, lk = sp.cell(1, i, j, k)
                nb_, ni_, nj_, nk_ = sp.cell(1, *adj(i, j, k))
                if nb_ != nbr:
                    die("internal: the neighbour across face %d of block %d is %d, not %d" % (f, b, nb_, nbr))
                out.append(fmt_hdr(b, li, lj, lk, f, 101))
                out.append("".join("%8d" % x for x in (nb_, ni_, nj_, nk_, OPPOSITE[f], 1, 0, 0, 1)))
    return out


# --- wall-file and wall-pressure-file rows -------------------------------------------------

ROW5 = re.compile(r"^(\s*)(-?\d+)(\s+)(-?\d+)(\s+)(-?\d+)(\s+)(-?\d+)(\s+)(-?\d+)(\s.*|)$")


def split_rows(path, sp):
    out = []
    for line in open(path).read().split("\n"):
        s = line.strip()
        if not s or s.startswith("#") or s.startswith("//"):
            out.append(line)
            continue
        m = ROW5.match(line)
        if not m:
            die("%s: a row does not start with b i j k f: %s" % (path, line))
        g = list(m.groups())
        nb, li, lj, lk = sp.cell(int(g[1]), int(g[3]), int(g[5]), int(g[7]))
        g[1], g[3], g[5], g[7] = str(nb), str(li), str(lj), str(lk)
        out.append("".join(g))
    return "\n".join(out)


# --- input.ini ---------------------------------------------------------------------------

def ini_sections(text):
    """{section: {key: value}} of an INI text (comments ; and #)."""
    sec = None
    out = {}
    for line in text.split("\n"):
        s = line.split(";")[0].split("#")[0].strip()
        if not s:
            continue
        m = re.fullmatch(r"\[([^\]]+)\]", s)
        if m:
            sec = m.group(1).strip()
            out.setdefault(sec, {})
            continue
        if "=" in s and sec is not None:
            k, v = s.split("=", 1)
            out[sec][k.strip()] = v.strip()
    return out


def main():
    ap = argparse.ArgumentParser(description="split the blocks of a hydra-MF case")
    ap.add_argument("case")
    ap.add_argument("out")
    ap.add_argument("--fuss", required=True, help="NBIxNBJ blocks of FUSS's block")
    ap.add_argument("--mose", required=True, help="NBIxNBJ blocks of MOSE's block")
    ap.add_argument("--mose-ranks", help="the rank of each new MOSE block, comma-separated (a decomposition map)")
    a = ap.parse_args()
    src, dst = os.path.abspath(a.case), os.path.abspath(a.out)
    if os.path.exists(dst):
        die("%s exists" % dst)
    # input.ini as its bytes are (newline=''): a CRLF file stays one
    ini_text = open(os.path.join(src, "input.ini"), newline="").read()
    eol = "\r\n" if "\r\n" in ini_text else "\n"
    ini = ini_sections(ini_text)
    for sec in ini:
        if re.search(r"probe", sec, re.I) or re.search(r"multigrid", sec, re.I):
            die("input.ini: section [%s] (block indices or files per level) is not split" % sec)
    if "decomposition-map" in ini.get("MOSE-IO", {}):
        die("input.ini: [MOSE-IO] decomposition-map is already set")
    MGL = ini.get("HYDRA-Multigrid", {}).get("MGL", "1")
    if MGL.strip() not in ("1", ""):
        die("input.ini: multigrid is not split")

    # Which phase each solver solves (hydraMF_Mod_Import Assign_Phases: line 1 of <p>-phase.txt)
    inp = os.path.join(src, "INPUT")
    prefix = {}
    for name in sorted(os.listdir(inp)):
        if not name.endswith("-phase.txt"):
            continue
        typ = open(os.path.join(inp, name)).readline()
        p = name[: -len("-phase.txt")]
        if "solid" in typ and "dispersed" not in typ:
            prefix["FUSS"] = p
        elif "ideal-gas" in typ:
            prefix["MOSE"] = p
    if set(prefix) != {"FUSS", "MOSE"}:
        die("INPUT/: one ideal-gas and one solid phase file are needed, found %s" % prefix)

    splits = {"FUSS": parse_split(a.fuss, "--fuss"), "MOSE": parse_split(a.mose, "--mose")}
    tec, sp = {}, {}
    for s in ("FUSS", "MOSE"):
        path = os.path.join(inp, prefix[s] + "-ic.tec")
        var, zones = read_tec(path)
        if len(zones) != 1:
            die("%s: %d zones; the source must hold one block per solver" % (path, len(zones)))
        z = zones[0]
        if z["global"] is None:
            die("%s: no B<n>- title in the zone header" % path)
        ni, nj, nk = z["dims"]
        sp[s] = Split(ni - 1, nj - 1, max(nk - 1, 1), splits[s][0], splits[s][1], s)
        tec[s] = (var, z)
    order = sorted(("FUSS", "MOSE"), key=lambda s: tec[s][1]["global"])
    first = {}
    g = 1
    for s in order:
        first[s] = g
        g += sp[s].nblocks()

    for name in sorted(os.listdir(inp)):
        if name.endswith("-map.txt") or name.endswith("st.tec") or re.search(r"-bc\d+\.txt$", name):
            die("INPUT/%s: a file of block indices this tool does not split" % name)

    ab = ini.get("HYDRA-Ablation", {})
    rowfiles = [ab[k] for k in ("wall-file", "wall-pressure-file") if ab.get(k, "none") != "none"]

    if a.mose_ranks:
        ranks = [int(t) for t in a.mose_ranks.split(",")]
        if len(ranks) != sp["MOSE"].nblocks() or min(ranks) < 0:
            die("--mose-ranks: one rank >= 0 per MOSE block (%d)" % sp["MOSE"].nblocks())

    os.makedirs(os.path.join(dst, "INPUT"))
    for name in sorted(os.listdir(inp)):
        s_in = os.path.join(inp, name)
        d_out = os.path.join(dst, "INPUT", name)
        solver = [s for s in ("FUSS", "MOSE") if name.startswith(prefix[s] + "-")]
        if name in rowfiles:
            open(d_out, "w").write(split_rows(s_in, sp["FUSS"]))
        elif solver and name == prefix[solver[0]] + "-ic.tec":
            s = solver[0]
            var, z = tec[s]
            lines = [var]
            for blk, piece in split_zone(z, sp[s]):
                i0, i1, j0, j1 = blk["cells"]
                h = zone_title_number(z["header"], first[s] + blk["b"] - 1, mesh=False)
                h = zone_dims(h, i1 - i0 + 2, j1 - j0 + 2, z["dims"][2])
                lines.append(h)
                lines.extend(piece)
            open(d_out, "w").write("\n".join(lines) + "\n")
        elif solver and name == prefix[solver[0]] + "-bc.txt":
            s = solver[0]
            other = "MOSE" if s == "FUSS" else "FUSS"
            recs = read_bc(s_in, s)
            check_cover(recs, sp[s].ni, sp[s].nj, sp[s].nk, s_in)
            open(d_out, "w").write("\n".join(split_bc(recs, sp[s], sp[other], s_in)) + "\n")
        elif os.path.isdir(s_in):
            die("INPUT/%s: a directory" % name)
        else:
            shutil.copy2(s_in, d_out)

    # MESH/mesh.tec: the zones in the source's order of the solvers
    mesh = os.path.join(src, "MESH", "mesh.tec")
    if os.path.exists(mesh):
        var, zones = read_tec(mesh)
        if len(zones) != 2:
            die("%s: %d zones, not one per solver" % (mesh, len(zones)))
        os.makedirs(os.path.join(dst, "MESH"))
        lines = [var]
        for s, z in zip(order, zones):
            if [d for d in z["dims"]] != tec[s][1]["dims"]:
                die("%s: zone %d is not %s's block of the ic.tec" % (mesh, order.index(s) + 1, s))
            for blk, piece in split_zone(z, sp[s]):
                i0, i1, j0, j1 = blk["cells"]
                h = zone_title_number(z["header"], first[s] + blk["b"] - 1, mesh=True)
                h = zone_dims(h, i1 - i0 + 2, j1 - j0 + 2, z["dims"][2])
                lines.append(h)
                lines.extend(piece)
        open(os.path.join(dst, "MESH", "mesh.tec"), "w").write("\n".join(lines) + "\n")

    if a.mose_ranks:
        m = sp["MOSE"]
        rows = ["# new parent i0 i1 j0 j1 k0 k1 ni nj nk cells rank (split_case.py --mose-ranks %s)" % a.mose_ranks]
        for blk in m.blocks():
            i0, i1, j0, j1 = blk["cells"]
            ni_, nj_ = i1 - i0 + 1, j1 - j0 + 1
            rows.append("%d 1 %d %d %d %d 1 %d %d %d %d %d %d" % (blk["b"], i0, i1, j0, j1, m.nk, ni_, nj_, m.nk,
                                                                  ni_ * nj_ * m.nk, ranks[blk["b"] - 1]))
        open(os.path.join(dst, "INPUT", prefix["MOSE"] + "-map.txt"), "w").write("\n".join(rows) + "\n")
        ini_text, n = re.subn(r"^(\s*\[MOSE-IO\][^\n]*\n)", lambda m: m.group(1) + "decomposition-map = map.txt" + eol,
                              ini_text, count=1, flags=re.M)
        if n == 0:
            ini_text = ini_text.rstrip("\r\n") + eol + "[MOSE-IO]" + eol + "decomposition-map = map.txt" + eol
        if "decomposition-map" not in ini_sections(ini_text).get("MOSE-IO", {}):
            die("input.ini: [MOSE-IO] decomposition-map could not be set")
    open(os.path.join(dst, "input.ini"), "w", newline="").write(ini_text)

    fb = sp["FUSS"].nblocks()
    print("split_case.py: %s -> %s: FUSS %d blocks (%s), MOSE %d blocks (%s)%s" % (
        src, dst, fb, a.fuss, sp["MOSE"].nblocks(), a.mose,
        ", MOSE ranks " + a.mose_ranks if a.mose_ranks else ""))


if __name__ == "__main__":
    main()
