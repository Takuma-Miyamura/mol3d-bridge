"""StrainViz analysis done by Mol3D Bridge itself – for any program that prints Cartesian gradients
along an optimization (ORCA, Gaussian, xtb …).

Method (Colwell, Townsend, Blank, Jasti, JACS 2017 / StrainViz): each capped fragment relaxes from the
geometry it has in the strained molecule. The energy released in every optimization step is split over
redundant internal coordinates (bonds, angles, dihedrals) as  force_i · Δq_i  and scaled so the step
adds up to the real energy change. Angles and dihedrals are then shared out to the bonds they contain,
fragments are averaged, and the bond/angle/dihedral totals are summed per bond.

Gaussian prints its own internal-coordinate forces (that is what the original StrainViz reads). Here
the Cartesian gradient is projected onto internal coordinates with the Wilson B matrix,
g_q = (B Bᵀ)⁺ B g_x, so the same analysis works for ORCA. Validated against StrainViz on its own
Gaussian [5]CPP fragments (see the self-test in tests/).
"""
from __future__ import annotations

import math
import os
import re

import numpy as np

BOHR = 0.52917721092
HARTREE_KCAL = 627.509
_RCOV = {}


def rcov(sym):
    if sym not in _RCOV:
        from rdkit import Chem
        pt = Chem.GetPeriodicTable()
        try:
            _RCOV[sym] = pt.GetRcovalent(pt.GetAtomicNumber(sym))
        except Exception:  # noqa: BLE001
            _RCOV[sym] = 0.8
    return _RCOV[sym]


# ----------------------------------------------------------------------------- internal coordinates
def internals(symbols, xyz, scale=1.3, linear_deg=175.0):
    """Redundant internal coordinates (0-based atom tuples): bonds, angles, dihedrals."""
    xyz = np.asarray(xyz, float)
    n = len(symbols)
    r = np.array([rcov(s) for s in symbols])
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=2)
    lim = scale * (r[:, None] + r[None, :])
    bonds = [(i, j) for i in range(n) for j in range(i + 1, n) if d[i, j] < lim[i, j]]
    nb = [[] for _ in range(n)]
    for i, j in bonds:
        nb[i].append(j)
        nb[j].append(i)
    angles = []
    for j in range(n):
        for a in range(len(nb[j])):
            for b in range(a + 1, len(nb[j])):
                i, k = nb[j][a], nb[j][b]
                if _angle(xyz, i, j, k) < math.radians(linear_deg):
                    angles.append((i, j, k))
    lin = lambda i, j, k: _angle(xyz, i, j, k) >= math.radians(linear_deg)  # noqa: E731
    dihedrals = []
    for j, k in bonds:
        for i in nb[j]:
            if i == k or lin(i, j, k):
                continue
            for l_ in nb[k]:
                if l_ in (j, i) or lin(j, k, l_):
                    continue
                dihedrals.append((i, j, k, l_))
    return bonds, angles, dihedrals


def _angle(x, i, j, k):
    a, b = x[i] - x[j], x[k] - x[j]
    c = np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b))
    return math.acos(max(-1.0, min(1.0, c)))


def q_values(xyz_bohr, bonds, angles, dihedrals):
    x = xyz_bohr
    out = []
    if bonds:
        b = np.array(bonds)
        out.append(np.linalg.norm(x[b[:, 0]] - x[b[:, 1]], axis=1))
    if angles:
        a = np.array(angles)
        u, v = x[a[:, 0]] - x[a[:, 1]], x[a[:, 2]] - x[a[:, 1]]
        c = np.einsum("ij,ij->i", u, v) / (np.linalg.norm(u, axis=1) * np.linalg.norm(v, axis=1))
        out.append(np.arccos(np.clip(c, -1, 1)))
    if dihedrals:
        t = np.array(dihedrals)
        b0, b1, b2 = x[t[:, 0]] - x[t[:, 1]], x[t[:, 2]] - x[t[:, 1]], x[t[:, 3]] - x[t[:, 2]]
        b1n = b1 / np.linalg.norm(b1, axis=1)[:, None]
        v = b0 - np.einsum("ij,ij->i", b0, b1n)[:, None] * b1n
        w = b2 - np.einsum("ij,ij->i", b2, b1n)[:, None] * b1n
        xx = np.einsum("ij,ij->i", v, w)
        yy = np.einsum("ij,ij->i", np.cross(b1n, v), w)
        out.append(np.arctan2(yy, xx))
    return np.concatenate(out) if out else np.zeros(0)


def b_matrix(xyz_bohr, ints, h=1e-5):
    """Wilson B (nq × 3N) by central differences (dihedral differences wrapped)."""
    x = np.asarray(xyz_bohr, float)
    nd = len(ints[2])
    n3 = x.size
    B = np.zeros((len(q_values(x, *ints)), n3))
    flat = x.ravel()
    for c in range(n3):
        p = flat.copy()
        p[c] += h
        m = flat.copy()
        m[c] -= h
        dq = q_values(p.reshape(-1, 3), *ints) - q_values(m.reshape(-1, 3), *ints)
        if nd:
            dq[-nd:] = (dq[-nd:] + math.pi) % (2 * math.pi) - math.pi
        B[:, c] = dq / (2 * h)
    return B


def b_matrix_analytic(x, ints):
    """Wilson B (nq × 3N), analytic (bonds, angles; dihedrals after Blondel & Karplus)."""
    x = np.asarray(x, float)
    bonds, angles, dihedrals = ints
    n3 = x.size
    rows = []
    if bonds:
        b = np.array(bonds)
        d = x[b[:, 0]] - x[b[:, 1]]
        u = d / np.linalg.norm(d, axis=1)[:, None]
        R = np.zeros((len(b), len(x), 3))
        k = np.arange(len(b))
        R[k, b[:, 0]] += u
        R[k, b[:, 1]] -= u
        rows.append(R.reshape(len(b), n3))
    if angles:
        a = np.array(angles)
        u, v = x[a[:, 0]] - x[a[:, 1]], x[a[:, 2]] - x[a[:, 1]]
        lu, lv = np.linalg.norm(u, axis=1), np.linalg.norm(v, axis=1)
        eu, ev = u / lu[:, None], v / lv[:, None]
        c = np.clip(np.einsum("ij,ij->i", eu, ev), -1, 1)
        sn = np.sqrt(np.maximum(1 - c * c, 1e-12))
        di = (c[:, None] * eu - ev) / (lu * sn)[:, None]
        dk = (c[:, None] * ev - eu) / (lv * sn)[:, None]
        R = np.zeros((len(a), len(x), 3))
        k = np.arange(len(a))
        np.add.at(R, (k, a[:, 0]), di)
        np.add.at(R, (k, a[:, 2]), dk)
        np.add.at(R, (k, a[:, 1]), -(di + dk))
        rows.append(R.reshape(len(a), n3))
    if dihedrals:
        t = np.array(dihedrals)
        F, G, H = x[t[:, 0]] - x[t[:, 1]], x[t[:, 1]] - x[t[:, 2]], x[t[:, 3]] - x[t[:, 2]]
        A, Bv = np.cross(F, G), np.cross(H, G)
        A2, B2 = np.einsum("ij,ij->i", A, A), np.einsum("ij,ij->i", Bv, Bv)
        lg = np.linalg.norm(G, axis=1)
        fg, hg = np.einsum("ij,ij->i", F, G), np.einsum("ij,ij->i", H, G)
        di = -(lg / A2)[:, None] * A
        dl = (lg / B2)[:, None] * Bv
        dj = -di + (fg / (A2 * lg))[:, None] * A - (hg / (B2 * lg))[:, None] * Bv
        dk = -dl - (fg / (A2 * lg))[:, None] * A + (hg / (B2 * lg))[:, None] * Bv
        R = np.zeros((len(t), len(x), 3))
        k = np.arange(len(t))
        for col, dd in ((0, di), (1, dj), (2, dk), (3, dl)):
            np.add.at(R, (k, t[:, col]), dd)
        rows.append(R.reshape(len(t), n3))
    return np.vstack(rows) if rows else np.zeros((0, n3))


def internal_gradient(B, g_cart):
    """g_q = (B Bᵀ)⁺ B g_x."""
    # (B Bᵀ)⁺ B = (Bᵀ)⁺ : minimum-norm least squares on the (smaller) 3N × nq system
    return np.linalg.lstsq(B.T, np.ravel(g_cart), rcond=1e-10)[0]


# ----------------------------------------------------------------------------- energy decomposition
def decompose(symbols, frames, midpoint=False):
    """frames: [(xyz Å (N,3), energy Eh, gradient Eh/bohr (N,3))] along the optimization.
    Returns (ints, per-coordinate energy in Eh, info)."""
    xyz0 = np.asarray(frames[0][0])
    ints = internals(symbols, xyz0)
    nd = len(ints[2])
    qs, gqs = [], []
    for xyz, e, g in frames:
        xb = np.asarray(xyz) / BOHR
        B = b_matrix_analytic(xb, ints)
        qs.append(q_values(xb, *ints))
        gqs.append(internal_gradient(B, g))
    contrib = np.zeros(len(qs[0]))
    steps = []
    for k in range(len(frames) - 1):
        dq = qs[k + 1] - qs[k]
        if nd:
            dq[-nd:] = (dq[-nd:] + math.pi) % (2 * math.pi) - math.pi
        f = -(0.5 * (gqs[k] + gqs[k + 1]) if midpoint else gqs[k])
        c = f * dq
        pred = c.sum()
        de = frames[k + 1][1] - frames[k][1]
        if abs(pred) < 1e-14:
            continue
        s = -de / pred
        steps.append((de, pred, s))
        contrib += c * s
    return ints, contrib, {"steps": steps, "released": frames[0][1] - frames[-1][1]}


# ----------------------------------------------------------------------------- outputs → frames
def frames_from_orca(text):
    """Geometry, energy, gradient of every optimization cycle in an ORCA output."""
    frames, xyz, e, symbols = [], None, None, None
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        l = lines[i]
        if l.strip() == "CARTESIAN COORDINATES (ANGSTROEM)":
            i += 2
            sy, xs = [], []
            while i < len(lines) and lines[i].split():
                p = lines[i].split()
                sy.append(p[0])
                xs.append([float(v) for v in p[1:4]])
                i += 1
            symbols, xyz, e = sy, np.array(xs), None
            continue
        if l.startswith("FINAL SINGLE POINT ENERGY"):
            e = float(l.split()[-1])
        if l.strip().startswith("CARTESIAN GRADIENT") and xyz is not None:
            i += 1
            end = i + 6
            while i < min(end, len(lines)) and not re.match(r"^\s*\d+\s+\w+\s*:", lines[i]):
                i += 1
            gs = []
            while i < len(lines) and re.match(r"^\s*\d+\s+\w+\s*:", lines[i]):
                p = lines[i].split(":")[1].split()
                gs.append([float(v) for v in p[:3]])
                i += 1
            if len(gs) == len(xyz) and e is not None:
                if not frames or np.abs(frames[-1][0] - xyz).max() > 1e-9:
                    frames.append((xyz, e, np.array(gs)))
            continue
        i += 1
    return symbols, frames


Z_SYM = {1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 14: "Si", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I"}


def frames_from_gaussian(text):
    """Input-orientation geometry, SCF energy and Cartesian forces of every step of a Gaussian opt."""
    frames, xyz, e, symbols = [], None, None, None
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        l = lines[i]
        if "Input orientation:" in l:
            i += 5
            sy, xs = [], []
            while not lines[i].startswith(" ---"):
                p = lines[i].split()
                sy.append(Z_SYM.get(int(p[1]), "X"))
                xs.append([float(v) for v in p[3:6]])
                i += 1
            symbols, xyz, e = sy, np.array(xs), None
            continue
        if l.startswith(" SCF Done:"):
            e = float(l.split("=")[1].split()[0])
        if "Forces (Hartrees/Bohr)" in l and xyz is not None:
            i += 3
            fs = []
            while not lines[i].startswith(" ---"):
                p = lines[i].split()
                fs.append([float(v) for v in p[2:5]])
                i += 1
            if e is not None and len(fs) == len(xyz):
                frames.append((xyz, e, -np.array(fs)))
            continue
        i += 1
    return symbols, frames


def frames_from(path_or_text, program=None):
    text = path_or_text
    if os.path.isfile(str(path_or_text)):
        with open(path_or_text, encoding="utf-8", errors="replace") as fh:
            text = fh.read()
    if program == "ORCA" or (program is None and "O   R   C   A" in text):
        return frames_from_orca(text)
    return frames_from_gaussian(text)


# ----------------------------------------------------------------------------- StrainViz bookkeeping
def _xyz(path):
    with open(path) as fh:
        lines = fh.read().splitlines()
    n = int(lines[0].split()[0])
    out = []
    for l in lines[2:2 + n]:
        p = l.split()
        out.append((p[0], np.array([float(v) for v in p[1:4]])))
    return out


def key_for(base, frag, frag_bonds, tol=1e-5, trim=False):
    """fragment atom → base atom (same coordinates). trim=True also drops the atoms bonded to a capping
    atom, as StrainViz's create_key() does since its July 2026 fix (GitHub issue #50 / PR #52); trim=False
    reproduces StrainViz results from before that fix."""
    key = {}
    for fi, (fs, fx) in enumerate(frag):
        for bi, (bs, bx) in enumerate(base):
            if fs == bs and np.abs(fx - bx).max() <= tol:
                key[fi] = bi
                break
    extra = {i for i in range(len(frag)) if i not in key}
    periph = set()
    for i, j in frag_bonds:
        if i in extra:
            periph.add(j)
        if j in extra:
            periph.add(i)
    return {f: b for f, b in key.items() if not trim or f not in periph}


def fragment_strain(base, frag, symbols, frames, midpoint=False, trim=False):
    """→ dict kind → list of (Eh, (base atoms…)) for one fragment, plus info."""
    ints, contrib, info = decompose(symbols, frames, midpoint)
    bonds, angles, dihedrals = ints
    key = key_for(base, frag, bonds, trim=trim)
    nb, na = len(bonds), len(angles)
    out = {"bond": [], "angle": [], "dihedral": []}
    for idx, tup in enumerate(bonds + angles + dihedrals):
        kind = "bond" if idx < nb else "angle" if idx < nb + na else "dihedral"
        if all(a in key for a in tup):
            out[kind].append((float(contrib[idx]), tuple(key[a] for a in tup)))
    # angles and dihedrals are shared out to the bonds they contain (as StrainViz does)
    blist = [t for _, t in out["bond"]]
    comp = {}
    for kind in ("angle", "dihedral"):
        acc = {b: 0.0 for b in blist}
        for val, tup in out[kind]:
            for b in blist:
                if b[0] in tup and b[1] in tup:
                    acc[b] += val / (len(tup) - 1)
        comp[kind] = [(v, b) for b, v in acc.items()]
    info["negative"] = any(v < 0 for v, _ in out["bond"] + out["angle"] + out["dihedral"])
    return {"bond": out["bond"], "angle": comp["angle"], "dihedral": comp["dihedral"]}, info


def combine(per_fragment):
    """Average every bond over the fragments that contain it; then total = bond + angle + dihedral."""
    res = {}
    for kind in ("bond", "angle", "dihedral"):
        acc, cnt = {}, {}
        for fr in per_fragment:
            for v, b in fr[kind]:
                b = tuple(sorted(b))
                acc[b] = acc.get(b, 0.0) + v
                cnt[b] = cnt.get(b, 0) + 1
        res[kind] = {b: acc[b] / cnt[b] for b in acc}
    tot = {}
    for kind in ("bond", "angle", "dihedral"):
        for b, v in res[kind].items():
            tot[b] = tot.get(b, 0.0) + v
    res["total"] = tot
    return res


def write_results(res, base_xyz_path, out_dir, name):
    """Files in the StrainViz layout (1-based atoms), readable by Mol3D Bridge and by StrainViz users."""
    os.makedirs(out_dir, exist_ok=True)
    for kind, fname in (("bond", "bond_total"), ("angle", "angle_total"), ("dihedral", "dihedral_total"),
                        ("total", "total_force")):
        with open(os.path.join(out_dir, fname + ".txt"), "w") as fh:
            for b, v in res[kind].items():
                fh.write(f"{v} [{b[0] + 1}, {b[1] + 1}] \n")
    import shutil
    shutil.copy(base_xyz_path, os.path.join(out_dir, name + ".xyz"))
    return {k: sum(res[k].values()) * HARTREE_KCAL for k in ("total", "bond", "angle", "dihedral")}


def analyse_folder(base_xyz, frag_outputs, out_dir, name, program=None, midpoint=False, log=print, trim=True):
    """frag_outputs: {fragment .xyz path: optimization output path}. Writes the result files."""
    base = _xyz(base_xyz)
    per, notes = [], []
    covered = set()
    for fx, outp in sorted(frag_outputs.items()):
        frag = _xyz(fx)
        symbols, frames = frames_from(outp, program)
        if len(frames) < 2:
            notes.append(f"{os.path.basename(outp)}: fewer than two optimization steps – skipped")
            continue
        if [s for s, _ in frag] != symbols:
            notes.append(f"{os.path.basename(outp)}: atoms differ from {os.path.basename(fx)} – skipped")
            continue
        r, info = fragment_strain(base, frag, symbols, frames, midpoint, trim)
        covered |= {a for _, b in r["bond"] for a in b}
        if info["negative"]:
            notes.append(f"{os.path.basename(outp)} has negative contributions (as StrainViz warns: check it)")
        log(f"{os.path.basename(outp)}: {len(frames)} steps, {info['released'] * HARTREE_KCAL:.2f} kcal/mol released")
        per.append(r)
    if not per:
        raise ValueError("No usable fragment outputs.\n" + "\n".join(notes))
    if len(covered) < len(base):
        notes.append(f"{len(base) - len(covered)} atom(s) of the molecule are not covered by any fragment centre")
    res = combine(per)
    totals = write_results(res, base_xyz, out_dir, name)
    return totals, notes


# ----------------------------------------------------------------------------- ORCA inputs
def orca_inputs(name, base, frag, keywords, nprocs, maxcore, charge=0, mult=1, extra=""):
    """(protonopt input, strain input): 1) only the capping hydrogens move, 2) free optimization
    started from step 1's geometry (* xyzfile)."""
    fixed = [i for i, (s, x) in enumerate(frag) if any(s == bs and np.abs(x - bx).max() <= 1e-5
                                                      for bs, bx in base)]
    kw = " ".join(k for k in keywords.split() if not re.fullmatch(r"(?i)(opt|tightopt|looseopt|verytightopt|"
                                                                    r"sp|freq|numfreq|engrad|pal\d+)", k))
    head = f"! {kw.lstrip('!').strip()} Opt\n%pal nprocs {nprocs} end\n%maxcore {maxcore}\n"
    if extra.strip():
        head += extra.strip() + "\n"
    cons = "".join(f"  {{C {i} C}}\n" for i in fixed)
    xyz = "".join(f"{s:<2} {x[0]:14.8f} {x[1]:14.8f} {x[2]:14.8f}\n" for s, x in frag)
    p1 = (f"# {name}: capping hydrogens only (StrainViz step 1, Mol3D Bridge)\n{head}"
          f"%geom\n Constraints\n{cons} end\nend\n\n* xyz {charge} {mult}\n{xyz}*\n")
    p2 = (f"# {name}: relaxation of the fragment (StrainViz step 2, Mol3D Bridge)\n{head}"
          f"%geom\n MaxIter 500\nend\n\n"
          f"* xyzfile {charge} {mult} {name}_protonopt.xyz\n")
    return p1, p2
