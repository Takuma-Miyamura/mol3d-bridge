"""
Readers for the files quantum-chemistry programs read and write (Chemcraft-like) – no GUI code here.

* Gaussian input  .gjf / .com / .gau   – Cartesian or Z-matrix (with variables), Link 0, route, title
* ORCA input      .inp                 – * xyz / * int (* gzmt) / * xyzfile, keywords
* XYZ             .xyz / _trj.xyz      – one or many frames (optimizations, scans, CREST conformers)
* Molden          .molden / .molf / .molden.input – geometry and orbitals (ORCA: orca_2mkl -molden)
* Turbomole       coord                – $coord in bohr
Output files (.log/.out) are read by qcout, .fchk/.cube by volume.
"""
from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass, field

import numpy as np

from .volume import BOHR, SYMBOLS, Shell, Wavefunction

Z_OF = {s.upper(): z for z, s in enumerate(SYMBOLS) if z}


@dataclass
class Structure:
    symbols: list
    frames: list                               # list of (n, 3) arrays, Å
    charge: int = 0
    mult: int = 1
    title: str = ""
    method: str = ""                           # route / keywords
    energies: list = field(default_factory=list)
    program: str = ""
    notes: list = field(default_factory=list)

    def xyz(self, k=-1):
        c = self.frames[k]
        return f"{len(self.symbols)}\n{self.title}\n" + "".join(
            f"{s} {x:.8f} {y:.8f} {z:.8f}\n" for s, (x, y, z) in zip(self.symbols, c))


def element(tok):
    """Element symbol from 'C', 'C12', 'C(Fragment=1)', 'C-CA--0.1', '6', 'Bq', 'H:' …"""
    t = tok.split("(")[0].split("-")[0].strip().rstrip(":")
    if t.isdigit():
        return SYMBOLS[int(t)] if 0 < int(t) < len(SYMBOLS) else "X"
    m = re.match(r"([A-Za-z]{1,2})", t)
    if not m:
        raise ValueError(f"Unknown atom '{tok}'")
    s = m.group(1)
    for cand in (s[:2].capitalize(), s[:1].upper()):
        if cand.upper() in Z_OF:
            return cand
    if s.upper().startswith(("BQ", "X", "GH")):
        return "X"
    raise ValueError(f"Unknown element in '{tok}'")


# ======================================================================================
# Z-matrix → Cartesian
# ======================================================================================
def _place(a, b, c, r, theta, phi):
    """Atom at distance r from a, angle theta (a–new, a–b), dihedral phi (new–a–b–c); degrees."""
    th, ph = math.radians(theta), math.radians(phi)
    bc = b - c
    ab = a - b
    n = np.cross(bc, ab)
    if np.linalg.norm(n) < 1e-8:                # collinear reference: any perpendicular
        n = np.cross(ab, [1.0, 0, 0] if abs(ab[0]) < 0.9 * np.linalg.norm(ab) else [0, 1.0, 0])
    n /= np.linalg.norm(n)
    abn = ab / np.linalg.norm(ab)
    m = np.cross(n, abn)
    d = np.array([-r * math.cos(th), r * math.sin(th) * math.cos(ph), r * math.sin(th) * math.sin(ph)])
    return a + d[0] * abn + d[1] * m + d[2] * n


def zmatrix_to_xyz(rows, variables):
    """rows: [(label, [ref, value, ref, value, ref, value])] (refs = 1-based index or label)."""
    labels, xyz = {}, []

    def val(t):
        t = t.strip()
        sign = -1.0 if t.startswith("-") else 1.0
        name = t.lstrip("+-")
        try:
            return float(t.replace("D", "E").replace("d", "e"))
        except ValueError:
            if name in variables:
                return sign * variables[name]
            raise ValueError(f"Z-matrix variable '{name}' is not defined")

    def ref(t):
        t = t.strip()
        if t.isdigit():
            return int(t) - 1
        if t in labels:
            return labels[t]
        raise ValueError(f"Z-matrix refers to unknown atom '{t}'")

    for k, (lab, f) in enumerate(rows):
        labels.setdefault(lab, k)
        if k == 0:
            xyz.append(np.zeros(3))
        elif k == 1:
            xyz.append(np.array([0, 0, val(f[1])]))
        elif k == 2:
            a, r, b, th = ref(f[0]), val(f[1]), ref(f[2]), val(f[3])
            p = xyz[a] + _in_plane(xyz[a], xyz[b], r, th)        # third atom in a plane through the first two
            xyz.append(p)
        else:
            a, r, b, th, c, ph = ref(f[0]), val(f[1]), ref(f[2]), val(f[3]), ref(f[4]), val(f[5])
            if len(f) > 6 and f[6].strip() in ("1", "-1"):            # Gaussian: two angles instead of dihedral
                raise ValueError("Z-matrix with two bond angles (flag ±1) is not supported – use Cartesians")
            xyz.append(_place(xyz[a], xyz[b], xyz[c], r, th, ph))
    return np.array(xyz)


def _in_plane(a, b, r, theta):
    ab = b - a
    ab = ab / np.linalg.norm(ab)
    perp = np.cross(ab, [0, 1.0, 0])
    if np.linalg.norm(perp) < 1e-6:
        perp = np.cross(ab, [1.0, 0, 0])
    perp /= np.linalg.norm(perp)
    th = math.radians(theta)
    return r * (math.cos(th) * ab + math.sin(th) * perp)


def _parse_vars(lines):
    out = {}
    for l in lines:
        l = l.strip()
        if not l or l.lower().rstrip(":") in ("variables", "constants"):
            continue
        p = l.replace("=", " ").replace(",", " ").split()
        if len(p) >= 2:
            try:
                out[p[0]] = float(p[1].replace("D", "E"))
            except ValueError:
                pass
    return out


def _mol_block(lines):
    """Gaussian / ORCA molecule lines (Cartesian, Z-matrix or mixed) → (symbols, coords Å)."""
    rows, syms, cart = [], [], []
    body, var_lines, in_vars = [], [], False
    for l in lines:
        s = l.strip()
        if not s:
            if body:
                in_vars = True
            continue
        if s.lower().rstrip(":") in ("variables", "constants"):
            in_vars = True
            continue
        (var_lines if in_vars else body).append(s)
    variables = _parse_vars(var_lines)
    all_cart = True
    for s in body:
        p = s.replace(",", " ").split()
        # Cartesian: El x y z  or  El frozen-flag x y z
        nums = []
        for t in p[1:]:
            try:
                nums.append(float(t.replace("D", "E")))
            except ValueError:
                nums = None
                break
        if nums is not None and len(nums) in (3, 4):
            cart.append(nums[-3:])
            rows.append(None)
        else:
            all_cart = False
            cart.append(None)
            rows.append((p[0], p[1:]))
        syms.append(element(p[0]))
    if all_cart:
        return syms, np.array(cart, float)
    zrows = []
    for k, (r, c) in enumerate(zip(rows, cart)):
        if r is None:
            raise ValueError("Mixed Cartesian / Z-matrix input is not supported")
        zrows.append(r)
    return syms, zmatrix_to_xyz(zrows, variables)


# ======================================================================================
# Gaussian input
# ======================================================================================
def read_gaussian_input(path) -> Structure:
    with open(path, encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    jobs = re.split(r"(?im)^\s*--link1--\s*$", text)
    lines = jobs[0].splitlines()
    i = 0
    while i < len(lines) and (lines[i].strip().startswith("%") or not lines[i].strip()):
        i += 1
    route = []
    while i < len(lines) and lines[i].strip():
        route.append(lines[i].strip())
        i += 1
    if not route or not route[0].startswith("#"):
        raise ValueError("No route section (# …) found – is this a Gaussian input file?")
    i += 1
    title = []
    while i < len(lines) and lines[i].strip():
        title.append(lines[i].strip())
        i += 1
    i += 1
    if i >= len(lines):
        raise ValueError("No charge / multiplicity line.")
    cm = lines[i].replace(",", " ").split()
    charge, mult = int(cm[0]), int(cm[1])
    i += 1
    rt = " ".join(route).lower()
    if "geom=check" in rt or "geom=allcheck" in rt or "geom(check" in rt:
        raise ValueError("The geometry is read from the checkpoint file (geom=check) – open the .fchk or the .log.")
    mol = []
    blank = 0
    while i < len(lines):
        s = lines[i].strip()
        if not s:
            blank += 1
            if blank == 2 or not any(x.strip() for x in lines[i + 1:i + 2]):
                break
            if not _looks_like_vars(lines[i + 1:]):
                break
        mol.append(lines[i])
        i += 1
    syms, xyz = _mol_block(mol)
    keep = [k for k, s in enumerate(syms) if s != "X"]
    st = Structure([syms[k] for k in keep], [xyz[keep]], charge, mult, " ".join(title), " ".join(route),
                   program="Gaussian input")
    if len(keep) < len(syms):
        st.notes.append(f"{len(syms) - len(keep)} dummy / ghost atoms left out")
    return st


def _looks_like_vars(rest):
    for l in rest:
        s = l.strip()
        if not s:
            return False
        if s.lower().rstrip(":") in ("variables", "constants"):
            return True
        return bool(re.match(r"^[A-Za-z_][\w.]*\s*[= ]\s*[-+]?\d", s))
    return False


# ======================================================================================
# ORCA input
# ======================================================================================
def read_orca_input(path) -> Structure:
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = fh.read().splitlines()
    kw = [l.split("!", 1)[1].strip() for l in lines if l.strip().startswith("!")]
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        m = re.match(r"^\*\s*(xyzfile|xyz|int|internal|gzmt|pdbfile)\s+(-?\d+)\s+(\d+)\s*(\S*)", s, re.I)
        if m:
            kind, charge, mult, fn = m.group(1).lower(), int(m.group(2)), int(m.group(3)), m.group(4)
            if kind in ("xyzfile", "pdbfile"):
                p = os.path.join(os.path.dirname(path), fn)
                if not os.path.isfile(p):
                    raise ValueError(f"The geometry is in {fn}, which is not next to the input.")
                st = read_xyz(p)
                st.charge, st.mult, st.method, st.program = charge, mult, " ".join(kw), "ORCA input"
                return st
            body = []
            i += 1
            while i < len(lines) and not lines[i].strip().startswith("*"):
                body.append(lines[i].split("#")[0])
                i += 1
            if kind == "xyz":
                syms, xyz = _mol_block(body)
            else:                                  # ORCA internal: El n1 n2 n3 r a d (n = 0 for none)
                rows = []
                for s in (b for b in body if b.strip()):
                    p = s.split()
                    rows.append((p[0], [p[1], p[4], p[2], p[5], p[3], p[6]] if kind != "gzmt" else p[1:]))
                syms = [element(r[0]) for r in rows]
                xyz = zmatrix_to_xyz(rows, {}) if kind == "gzmt" else _orca_int(rows)
            keep = [k for k, sy in enumerate(syms) if sy != "X"]
            return Structure([syms[k] for k in keep], [xyz[keep]], charge, mult, os.path.basename(path),
                             " ".join(kw), program="ORCA input")
        i += 1
    raise ValueError("No geometry block (* xyz charge mult … *) found – is this an ORCA input?")


def _orca_int(rows):
    """ORCA '* int': atom n1 n2 n3 r angle dihedral with 1-based references, 0 = none."""
    zrows = []
    for k, (lab, f) in enumerate(rows):
        n1, r, n2, a, n3, d = f
        g = []
        if k >= 1:
            g += [n1, r]
        if k >= 2:
            g += [n2, a]
        if k >= 3:
            g += [n3, d]
        zrows.append((str(k + 1), g))
    return zmatrix_to_xyz(zrows, {})


# ======================================================================================
# XYZ (one or many frames)
# ======================================================================================
def read_xyz(path) -> Structure:
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = fh.read().splitlines()
    frames, energies, syms, i = [], [], None, 0
    title = ""
    while i < len(lines):
        s = lines[i].strip()
        if not s:
            i += 1
            continue
        try:
            n = int(s.split()[0])
        except ValueError:
            raise ValueError(f"Line {i + 1}: expected the number of atoms")
        comment = lines[i + 1] if i + 1 < len(lines) else ""
        block = lines[i + 2:i + 2 + n]
        if len(block) < n:
            break
        sy, xyz = [], []
        for l in block:
            p = l.split()
            sy.append(element(p[0]))
            xyz.append([float(x) for x in p[1:4]])
        if syms is None:
            syms, title = sy, comment.strip()
        elif sy != syms:
            break                                  # a different molecule: stop
        frames.append(np.array(xyz))
        m = re.search(r"(?:E\s*=?|energy[:=]?)\s*(-?\d+\.\d+)", comment, re.I) or \
            re.match(r"^\s*(-?\d+\.\d{4,})\s*,?\s*$", comment)
        energies.append(float(m.group(1)) if m else None)
        i += 2 + n
    if not frames:
        raise ValueError("No atoms found.")
    return Structure(syms, frames, title=title, energies=energies, program="XYZ")


# ======================================================================================
# Turbomole coord
# ======================================================================================
def read_turbomole(path) -> Structure:
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = fh.read().splitlines()
    i = next((k for k, l in enumerate(lines) if l.strip().startswith("$coord")), None)
    if i is None:
        raise ValueError("No $coord block.")
    fac = 1.0 if "angs" in lines[i].lower() else BOHR
    syms, xyz = [], []
    for l in lines[i + 1:]:
        if l.strip().startswith("$"):
            break
        p = l.split()
        if len(p) >= 4:
            xyz.append([float(x) * fac for x in p[:3]])
            syms.append(element(p[3]))
    return Structure(syms, [np.array(xyz)], program="Turbomole")


# ======================================================================================
# Molden (geometry + orbitals)
# ======================================================================================
MOLDEN_G_CART = [(4, 0, 0), (0, 4, 0), (0, 0, 4), (3, 1, 0), (3, 0, 1), (1, 3, 0), (0, 3, 1), (1, 0, 3),
                 (0, 1, 3), (2, 2, 0), (2, 0, 2), (0, 2, 2), (2, 1, 1), (1, 2, 1), (1, 1, 2)]


def read_molden(path, convention=None, progress=None):
    """→ (Structure, Wavefunction or None).
    convention: None = detect; 'axis' (Molden: Cartesian functions normalized like x^l),
    'individual' (each Cartesian function normalized), 'psi4old' (PSI4 ≤ 1.3.2), 'cfour'.
    progress: optional callable(fraction 0…1) – big files take a while."""
    def tick(f):
        if progress is not None:
            progress(f)

    with open(path, encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    tick(0.25)
    # sections by their [Header] lines (fast for files of hundreds of MB: no per-line regex)
    sec, raw, flags, head = {}, {}, set(), ""
    hdrs = _molden_headers(text)
    if not any(h.group(1).strip().lower() == "atoms" for h in hdrs):      # indented [Headers]: slow way
        hdrs = list(re.finditer(r"^[ \t]*\[([^\]\n]+)\]([^\n]*)$", text, re.M))
    for k, m in enumerate(hdrs):
        cur = m.group(1).strip().lower()
        if cur in ("5d", "5d7f", "5d10f", "7f", "9g"):
            flags.add(cur)
        if cur == "atoms":
            head = m.group(2).strip().lower()
        end = hdrs[k + 1].start() if k + 1 < len(hdrs) else len(text)
        body = text[m.end():end]
        raw[cur] = body
        if cur != "mo":
            sec[cur] = body.split("\n")[1:] if body.startswith("\n") else body.split("\n")
        else:
            sec[cur] = True
    lines = text[:400].splitlines()
    del text
    title = " ".join(sec.get("title", [])).strip()
    if "atoms" not in sec:
        raise ValueError("No [Atoms] section.")
    fac = BOHR if head.startswith("au") or head.startswith("(au") else 1.0
    syms, xyz, nums = [], [], []
    for l in sec["atoms"]:
        p = l.split()
        if len(p) >= 6:
            syms.append(element(p[0]))
            nums.append(int(p[2]))
            xyz.append([float(x) * fac for x in p[3:6]])
    xyz = np.array(xyz)
    st = Structure(syms, [xyz], title=title, program="Molden")
    if "gto" not in sec or "mo" not in sec:
        return st, None
    pure = {2: bool(flags & {"5d", "5d7f", "5d10f"}), 3: bool(flags & {"5d", "5d7f", "7f"}), 4: "9g" in flags}
    shells, atom = [], None
    L = {"s": 0, "p": 1, "d": 2, "f": 3, "g": 4, "h": 5, "i": 6}
    gl = sec["gto"]
    i = 0
    coords_b = xyz / BOHR
    while i < len(gl):
        p = gl[i].split()
        if not p:
            i += 1
            continue
        if len(p) >= 1 and p[0].isdigit() and (len(p) == 1 or p[1] == "0"):
            atom = int(p[0]) - 1
            i += 1
            continue
        t = p[0].lower()
        n = int(p[1])
        prim = []
        for q in gl[i + 1:i + 1 + n]:
            prim.append([float(x.replace("D", "E").replace("d", "e")) for x in q.split()])
        prim = np.array(prim)
        if t == "sp":
            shells.append(Shell(atom, 0, False, prim[:, 0], prim[:, 1], coords_b[atom]))
            shells.append(Shell(atom, 1, False, prim[:, 0], prim[:, 2], coords_b[atom]))
        else:
            l = L[t]
            shells.append(Shell(atom, l, pure.get(l, l >= 5) if l >= 2 else False, prim[:, 0], prim[:, 1],
                                coords_b[atom]))
        i += 1 + n
    from .volume import nfunc
    nbf = sum(nfunc(s) for s in shells)
    tick(0.35)
    allmo = _molden_mos(raw["mo"], nbf, tick)
    alpha = [m for m in allmo if not m["spin"].startswith("b")]
    beta = [m for m in allmo if m["spin"].startswith("b")]
    if not alpha:
        return st, None
    prog = title.lower() + " " + " ".join(lines[:3]).lower()
    orca = "orca" in prog
    flip = _sign_fix(shells, orca)
    C = np.array([m["c"] for m in alpha]) * flip
    occ_a = [m.get("occ", 0.0) for m in alpha]
    restricted = not beta
    na = int(round(sum(min(o, 1.0) for o in occ_a))) if not restricted else int(round(sum(occ_a) / 2))
    nb = int(round(sum(m.get("occ", 0.0) for m in beta))) if beta else na
    if restricted:
        nel = int(round(sum(occ_a)))
        na, nb = (nel + 1) // 2, nel // 2
    wf = Wavefunction(nums, coords_b, shells, nbf, C, np.array([m.get("e", 0.0) for m in alpha]),
                      np.array([m["c"] for m in beta]) * flip if beta else None,
                      np.array([m.get("e", 0.0) for m in beta]) if beta else None,
                      na, nb, 0, (na - nb) + 1, title=title, route="Molden file", source=path)
    wf.cart_order = {4: MOLDEN_G_CART}
    wf.raw_primitives = orca                         # ORCA: coefficients include the primitive normalization
    conv = convention or "individual"
    _apply_convention(wf, conv, beta)
    if convention is None and not orca:
        wf = _detect_convention(path, wf, beta, any(s_.l >= 2 and not s_.pure for s_ in shells))
    st.notes.append(f"Molden conventions: {wf.molden_convention}" + (", ORCA" if orca else ""))
    return st, wf


class _Hdr:
    def __init__(self, a, b, name, rest):
        self._a, self._b, self._g = a, b, (None, name, rest)

    def start(self):
        return self._a

    def end(self):
        return self._b

    def group(self, i):
        return self._g[i]


def _molden_headers(text):
    """[Section] lines of a Molden file (lines starting with '['), found with str.find (fast)."""
    out, pos = [], 0
    while True:
        if pos == 0 and text.lstrip(" \t").startswith("["):
            q = text.index("[")
        else:
            q = text.find("\n[", pos)
            if q < 0:
                break
            q += 1
        e = text.find("\n", q)
        e = len(text) if e < 0 else e
        line = text[q:e]
        m = re.match(r"\[([^\]]+)\](.*)", line)
        if m:
            out.append(_Hdr(q, e, m.group(1), m.group(2)))
        pos = e
        if pos >= len(text):
            break
    return out


def _mo_header_blocks(mo):
    """[(start, end)] of the key = value lines before each orbital, found by the '=' signs (fast)."""
    blocks, pos = [], 0
    while True:
        q = mo.find("=", pos)
        if q < 0:
            break
        a = mo.rfind("\n", 0, q) + 1
        b = mo.find("\n", q)
        b = len(mo) if b < 0 else b + 1
        if blocks and a <= blocks[-1][1] + 1 and not mo[blocks[-1][1]:a].strip():
            blocks[-1][1] = b
        else:
            blocks.append([a, b])
        pos = b
    return blocks


def _molden_mos(mo_text, nbf, tick=None):
    """[MO] section → list of {c, e, spin, occ}. One numpy conversion per orbital (fast for big files)."""
    out = []
    blocks = _mo_header_blocks(mo_text)
    n = len(blocks)
    for k, (a0, a1) in enumerate(blocks):
        cur = {"c": np.zeros(nbf), "spin": "alpha"}
        for l in mo_text[a0:a1].splitlines():
            if "=" not in l:
                continue
            key, v = [x.strip() for x in l.split("=", 1)]
            key = key.lower()
            try:
                if key == "ene":
                    cur["e"] = float(v.replace("D", "E"))
                elif key == "spin":
                    cur["spin"] = v.lower()
                elif key == "occup":
                    cur["occ"] = float(v.replace("D", "E"))
            except ValueError:
                pass
        body = mo_text[a1:blocks[k + 1][0] if k + 1 < n else len(mo_text)]
        if "D" in body or "d" in body:
            body = body.replace("D", "E").replace("d", "e")
        a = np.fromstring(body, sep=" ") if body.strip() else np.zeros(0)
        if a.size >= 2:
            a = a[:a.size // 2 * 2].reshape(-1, 2)
            idx = a[:, 0].astype(int) - 1
            ok = (idx >= 0) & (idx < nbf)
            cur["c"][idx[ok]] = a[ok, 1]
        out.append(cur)
        if tick is not None and k % 200 == 0:
            tick(0.35 + 0.6 * k / max(1, n))
    return out


_CART_FACTORS = {   # MO-coefficient factors relative to individually normalized functions
    "psi4old": {2: [1] * 3 + [3] * 3, 3: [1] * 3 + [5] * 6 + [15], 4: [1] * 3 + [7] * 6 + [35 / 3] * 3 + [35] * 3},
    "turbomole": {2: [1 / 3] * 6, 3: [1 / 15] * 10, 4: [1 / 105] * 15},
    "cfour": {2: [1 / 3] * 3 + [1] * 3, 3: [1 / 15] * 3 + [1 / 3] * 6 + [1], 4: [1 / 105] * 3 + [1 / 15] * 6 +
              [1 / 9] * 3 + [1 / 3] * 3},
}


def _apply_convention(wf, conv, beta):
    from .volume import nfunc
    wf.molden_convention = conv
    wf.cart_axis_norm = conv == "axis"
    if conv in _CART_FACTORS:
        f = []
        for sh in wf.shells:
            n = nfunc(sh)
            fac = _CART_FACTORS[conv].get(sh.l) if not sh.pure else None
            f.append(np.sqrt(fac) if fac is not None and len(fac) == n else np.ones(n))
        f = np.concatenate(f)
        wf.mo_a = wf.mo_a / f
        if wf.mo_b is not None:
            wf.mo_b = wf.mo_b / f
        wf._undo = f
    return wf


def _raw_primitives(shells):
    """True if the contraction coefficients already contain the primitive normalization: then the
    contracted s functions are normalized only when read that way (exact test, no grid)."""
    from .volume import _poly_norm
    votes = []
    for sh in shells:
        if sh.l != 0 or len(sh.exps) < 2:
            continue
        prim = (2 * sh.exps / math.pi) ** 0.75
        poly = (((0, 0, 0), 1.0),)
        n_std = _poly_norm(poly, sh.exps, sh.coefs * prim)
        n_raw = _poly_norm(poly, sh.exps, sh.coefs)
        votes.append((abs(n_raw - 1) < 0.02) - (abs(n_std - 1) < 0.02))
    return sum(votes) > 0


def _detect_convention(path, wf, beta, cartesian):
    """Programs write Molden files differently (PSI4, Turbomole, CFOUR, …)."""
    import copy
    from .volume import Evaluator, auto_grid, nfunc
    raw = _raw_primitives(wf.shells)
    base_a = wf.mo_a * getattr(wf, "_undo", 1.0)
    base_b = None if wf.mo_b is None else wf.mo_b * getattr(wf, "_undo", 1.0)
    best = (0.0, "individual")
    if cartesian:
        # orbitals with the most Cartesian d/f/g character are the ones that tell the conventions apart
        mask = np.concatenate([np.full(nfunc(sh), sh.l >= 2 and not sh.pure) for sh in wf.shells])
        nmo = max(1, min(len(base_a), wf.n_alpha))            # occupied: compact, integrate accurately
        weight = (base_a[:nmo, mask] ** 2).sum(axis=1)
        k = list(np.argsort(-weight)[:4])
        if weight.max() < 0.01:                                # e.g. a single atom: use virtual orbitals
            wv = (base_a[nmo:, mask] ** 2).sum(axis=1)
            k = [nmo + i for i in np.argsort(-wv)[:3]]
        g, _ = auto_grid(wf.coords, margin=7.0, spacing=0.16, max_points=1_200_000)
        best = None
        for conv in ("individual", "turbomole", "psi4old", "cfour", "axis"):
            w = copy.copy(wf)
            w.mo_a, w.mo_b, w.raw_primitives = base_a.copy(), None, raw
            _apply_convention(w, conv, False)
            F = Evaluator(w).fields(g, [(str(i), "mo", w.mo_a[i]) for i in k])
            err = sum(abs(math.log(max(1e-6, float((F[str(i)] ** 2).sum() * g.dv)))) for i in k)
            if best is None or err < best[0]:
                best = (err, conv)
    w = copy.copy(wf)
    w.mo_a, w.mo_b, w.raw_primitives = base_a, base_b, raw
    _apply_convention(w, best[1], beta)
    w.molden_convention = best[1] + (" (primitive normalization in the coefficients)" if raw else "")
    return w


def _sign_fix(shells, orca):
    """ORCA writes pure f / g functions with |m| = 3, 4 with the opposite sign (as iodata documents)."""
    from .volume import nfunc
    out = []
    for sh in shells:
        n = nfunc(sh)
        f = np.ones(n)
        if orca and sh.pure and sh.l >= 3:
            for k in range(n):                       # order m = 0, +1, -1, +2, -2, +3, -3, +4, -4, …
                if (k + 1) // 2 in (3, 4):
                    f[k] = -1.0
        out.append(f)
    return np.concatenate(out) if out else np.ones(0)


# ======================================================================================
def kind_of(path):
    low = path.lower()
    base = os.path.basename(low)
    if low.endswith((".gjf", ".com", ".gau", ".gjc")):
        return "gaussian_input"
    if low.endswith(".inp"):
        return "orca_input"
    if low.endswith((".molden", ".molf", ".molden.input", ".mold")) or base.endswith("molden.input"):
        return "molden"
    if base == "coord" or low.endswith(".coord") or low.endswith(".tmol"):
        return "turbomole"
    if low.endswith(".xyz"):
        return "xyz"
    return None


def read(path):
    k = kind_of(path)
    if k == "gaussian_input":
        return read_gaussian_input(path), None
    if k == "orca_input":
        return read_orca_input(path), None
    if k == "molden":
        return read_molden(path)
    if k == "turbomole":
        return read_turbomole(path), None
    if k == "xyz":
        return read_xyz(path), None
    raise ValueError("Unknown file type")
