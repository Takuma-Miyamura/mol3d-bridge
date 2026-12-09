"""
Volumetric data – no GUI code here.

* Gaussian cube files (.cube / .cub; one field or several MOs) – also what RunEDDB, cubegen,
  orca_plot and Multiwfn write.
* Gaussian formatted checkpoint files (.fchk / .fch): orbitals, total and spin density computed on a
  grid from the basis set and the MO coefficients (s … h shells, Cartesian or spherical).
* Isosurfaces (marching tetrahedra) as triangle lists in Å.
"""
from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np

BOHR = 0.529177210903          # Å
SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As "
           "Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb "
           "Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn").split()


# ======================================================================================
# grids and cube files
# ======================================================================================
@dataclass
class Grid:
    origin: np.ndarray            # (3,) bohr
    axes: np.ndarray              # (3, 3) bohr: step vectors along i, j, k
    shape: tuple                  # (ni, nj, nk)

    def points(self, i0=0, i1=None):
        """Cartesian coordinates (bohr) of slabs i0..i1 (k fastest, like cube files)."""
        ni, nj, nk = self.shape
        i1 = ni if i1 is None else i1
        I, J, K = np.meshgrid(np.arange(i0, i1), np.arange(nj), np.arange(nk), indexing="ij")
        idx = np.stack([I.ravel(), J.ravel(), K.ravel()], axis=1).astype(float)
        return self.origin + idx @ self.axes

    @property
    def size(self):
        return int(np.prod(self.shape))

    @property
    def dv(self):
        return abs(float(np.linalg.det(self.axes)))


@dataclass
class Volume:
    """Atoms + one or more scalar fields on the same grid."""
    numbers: list                  # atomic numbers
    coords: np.ndarray             # (n, 3) bohr
    grid: Grid
    fields: dict = field(default_factory=dict)       # label -> (ni, nj, nk) array
    kinds: dict = field(default_factory=dict)        # label -> "orbital" | "density"
    title: str = ""
    source: str = ""

    @property
    def symbols(self):
        return [SYMBOLS[z] if 0 < z < len(SYMBOLS) else "X" for z in self.numbers]

    def xyz(self):
        c = self.coords * BOHR
        return f"{len(self.numbers)}\n{self.title}\n" + "".join(
            f"{s:<2} {x:14.8f} {y:14.8f} {z:14.8f}\n" for s, (x, y, z) in zip(self.symbols, c))


def guess_kind(label, values):
    lab = label.lower()
    if "density" in lab or "eddb" in lab or "elf" in lab or "esp" in lab:
        return "density"
    if lab.startswith("mo") or "orbital" in lab or "homo" in lab or "lumo" in lab:
        return "orbital"
    v = values.ravel()
    neg = float(np.abs(v[v < 0]).sum()) if (v < 0).any() else 0.0
    pos = float(v[v > 0].sum()) if (v > 0).any() else 0.0
    return "orbital" if neg > 0.05 * max(pos, 1e-30) else "density"


def read_cube(path) -> Volume:
    with open(path, encoding="utf-8", errors="replace") as fh:
        title = fh.readline().strip()
        comment = fh.readline().strip()
        p = fh.readline().split()
        nat = int(p[0])
        origin = np.array([float(x) for x in p[1:4]])
        nval = int(p[4]) if len(p) > 4 else 1
        axes, shape = np.zeros((3, 3)), []
        for d in range(3):
            q = fh.readline().split()
            n = int(q[0])
            v = np.array([float(x) for x in q[1:4]])
            if n < 0:                       # negative count = Å units
                n, v = -n, v / BOHR
            shape.append(n)
            axes[d] = v
        numbers, coords = [], []
        for _ in range(abs(nat)):
            q = fh.readline().split()
            numbers.append(int(float(q[0])))
            coords.append([float(x) for x in q[2:5]])
        mos = []
        if nat < 0:                         # an MO list follows: n, id1, id2 ...
            toks = fh.readline().split()
            n = int(toks[0])
            ids = [int(t) for t in toks[1:]]
            while len(ids) < n:
                ids += [int(t) for t in fh.readline().split()]
            mos = ids[:n]
        data = np.array(fh.read().replace("D", "E").split(), dtype=float)
    if axes[0, 0] < 0 or any(s <= 0 for s in shape):
        raise ValueError("The cube file header is not valid.")
    ngrid = int(np.prod(shape))
    nf = len(mos) if mos else max(1, nval)
    if data.size < ngrid * nf:
        raise ValueError(f"The cube file is incomplete ({data.size} of {ngrid * nf} values).")
    data = data[:ngrid * nf].reshape(ngrid, nf)
    vol = Volume(numbers, np.array(coords, float), Grid(origin, axes, tuple(shape)), title=title,
                 source=path)
    base = os.path.splitext(os.path.basename(path))[0]
    for k in range(nf):
        if mos:
            label = f"MO {mos[k]}"
        else:
            label = (comment or title or base)[:60] if nf == 1 else f"field {k + 1}"
            if "eddb" in base.lower() and nf == 1:
                label = f"EDDB ({base})"
        arr = data[:, k].reshape(shape)
        vol.fields[label] = arr
        vol.kinds[label] = "orbital" if mos else guess_kind(label + " " + comment, arr)
    return vol


def write_cube(path, vol: Volume, label, comment=""):
    g = vol.grid
    arr = vol.fields[label]
    with open(path, "w", newline="\n") as fh:
        fh.write(f"{vol.title or 'Mol3D Bridge'}\n{comment or label}\n")
        fh.write(f"{len(vol.numbers):5d}{g.origin[0]:12.6f}{g.origin[1]:12.6f}{g.origin[2]:12.6f}\n")
        for d in range(3):
            fh.write(f"{g.shape[d]:5d}{g.axes[d, 0]:12.6f}{g.axes[d, 1]:12.6f}{g.axes[d, 2]:12.6f}\n")
        for z, (x, y, w) in zip(vol.numbers, vol.coords):
            fh.write(f"{z:5d}{float(z):12.6f}{x:12.6f}{y:12.6f}{w:12.6f}\n")
        flat = arr.reshape(-1, g.shape[2])
        for row in flat:
            for s in range(0, len(row), 6):
                fh.write("".join(f"{v:13.5E}" for v in row[s:s + 6]) + "\n")


# ======================================================================================
# formatted checkpoint files
# ======================================================================================
_NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[Ee][-+]?\d+)?")


def _fchk_sections(path):
    out = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = fh.read().splitlines()
    out["_title"] = lines[0].strip() if lines else ""
    out["_route"] = lines[1].strip() if len(lines) > 1 else ""
    i = 2
    head = re.compile(r"^(\S.{0,40}?)\s+([IRC])\s+(N=)?\s*(\S+)\s*$")
    while i < len(lines):
        m = head.match(lines[i])
        if not m:
            i += 1
            continue
        name, typ, arr, val = m.group(1).strip(), m.group(2), m.group(3), m.group(4)
        if not arr:
            out[name] = int(val) if typ == "I" else (float(val) if typ == "R" else val)
            i += 1
            continue
        n = int(val)
        vals = []
        i += 1
        if typ == "C":
            while i < len(lines) and not head.match(lines[i]):
                vals.append(lines[i])
                i += 1
            out[name] = "".join(vals)
            continue
        per = 6 if typ == "I" else 5
        nl = -(-n // per)                       # fixed format: 6I12 / 5E16.8 per line
        blk = lines[i:i + nl]
        try:                                     # fast path: one split + one numpy conversion
            arr = np.array(" ".join(blk).replace("D", "E").split(), dtype=float if typ == "R" else np.int64)
            if len(arr) == n:
                out[name] = arr if typ == "R" else arr.astype(int)
                i += nl
                continue
        except ValueError:
            pass
        while len(vals) < n and i < len(lines):
            if typ == "I":
                vals += [int(x) for x in lines[i].split()]
            else:                                # numbers can run together: 1.13E+00-3.46E-118
                vals += [float(x) for x in _NUM.findall(lines[i].replace("D", "E"))]
            i += 1
        out[name] = np.array(vals[:n], dtype=int if typ == "I" else float)
    return out


@dataclass
class Shell:
    atom: int
    l: int
    pure: bool
    exps: np.ndarray
    coefs: np.ndarray
    center: np.ndarray


@dataclass
class Wavefunction:
    numbers: list
    coords: np.ndarray                     # bohr
    shells: list
    nbf: int
    mo_a: np.ndarray                       # (nmo, nbf)
    e_a: np.ndarray                        # Eh
    mo_b: np.ndarray | None = None
    e_b: np.ndarray | None = None
    n_alpha: int = 0
    n_beta: int = 0
    charge: int = 0
    mult: int = 1
    P_total: np.ndarray | None = None      # (nbf, nbf) SCF density in the AO basis
    P_spin: np.ndarray | None = None
    title: str = ""
    route: str = ""
    source: str = ""
    cart_axis_norm: bool = False           # Molden: all Cartesian functions normalized like x^l
    cart_order: dict = field(default_factory=dict)   # l -> Cartesian component order (if not Gaussian's)
    raw_primitives: bool = False           # contraction coefficients already include primitive normalization

    @property
    def restricted(self):
        return self.mo_b is None

    @property
    def homo(self):
        return self.n_alpha - 1

    def mo_label(self, k, spin="a"):
        h = (self.n_alpha if spin == "a" else self.n_beta) - 1
        d = k - h if k <= h else k - h - 1
        base = "HOMO" if k <= h else "LUMO"
        return base if d == 0 else f"{base}{d:+d}"


def read_fchk(path) -> Wavefunction:
    s = _fchk_sections(path)
    need = ("Atomic numbers", "Current cartesian coordinates", "Shell types", "Number of primitives per shell",
            "Shell to atom map", "Primitive exponents", "Contraction coefficients", "Alpha MO coefficients")
    miss = [k for k in need if k not in s]
    if miss:
        raise ValueError("This .fchk file has no " + miss[0].lower() + " – it cannot be used for orbitals.")
    numbers = [int(z) for z in s["Atomic numbers"]]
    coords = np.asarray(s["Current cartesian coordinates"], float).reshape(-1, 3)
    types, nprim, amap = s["Shell types"], s["Number of primitives per shell"], s["Shell to atom map"]
    exps, cc = s["Primitive exponents"], s["Contraction coefficients"]
    psp = s.get("P(S=P) Contraction coefficients")
    shells, p = [], 0
    for t, n, a in zip(types, nprim, amap):
        e = np.asarray(exps[p:p + n], float)
        c = np.asarray(cc[p:p + n], float)
        ctr = coords[a - 1]
        if t == -1:                               # SP shell
            shells.append(Shell(a - 1, 0, False, e, c, ctr))
            shells.append(Shell(a - 1, 1, False, e, np.asarray(psp[p:p + n], float), ctr))
        else:
            shells.append(Shell(a - 1, abs(int(t)), t < -1, e, c, ctr))
        p += n
    nbf = sum(nfunc(sh) for sh in shells)
    mo_a = np.asarray(s["Alpha MO coefficients"], float).reshape(-1, nbf)
    e_a = np.asarray(s.get("Alpha Orbital Energies", np.zeros(len(mo_a))), float)
    mo_b = e_b = None
    if "Beta MO coefficients" in s:
        mo_b = np.asarray(s["Beta MO coefficients"], float).reshape(-1, nbf)
        e_b = np.asarray(s.get("Beta Orbital Energies", np.zeros(len(mo_b))), float)

    def tri(name):
        if name not in s:
            return None
        v = np.asarray(s[name], float)
        P = np.zeros((nbf, nbf))
        P[np.tril_indices(nbf)] = v[:nbf * (nbf + 1) // 2]
        return P + np.tril(P, -1).T

    return Wavefunction(numbers, coords, shells, nbf, mo_a, e_a, mo_b, e_b,
                        int(s.get("Number of alpha electrons", 0)), int(s.get("Number of beta electrons", 0)),
                        int(s.get("Charge", 0)), int(s.get("Multiplicity", 1)),
                        tri("Total SCF Density"), tri("Spin SCF Density"), s["_title"], s["_route"], path)


# --------------------------------------------------------------------------------------
# basis functions
# --------------------------------------------------------------------------------------
def cart_order(l):
    """Gaussian's order of Cartesian components."""
    fixed = {0: [(0, 0, 0)], 1: [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
             2: [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)],
             3: [(3, 0, 0), (0, 3, 0), (0, 0, 3), (1, 2, 0), (2, 1, 0), (2, 0, 1), (1, 0, 2), (0, 1, 2),
                 (0, 2, 1), (1, 1, 1)]}
    if l in fixed:
        return fixed[l]
    out = []                                   # l >= 4: zzzz, yzzz, yyzz, ..., xxxx
    for lx in range(l + 1):
        for ly in range(l - lx + 1):
            out.append((lx, ly, l - lx - ly))
    out.sort(key=lambda t: (t[0], t[1]))
    return out


def nfunc(sh):
    return 2 * sh.l + 1 if sh.pure else (sh.l + 1) * (sh.l + 2) // 2


@lru_cache(maxsize=None)
def solid_harmonics(l):
    """Real regular solid harmonics as polynomials {(lx,ly,lz): coef}, in Gaussian order m = 0, +1, -1, …"""
    S = {(0, 0): {(0, 0, 0): 1.0}}

    def add(a, b, f=1.0):
        out = dict(a)
        for k, v in b.items():
            out[k] = out.get(k, 0.0) + f * v
        return out

    def mul(poly, axis, f=1.0):
        out = {}
        for (x, y, z), v in poly.items():
            k = (x + (axis == 0), y + (axis == 1), z + (axis == 2))
            out[k] = out.get(k, 0.0) + f * v
        return out

    def r2(poly):
        return add(add(mul(mul(poly, 0), 0), mul(mul(poly, 1), 1)), mul(mul(poly, 2), 2))

    for L in range(l):
        d = 1 if L == 0 else 0
        f = math.sqrt(2 ** d * (2 * L + 1) / (2 * L + 2))
        S[(L + 1, L + 1)] = {k: f * v for k, v in add(mul(S[(L, L)], 0), mul(S[(L, -L)], 1, -1.0) if L else {}).items()}
        S[(L + 1, -L - 1)] = {k: f * v for k, v in add(mul(S[(L, L)], 1), mul(S[(L, -L)], 0) if L else {}).items()}
        for m in range(-L, L + 1):
            a = mul(S[(L, m)], 2, (2 * L + 1))
            if L > 0 and abs(m) <= L - 1:
                a = add(a, r2(S[(L - 1, m)]), -math.sqrt((L + m) * (L - m)))
            S[(L + 1, m)] = {k: v / math.sqrt((L + m + 1) * (L - m + 1)) for k, v in a.items()}
    order = [0] + [s * m for m in range(1, l + 1) for s in (1, -1)]
    return tuple(tuple(sorted((k, v) for k, v in S[(l, m)].items() if abs(v) > 1e-14)) for m in order)


def _dfact(n):
    return 1.0 if n <= 0 else float(np.prod(np.arange(n, 0, -2)))


def _gauss_moment(n, b):
    """∫ x^n exp(-b x²) dx."""
    if n % 2:
        return 0.0
    return _dfact(n - 1) / (2 * b) ** (n // 2) * math.sqrt(math.pi / b)


def _poly_norm(poly, exps, coefs):
    """Norm of Σ_k c_k P(r) exp(-a_k r²) (P a homogeneous polynomial)."""
    tot = 0.0
    items = list(poly)
    for (k1, v1) in items:
        for (k2, v2) in items:
            n = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])
            if any(x % 2 for x in n):
                continue
            for a, ca in zip(exps, coefs):
                for b, cb in zip(exps, coefs):
                    g = a + b
                    tot += v1 * v2 * ca * cb * _gauss_moment(n[0], g) * _gauss_moment(n[1], g) * _gauss_moment(n[2], g)
    return math.sqrt(tot)


def shell_functions(sh: Shell, axis_norm=False, order=None, raw=False):
    """[(polynomial, contraction coefs with primitive normalization, overall factor)] in fchk order."""
    l = sh.l
    # normalized primitives of x^l type, then the contraction renormalized for that component
    prim = np.array([(2 * a / math.pi) ** 0.75 * (4 * a) ** (l / 2) / math.sqrt(_dfact(2 * l - 1)) for a in sh.exps])
    c = sh.coefs * (1.0 if raw else prim)
    if sh.pure and l >= 2:
        polys = [tuple(p) for p in solid_harmonics(l)]
    else:
        polys = [(((lx, ly, lz), 1.0),) for lx, ly, lz in ((order or {}).get(l) or cart_order(l))]
    if axis_norm and not (sh.pure and l >= 2):
        n0 = 1.0 / _poly_norm(((( l, 0, 0), 1.0),), sh.exps, c)
        return [(poly, c, n0) for poly in polys]
    return [(poly, c, 1.0 / _poly_norm(poly, sh.exps, c)) for poly in polys]


class Evaluator:
    """Evaluates basis functions / MOs / densities on a regular grid, slab by slab, with screening."""

    def __init__(self, wf: Wavefunction, thresh=1e-8):
        self.wf = wf
        self.funcs = []                    # (shell, poly, coefs, norm, bf index)
        self.cut = []                      # per function: cutoff radius² (bohr²)
        k = 0
        for sh in wf.shells:
            for poly, c, nrm in shell_functions(sh, getattr(wf, "cart_axis_norm", False), getattr(wf, "cart_order", None),
                                                getattr(wf, "raw_primitives", False)):
                self.funcs.append((sh, poly, c, nrm, k))
                amin = float(sh.exps.min())
                cmax = float(np.abs(c).max() * nrm) or 1.0
                # radius where |c| r^l exp(-a r²) drops below thresh (generous for diffuse shells)
                r2 = max(1.0, (math.log(cmax / thresh) + sh.l * 3.0) / amin)
                self.cut.append(r2)
                k += 1
        self.cut = np.array(self.cut)
        assert k == wf.nbf, f"basis has {k} functions, the file says {wf.nbf}"

    def ao(self, pts):
        """(npts, nbf) values of all basis functions."""
        out = np.zeros((len(pts), self.wf.nbf))
        cache = {}
        lo, hi = pts.min(axis=0), pts.max(axis=0)
        for (sh, poly, c, nrm, k), r2c in zip(self.funcs, self.cut):
            # box screening of the whole block
            dbox = np.maximum(0, np.maximum(lo - sh.center, sh.center - hi))
            if float(dbox @ dbox) > r2c:
                continue
            key = id(sh)
            if key not in cache:
                d = pts - sh.center
                rr = np.einsum("ij,ij->i", d, d)
                rad = np.zeros(len(pts))
                m = rr < r2c
                if m.any():
                    rad[m] = np.exp(-np.outer(rr[m], sh.exps)) @ c
                cache = {key: (d, rad)}
            d, rad = cache[key]
            val = np.zeros(len(pts))
            for (lx, ly, lz), v in poly:
                t = v
                if lx:
                    t = t * d[:, 0] ** lx
                if ly:
                    t = t * d[:, 1] ** ly
                if lz:
                    t = t * d[:, 2] ** lz
                val = val + t
            out[:, k] = val * rad * nrm
        return out

    def fields(self, grid: Grid, jobs, progress=None, cancel=None, chunk=None, method="auto"):
        """jobs: list of (label, kind, data): kind 'mo' (coef vector) | 'density' (matrix P).
        Returns {label: (ni, nj, nk) array}.
        method 'separable' (axis-aligned grids): Gaussians factorise along x, y, z, so a shell is three
        1-D tables and one matrix product – no exp() on the 3-D grid (≈10–60× faster). 'points': the
        general point-by-point evaluation (any grid)."""
        if method != "points" and _axis_aligned(grid):
            return self._fields_separable(grid, jobs, progress, cancel)
        return self._fields_points(grid, jobs, progress, cancel, chunk)

    # ------------------------------------------------------------------ separable evaluation
    def _shell_groups(self):
        """Per shell: (shell, contraction, [(poly, norm, bf index)], cutoff r²)."""
        if getattr(self, "_groups", None) is None:
            groups, cur = [], None
            for (sh, poly, c, nrm, k), r2 in zip(self.funcs, self.cut):
                if cur is None or cur[0] is not sh:
                    cur = [sh, c, [], 0.0]
                    groups.append(cur)
                cur[2].append((poly, nrm, k))
                cur[3] = max(cur[3], r2)
            self._groups = groups
        return self._groups

    def _fields_separable(self, grid, jobs, progress=None, cancel=None):
        ni, nj, nk = grid.shape
        h = np.diag(grid.axes)
        ax = [grid.origin[d] + h[d] * np.arange(n) for d, n in enumerate(grid.shape)]
        mos = [(lab, np.asarray(v, float)) for lab, kind, v in jobs if kind == "mo"]
        dens = []                                  # density P = U w Uᵀ → Σ w ψ²  (ψ: "natural orbitals")
        for lab, kind, P in jobs:
            if kind == "density":
                w, U = np.linalg.eigh((np.asarray(P) + np.asarray(P).T) / 2)
                keep = np.abs(w) > 1e-9 * max(1.0, np.abs(w).max())
                dens.append((lab, w[keep], U[:, keep].T))
        rows = [v for _, v in mos] + [u for _, _, U in dens for u in U]
        out = {lab: np.zeros(grid.shape) for lab, _, _ in jobs}
        if not rows:
            return out
        Ctot = np.array(rows)                      # (K, nbf)
        batch = max(1, int(3e8 // (8 * grid.size)))  # orbitals evaluated together (≤ ~300 MB)
        done, total = 0, len(Ctot)
        for b0 in range(0, total, batch):
            C = Ctot[b0:b0 + batch]
            F = self._separable_block(C, ax, grid.shape, cancel,
                                      progress and (lambda f: progress((done + f * len(C)) / total)))
            for r in range(len(C)):
                g = b0 + r
                if g < len(mos):
                    out[mos[g][0]] = F[r]
                else:
                    g -= len(mos)
                    for lab, w, U in dens:
                        if g < len(w):
                            out[lab] += w[g] * F[r] ** 2
                            break
                        g -= len(w)
            done += len(C)
        if progress:
            progress(1.0)
        return out

    def _separable_block(self, C, ax, shape, cancel=None, progress=None):
        K = len(C)
        F = np.zeros((K,) + tuple(shape))
        groups = self._shell_groups()
        for gi, (sh, c, funcs, r2c) in enumerate(groups):
            if cancel and cancel():
                raise InterruptedError
            W = np.zeros((K, sh.l + 1, sh.l + 1, sh.l + 1))
            for poly, nrm, k in funcs:
                ck = C[:, k] * nrm
                if not ck.any():
                    continue
                for (lx, ly, lz), v in poly:
                    W[:, lx, ly, lz] += ck * v
            if not W.any():
                continue
            r = math.sqrt(r2c)
            sl, T = [], []
            for d in range(3):
                x = ax[d]
                i0 = int(np.searchsorted(x, sh.center[d] - r))
                i1 = int(np.searchsorted(x, sh.center[d] + r))
                if i1 <= i0:
                    break
                dx = x[i0:i1] - sh.center[d]
                E = np.exp(-np.outer(sh.exps, dx * dx))                     # (P, n)
                pw = dx[None, :] ** np.arange(sh.l + 1)[:, None]            # (l+1, n)
                T.append(E[:, None, :] * pw[None, :, :])                    # (P, l+1, n)
                sl.append(slice(i0, i1))
            if len(T) < 3:
                continue
            X, Y, Z = T
            A = np.einsum("Kabc,pai->Kpbci", W, X * c[:, None, None], optimize=True)
            B = np.einsum("Kpbci,pbj->Kpcij", A, Y, optimize=True)
            P_, L1 = Z.shape[0], Z.shape[1]
            nx, ny, nz = X.shape[2], Y.shape[2], Z.shape[2]
            Bm = B.reshape(K, P_ * L1, nx * ny).transpose(0, 2, 1)           # (K, nx·ny, P(l+1))
            G = Bm @ Z.reshape(P_ * L1, nz)                                 # (K, nx·ny, nz)
            F[:, sl[0], sl[1], sl[2]] += G.reshape(K, nx, ny, nz)
            if progress and gi % 8 == 0:
                progress(gi / len(groups))
        return F

    def _fields_points(self, grid: Grid, jobs, progress=None, cancel=None, chunk=None):
        ni, nj, nk = grid.shape
        chunk = chunk or max(4000, int(4e6 // max(1, self.wf.nbf)))   # ≤ ~32 MB of basis-function values
        out = {lab: np.zeros(grid.size) for lab, _, _ in jobs}
        per = max(1, chunk // (nj * nk))
        mos = [(lab, vec) for lab, kind, vec in jobs if kind == "mo"]
        C = np.stack([v for _, v in mos], axis=1) if mos else None
        for i0 in range(0, ni, per):
            if cancel and cancel():
                raise InterruptedError
            i1 = min(ni, i0 + per)
            pts = grid.points(i0, i1)
            A = self.ao(pts)
            s0, s1 = i0 * nj * nk, i1 * nj * nk
            if C is not None:
                V = A @ C
                for col, (lab, _) in enumerate(mos):
                    out[lab][s0:s1] = V[:, col]
            for lab, kind, P in jobs:
                if kind == "density":
                    out[lab][s0:s1] = np.einsum("ij,ij->i", A @ P, A)
            if progress:
                progress(i1 / ni)
        return {k: v.reshape(grid.shape) for k, v in out.items()}


def _axis_aligned(grid):
    a = np.asarray(grid.axes, float)
    return np.allclose(a, np.diag(np.diag(a)), atol=1e-12 * max(1.0, np.abs(a).max())) and (np.diag(a) > 0).all()


def auto_grid(coords, margin=4.0 / BOHR, spacing=0.25, max_points=2_500_000):
    """Box around the atoms (bohr)."""
    lo, hi = coords.min(axis=0) - margin, coords.max(axis=0) + margin
    span = hi - lo
    while True:
        shape = tuple(int(math.ceil(s / spacing)) + 1 for s in span)
        if np.prod(shape) <= max_points:
            break
        spacing *= 1.1
    return Grid(lo, np.eye(3) * spacing, shape), spacing


# ======================================================================================
# isosurfaces (marching tetrahedra, vectorised)
# ======================================================================================
_CORNERS = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]])
_TETS = [(0, 5, 1, 6), (0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6)]


def _tet_table():
    """case (bit i = vertex i inside) → triangles as lists of edges (vertex pairs)."""
    table = {}
    for case in range(16):
        ins = [v for v in range(4) if case >> v & 1]
        outs = [v for v in range(4) if not case >> v & 1]
        if len(ins) in (0, 4):
            table[case] = []
        elif len(ins) == 1:
            a = ins[0]
            table[case] = [[(a, b) for b in outs]]
        elif len(ins) == 3:
            a = outs[0]
            table[case] = [[(b, a) for b in ins]]
        else:
            a, b = ins
            c, d = outs
            table[case] = [[(a, c), (a, d), (b, d)], [(a, c), (b, d), (b, c)]]
    return table


_TABLE = _tet_table()


def isosurface(values, grid: Grid, iso, step=1, grad=None, smooth=3):
    """Triangles (T, 3, 3) in Å and smooth vertex normals (T, 3, 3) from the field gradient,
    pointing towards lower values (outwards for a positive lobe)."""
    v = values[::step, ::step, ::step]
    axes = grid.axes * step
    ni, nj, nk = v.shape
    empty = np.zeros((0, 3, 3)), np.zeros((0, 3, 3))
    if min(ni, nj, nk) < 2:
        return empty
    # cubes cut by the surface: some corner above and some corner not above (separable OR / AND on bytes)
    up = v > iso
    a = up[:-1] | up[1:]
    a = a[:, :-1] | a[:, 1:]
    a = a[:, :, :-1] | a[:, :, 1:]
    b = up[:-1] & up[1:]
    b = b[:, :-1] & b[:, 1:]
    b = b[:, :, :-1] & b[:, :, 1:]
    sel = np.nonzero(a & ~b)
    c = [v[di:ni - 1 + di, dj:nj - 1 + dj, dk:nk - 1 + dk] for di, dj, dk in _CORNERS]
    if not len(sel[0]):
        return empty
    base = np.stack(sel, axis=1)                                     # (M, 3) cube indices
    vals = np.stack([cc[sel] for cc in c], axis=1)                   # (M, 8)
    idx = (base[:, None, :] + _CORNERS[None, :, :]).astype(float)    # (M, 8, 3) grid index space
    lin = (idx[..., 0] * nj + idx[..., 1]) * nk + idx[..., 2]        # (M, 8) grid point numbers
    lin = lin.astype(np.int64)
    ntot = np.int64(ni * nj * nk)
    tris, keys = [], []
    for tet in _TETS:
        tv = vals[:, tet]
        tp = idx[:, tet]
        tl = lin[:, tet]
        case = ((tv > iso) * (1 << np.arange(4))).sum(axis=1)
        for cs, tlist in _TABLE.items():
            if not tlist:
                continue
            m = case == cs
            if not m.any():
                continue
            mv, mp, ml = tv[m], tp[m], tl[m]
            for tri in tlist:
                pts, ks = [], []
                for a, b in tri:
                    va, vb = mv[:, a], mv[:, b]
                    t = ((iso - va) / np.where(vb != va, vb - va, 1e-30))[:, None]
                    pts.append(mp[:, a] + t * (mp[:, b] - mp[:, a]))
                    la, lb = ml[:, a], ml[:, b]
                    ks.append(np.minimum(la, lb) * ntot + np.maximum(la, lb))   # the grid edge = the vertex
                tris.append(np.stack(pts, axis=1))
                keys.append(np.stack(ks, axis=1))
    I = np.concatenate(tris, axis=0)                                 # (T, 3, 3) fractional indices
    K = np.concatenate(keys, axis=0)                                 # (T, 3) vertex ids
    # weld: vertices on the same grid edge are the same point (exact, no rounding)
    uk, inv = np.unique(K.ravel(), return_inverse=True)
    F = inv.reshape(-1, 3)
    Vt = np.empty((len(uk), 3))
    Vt[F.ravel()] = I.reshape(-1, 3)
    # drop triangles that collapsed (two corners on one edge – iso value exactly at a grid point)
    ok = (F[:, 0] != F[:, 1]) & (F[:, 1] != F[:, 2]) & (F[:, 0] != F[:, 2])
    F = F[ok]
    if smooth:
        Vt = _taubin(Vt, F, smooth)
    Vc = (Vt @ axes + grid.origin) * BOHR                             # Å
    T = Vc[F]
    fn = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    keep = np.einsum("ij,ij->i", fn, fn) > 1e-24
    F, T, fn = F[keep], T[keep], fn[keep]
    # smooth normals: −∇f (trilinear interpolation of the central-difference gradient), once per vertex
    if grad is None:
        grad = np.gradient(v)                                        # in index units
    g = np.stack([_trilinear(gc, Vt) for gc in grad], axis=1)
    g = g @ np.linalg.inv(axes).T                                    # index-space gradient → Cartesian
    n = -g
    ln = np.linalg.norm(n, axis=1)
    bad = ln < 1e-14
    n[~bad] /= ln[~bad, None]
    N = n[F]
    if bad.any():
        fnu = np.repeat((fn / np.linalg.norm(fn, axis=1)[:, None])[:, None, :], 3, axis=1)
        b3 = bad[F]
        N[b3] = fnu[b3]
    return T, N


def _taubin(V, F, iterations=3, lam=0.5, mu=-0.53):
    """Taubin smoothing (λ|μ) of a welded mesh – rounder silhouettes without shrinking."""
    n = len(V)
    e0 = np.concatenate([F[:, 0], F[:, 1], F[:, 2], F[:, 1], F[:, 2], F[:, 0]])
    e1 = np.concatenate([F[:, 1], F[:, 2], F[:, 0], F[:, 0], F[:, 1], F[:, 2]])
    deg = np.bincount(e0, minlength=n).astype(float)
    deg[deg == 0] = 1
    for _ in range(iterations):
        for f in (lam, mu):
            nb = np.stack([np.bincount(e0, weights=V[e1, d], minlength=n) for d in range(3)], axis=1)
            V = V + f * (nb / deg[:, None] - V)
    return V


def _smooth_mesh(I, iterations=3, lam=0.5, mu=-0.53):
    """Weld shared vertices (by rounding), then Taubin smoothing – for triangle soups."""
    T = I.shape[0]
    flat = I.reshape(-1, 3)
    key = np.round(flat * 1e4).astype(np.int64)
    uniq, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.ravel()
    V = np.zeros((len(uniq), 3))
    cnt = np.bincount(inv, minlength=len(uniq)).astype(float)
    for d in range(3):
        V[:, d] = np.bincount(inv, weights=flat[:, d], minlength=len(uniq)) / cnt
    F = inv.reshape(T, 3)
    return _taubin(V, F, iterations, lam, mu)[F]


def _trilinear(a, p):
    ni, nj, nk = a.shape
    p = np.clip(p, 0, [ni - 1.000001, nj - 1.000001, nk - 1.000001])
    i0 = np.floor(p).astype(int)
    f = p - i0
    i, j, k = i0[:, 0], i0[:, 1], i0[:, 2]
    fx, fy, fz = f[:, 0], f[:, 1], f[:, 2]
    c00 = a[i, j, k] * (1 - fx) + a[i + 1, j, k] * fx
    c10 = a[i, j + 1, k] * (1 - fx) + a[i + 1, j + 1, k] * fx
    c01 = a[i, j, k + 1] * (1 - fx) + a[i + 1, j, k + 1] * fx
    c11 = a[i, j + 1, k + 1] * (1 - fx) + a[i + 1, j + 1, k + 1] * fx
    return (c00 * (1 - fy) + c10 * fy) * (1 - fz) + (c01 * (1 - fy) + c11 * fy) * fz


def iso_for_fraction(values, dv, fraction=0.9, signed=False):
    """Iso value that encloses `fraction` of ∫|ψ|² (orbitals) or of ∫ρ (densities)."""
    w = values.ravel() ** 2 if signed else np.clip(values.ravel(), 0, None)
    a = np.abs(values.ravel())
    order = np.argsort(-a)
    cum = np.cumsum(w[order]) * dv
    tot = cum[-1] if len(cum) else 0
    if tot <= 0:
        return 0.02
    k = int(np.searchsorted(cum, fraction * tot))
    return float(a[order[min(k, len(order) - 1)]])
