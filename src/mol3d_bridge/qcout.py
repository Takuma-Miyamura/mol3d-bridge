"""
Read ORCA (4–6) and Gaussian (09/16) output files – no GUI code here.

What is read: every geometry (optimization / scan steps), energies and convergence per step,
final energy, thermochemistry, harmonic frequencies with IR intensities and normal modes,
excited states (TDDFT/CIS/TDA) with their main configurations, absorption (f) and CD (R, length
and velocity) tables, and the orbital energies.
"""
from __future__ import annotations

import os
import re
from dataclasses import dataclass, field

import numpy as np

HARTREE_EV = 27.211386245988
EV_CM = 8065.543937
HC_EV_NM = 1239.841984

SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As "
           "Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb "
           "Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk "
           "Cf Es Fm Md No Lr").split()
FLOAT = re.compile(r"-?\d+\.\d+(?:[EeDd][-+]?\d+)?")


@dataclass
class Frame:
    coords: np.ndarray                 # (n, 3) Å
    energy: float | None = None        # Eh
    max_force: float | None = None     # Eh/bohr (or Eh/bohr equivalent printed by the program)
    rms_force: float | None = None
    converged: bool = False            # last step of an optimization (or of a scan point)


@dataclass
class Vibration:
    freq: float                        # cm-1, negative = imaginary
    ir: float | None = None            # km/mol
    mode: np.ndarray | None = None     # (n, 3) displacement
    sym: str = ""


@dataclass
class ExcitedState:
    n: int
    ev: float
    mult: int = 1
    label: str = ""                    # e.g. Singlet-BU, 1-1Bu
    f: float | None = None
    r_len: float | None = None         # 1e-40 cgs
    r_vel: float | None = None
    conf: list = field(default_factory=list)   # (from_mo, to_mo, weight 0..1, spin 'a'|'b')

    @property
    def nm(self):
        return HC_EV_NM / self.ev if self.ev > 0 else float("nan")


@dataclass
class QCResult:
    path: str
    program: str                       # ORCA | Gaussian
    version: str = ""
    method: str = ""                   # keywords / route
    symbols: list = field(default_factory=list)
    charge: int = 0
    mult: int = 1
    frames: list = field(default_factory=list)
    vibrations: list = field(default_factory=list)
    states: list = field(default_factory=list)
    mos: dict = field(default_factory=dict)    # spin 'a'/'b' -> list of (index 0-based, occ, eV)
    thermo: dict = field(default_factory=dict)  # label -> Eh
    normal: bool = False               # terminated normally
    spectra: dict = field(default_factory=dict)  # 'abs_len','abs_vel','cd_len','cd_vel' -> {state n: value}
    warnings: list = field(default_factory=list)
    scan: dict | None = None           # scanned coordinate when known in advance (live xtb scan)

    @property
    def name(self):
        return os.path.splitext(os.path.basename(self.path))[0]

    @property
    def final_energy(self):
        for fr in reversed(self.frames):
            if fr.energy is not None:
                return fr.energy
        return None

    @property
    def n_imag(self):
        return sum(1 for v in self.vibrations if v.freq < 0)

    def homo(self, spin="a"):
        occ = [i for i, o, _ in self.mos.get(spin, []) if o > 0.5]
        return max(occ) if occ else None

    def xyz(self, k=-1, comment=""):
        c = self.frames[k].coords
        lines = [str(len(self.symbols)), comment or self.name]
        lines += [f"{s:<2} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(self.symbols, c)]
        return "\n".join(lines) + "\n"

    def kind(self):
        """Short description of what the calculation was."""
        parts = []
        nf = len(self.frames)
        if nf > 2:
            parts.append(f"optimization ({nf} steps)" if not self.scan_points() else
                         f"scan ({len(self.scan_points())} points)")
        if self.vibrations:
            parts.append("frequencies")
        if self.states:
            parts.append(f"{len(self.states)} excited states")
        return ", ".join(parts) or "single point"

    def scan_points(self):
        conv = [k for k, f in enumerate(self.frames) if f.converged]
        return conv if len(conv) > 1 else []


_SCAN_KIND = {"B": "bond", "R": "bond", "A": "angle", "D": "dihedral"}


def scan_coordinate(path):
    """What a scan changes: dict(kind='bond'|'angle'|'dihedral', atoms=[0-based …]) from the Gaussian
    ModRedundant section or ORCA's %geom Scan; or dict(kind='parameter', name='D7', values=[…]) for an ORCA
    parameter scan (%paras). None if not found. With several scanned coordinates: the first one."""
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            text = fh.read()
    except OSError:
        return None
    m = re.search(r"The following ModRedundant input section has been read:\n((?:[^\n]*\S[^\n]*\n)+)", text)
    if m:
        for line in m.group(1).splitlines():
            f = line.split()
            if len(f) >= 3 and f[0].upper() in _SCAN_KIND and "S" in [x.upper() for x in f[1:]]:
                n = {"bond": 2, "angle": 3, "dihedral": 4}[_SCAN_KIND[f[0].upper()]]
                try:
                    atoms = [int(x) - 1 for x in f[1:1 + n]]
                except ValueError:
                    continue
                return {"kind": _SCAN_KIND[f[0].upper()], "atoms": atoms}
    m = re.search(r"Relaxed Surface Scan.*?\n\s*(Bond|Angle|Dihedral)\s*\(([\d,\s]+)\)\s*:", text, re.S)
    if m:
        return {"kind": m.group(1).lower(), "atoms": [int(x) for x in m.group(2).replace(",", " ").split()]}
    m = re.search(r"%geom\s+Scan\s*\n?(?:\|\s*\d+>)?\s*([BAD])\s+((?:\d+\s+){1,3}\d+)\s*=", text, re.I)
    if m:
        return {"kind": _SCAN_KIND[m.group(1).upper()], "atoms": [int(x) for x in m.group(2).split()]}
    if "x T B" in text[:20000]:
        return _xtb_scan_coordinate(path, text)
    steps = re.findall(r"TRAJECTORY STEP\s+\d+\s*\n\s*(\w+)\s*:\s*(-?[\d.]+)", text)
    if steps:
        return {"kind": "parameter", "name": steps[0][0], "values": [float(v) for _, v in steps]}
    return None


_XTB_KIND = {"distance": "bond", "bond": "bond", "angle": "angle", "dihedral": "dihedral"}


def _xtb_scan_coordinate(path, text):
    """xtb relaxed scan: the first constraint of the --input file (distance / angle / dihedral: i,j,…,value),
    or xtb's own 'constraining bond/angle i j (k l)' echo."""
    m = re.search(r"program call\s*:.*?--input\s+(\S+)", text)
    if m:
        inp = os.path.join(os.path.dirname(os.path.abspath(path)), m.group(1))
        try:
            with open(inp, encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    mm = re.match(r"\s*(distance|angle|dihedral)\s*:\s*([\d,\s]+?),\s*(?:-?[\d.]+|auto)\s*$", line, re.I)
                    if mm:
                        return {"kind": _XTB_KIND[mm.group(1).lower()],
                                "atoms": [int(x) - 1 for x in mm.group(2).replace(",", " ").split()]}
        except OSError:
            pass
    m = re.search(r"constraining (bond|angle)\s+((?:\d+\s+){1,3}\d+)\s+to", text)
    if m:
        atoms = [int(x) - 1 for x in m.group(2).split()]
        return {"kind": {2: "bond", 3: "angle", 4: "dihedral"}[len(atoms)], "atoms": atoms}
    return None


def measure(coords, kind, atoms):
    """Bond length (Å), angle or dihedral (°) of atoms (0-based) in an N×3 array."""
    p = np.asarray(coords, float)[atoms]
    if kind == "bond":
        return float(np.linalg.norm(p[1] - p[0]))
    if kind == "angle":
        a, b = p[0] - p[1], p[2] - p[1]
        return float(np.degrees(np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1, 1))))
    b0, b1, b2 = p[0] - p[1], p[2] - p[1], p[3] - p[2]
    b1n = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1n) * b1n, b2 - (b2 @ b1n) * b1n
    return float(np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w)))


def sniff(path):
    """'ORCA', 'Gaussian' or None, from the first ~200 lines."""
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            head = fh.read(60000)
    except OSError:
        return None
    return sniff_text(head)


def load(path) -> QCResult:
    prog = sniff(path)
    if prog is None:
        raise ValueError("This does not look like an ORCA, Gaussian or xtb output file.")
    with open(path, encoding="utf-8", errors="replace") as fh:
        return loads(fh.read(), path, prog)


def sniff_text(head):
    if "O   R   C   A" in head or ("Program Version" in head and "ORCA" in head):
        return "ORCA"
    if "Gaussian, Inc." in head or "Entering Gaussian System" in head or "Entering Link 1" in head:
        return "Gaussian"
    if "x T B" in head and ("xtb version" in head or "program call" in head):
        return "xtb"
    return None


def imag_count_cmd(f, prog):
    """Shell command printing the number of imaginary frequencies in the LAST frequency
    calculation of an output (a TS optimization with Hessian recalculation prints many)."""
    if prog == "Gaussian":
        return ("awk '/Harmonic frequencies \\(cm\\*\\*-1\\)/{n=0} "
                "/^ +Frequencies -- /{for(i=3;i<=NF;i++) if($i+0<0) n++} END{print n+0}' " + f)
    return "awk '/VIBRATIONAL FREQUENCIES/{n=0} /imaginary mode/{n++} END{print n+0}' " + f


def loads(text, path="output.log", prog=None) -> QCResult:
    prog = prog or sniff_text(text[:60000])
    if prog is None:
        raise ValueError("This does not look like an ORCA, Gaussian or xtb output file.")
    lines = text.splitlines()
    r = QCResult(path, prog)
    {"ORCA": _orca, "Gaussian": _gaussian, "xtb": _xtb}[prog](lines, r)
    if not r.frames:
        raise ValueError(f"No geometry found in this {prog} output.")
    _link_spectra(r)
    if not r.normal:
        r.warnings.append("The calculation did not terminate normally (still running, crashed or cut off).")
    if r.vibrations and r.n_imag:
        r.warnings.append(f"{r.n_imag} imaginary frequenc{'y' if r.n_imag == 1 else 'ies'} "
                          f"({', '.join(f'{v.freq:.0f}i' .replace('-', '') for v in r.vibrations if v.freq < 0)} cm⁻¹)")
    return r


def _xtb(L, r: QCResult):
    """xtb output (xtb.out). Geometries come from xtbscan.log (relaxed scan: one optimized point per frame,
    unbiased energies), else xtbopt.log (optimization) next to it."""
    text = "\n".join(L[:400])
    m = re.search(r"xtb version\s+(\S+)", text)
    r.version = m.group(1) if m else ""
    call = re.search(r"program call\s*:\s*(.*)", text)
    call = call.group(1) if call else ""
    level = "GFN-FF" if "--gfnff" in call else ("GFN1-xTB" if re.search(r"--gfn\s+1", call) else "GFN2-xTB")
    sol = re.search(r"--(?:alpb|gbsa)\s+(\S+)", call)
    if "--spinpol" in call and level == "GFN2-xTB":
        level = "spGFN2-xTB"
    r.method = level + (f" ALPB({sol.group(1)})" if sol else "")
    mc = re.search(r"--chrg\s+(-?\d+)", call)
    mu = re.search(r"--uhf\s+(\d+)", call)
    r.charge = int(mc.group(1)) if mc else 0
    r.mult = int(mu.group(1)) + 1 if mu else 1
    r.normal = any("normal termination of xtb" in l for l in L[-40:])
    d = os.path.dirname(os.path.abspath(r.path))
    scan = os.path.join(d, "xtbscan.log")
    src = scan if os.path.isfile(scan) else os.path.join(d, "xtbopt.log")
    if not os.path.isfile(src):
        return
    with open(src, encoding="utf-8", errors="replace") as fh:
        X = fh.read().splitlines()
    i = 0
    while i < len(X) and X[i].strip():
        try:
            n = int(X[i].split()[0])
        except ValueError:
            break
        if i + 2 + n > len(X):
            break
        com = X[i + 1].split()
        e = g = None
        for k, tok in enumerate(com[:-1]):
            if tok.startswith("energy"):
                e = float(com[k + 1])
            elif tok.startswith("gnorm"):
                g = float(com[k + 1])
        rows = [l.split() for l in X[i + 2:i + 2 + n]]
        if not r.symbols:
            r.symbols = [w[0].capitalize() for w in rows]
        r.frames.append(Frame(np.array([[float(v) for v in w[1:4]] for w in rows]), e, g, None,
                              converged=src == scan))
        i += n + 2
    if src == scan:
        r.method += " relaxed scan"
    elif r.frames:
        r.frames[-1].converged = True


def _floats(s):
    return [float(x.replace("D", "E").replace("d", "e")) for x in FLOAT.findall(s)]


# ======================================================================================
# ORCA
# ======================================================================================
def _orca(L, r: QCResult):
    n = len(L)
    keywords = []
    i = 0
    while i < n:
        s = L[i]
        t = s.strip()
        if "Program Version" in s and not r.version:
            r.version = "ORCA " + s.split("Program Version")[1].split()[0]
        elif re.match(r"^\|\s*\d+>\s*!", s):
            keywords.append(s.split("!", 1)[1].strip())
        elif t.startswith("Total Charge") and "...." in t:
            r.charge = int(t.split()[-1])
        elif t.startswith("Multiplicity") and "...." in t:
            r.mult = int(t.split()[-1])
        elif t == "CARTESIAN COORDINATES (ANGSTROEM)":
            j, syms, xyz = i + 2, [], []
            while j < n and L[j].split() and len(L[j].split()) == 4:
                p = L[j].split()
                try:
                    xyz.append([float(p[1]), float(p[2]), float(p[3])])
                except ValueError:
                    break
                syms.append(p[0].strip("0123456789"))
                j += 1
            if xyz:
                r.symbols = syms
                r.frames.append(Frame(np.array(xyz)))
            i = j
            continue
        elif t.startswith("FINAL SINGLE POINT ENERGY") and r.frames:
            try:
                r.frames[-1].energy = float(t.split()[-1])
            except ValueError:
                pass
        elif t.startswith("MAX gradient") and r.frames:
            v = _floats(t)
            if v:
                r.frames[-1].max_force = v[0]
        elif t.startswith("RMS gradient") and r.frames:
            v = _floats(t)
            if v:
                r.frames[-1].rms_force = v[0]
        elif "THE OPTIMIZATION HAS CONVERGED" in t and r.frames:
            r.frames[-1].converged = True
        elif "ORCA TERMINATED NORMALLY" in t:
            r.normal = True
        elif t.startswith("Zero point energy") and "..." in t:
            r.thermo["Zero-point energy"] = _floats(t)[0]
        elif t.startswith("Total enthalpy") and "..." in t:
            r.thermo["Enthalpy H"] = _floats(t)[0]
        elif t.startswith("Final Gibbs free energy") and "..." in t:
            r.thermo["Gibbs free energy G"] = _floats(t)[0]
        elif t.startswith("G-E(el)") and "..." in t:
            r.thermo["G − E(el)"] = _floats(t)[0]
        elif t == "ORBITAL ENERGIES":
            i = _orca_orbitals(L, i, r)
            continue
        elif t == "VIBRATIONAL FREQUENCIES":
            i = _orca_freqs(L, i, r)
            continue
        elif t == "NORMAL MODES":
            i = _orca_modes(L, i, r)
            continue
        elif t == "IR SPECTRUM":
            i = _orca_ir(L, i, r)
            continue
        elif re.search(r"EXCITED STATES\s*(\(\w+\))?$", t) and "SPECTRA" not in t:
            if "TRIPLETS" not in t:                       # a new set of states (e.g. after an optimization step)
                r.states = []
            i = _orca_states(L, i, r, 3 if "TRIPLETS" in t else None)
            continue
        elif t.startswith("ABSORPTION SPECTRUM") or t.startswith("CD SPECTRUM"):
            i = _orca_spectrum(L, i, r, t)
            continue
        i += 1
    r.method = " ".join(keywords)


def _orca_orbitals(L, i, r):
    r.mos = {}
    spin = "a"
    j = i + 1
    while j < len(L) and j < i + 6000:
        t = L[j].strip()
        if t.startswith("SPIN UP"):
            spin = "a"
        elif t.startswith("SPIN DOWN"):
            spin = "b"
        elif t.startswith("NO") and "OCC" in t:
            pass
        else:
            p = t.split()
            if len(p) >= 4 and p[0].isdigit():
                try:
                    r.mos.setdefault(spin, []).append((int(p[0]), float(p[1]), float(p[3])))
                except ValueError:
                    break
            elif t.startswith("*") or t.startswith("MULLIKEN") or (t and t[0].isalpha() and not t.startswith("SPIN")):
                break
        j += 1
    return j


def _orca_freqs(L, i, r):
    r.vibrations = []
    j = i + 1
    while j < len(L):
        m = re.match(r"^\s*(\d+):\s+(-?\d+\.\d+)\s+cm\*\*-1\s*(\S*)", L[j])
        if m:
            r.vibrations.append(Vibration(float(m.group(2)), sym=m.group(3) if "***" not in m.group(3) else ""))
        elif r.vibrations and not L[j].strip():
            break
        elif r.vibrations and "imaginary" not in L[j] and not m and L[j].strip():
            break
        j += 1
    return j


def _orca_modes(L, i, r):
    nat = len(r.symbols)
    ncol = 3 * nat
    mat = np.zeros((ncol, len(r.vibrations) or ncol))
    j, cols = i + 1, None
    while j < len(L) and j < i + 20 + (ncol + 3) * (ncol // 6 + 2):
        p = L[j].split()
        if not p:
            j += 1
            continue
        if all(x.isdigit() for x in p):
            cols = [int(x) for x in p]
        elif cols is not None and p[0].isdigit() and len(p) == len(cols) + 1:
            try:
                row, vals = int(p[0]), [float(x) for x in p[1:]]
            except ValueError:
                j += 1
                continue
            for c, v in zip(cols, vals):
                if row < ncol and c < mat.shape[1]:
                    mat[row, c] = v
            if row == ncol - 1 and cols[-1] >= mat.shape[1] - 1:
                j += 1
                break
        elif cols is not None and p[0][0].isalpha() and "-" not in p[0]:
            break
        j += 1
    for k, v in enumerate(r.vibrations):
        if k < mat.shape[1]:
            v.mode = mat[:, k].reshape(nat, 3)
    return j


def _orca_ir(L, i, r):
    j = i + 1
    while j < len(L) and j < i + 8 + 3 * len(r.symbols) + 10:
        m = re.match(r"^\s*(\d+):\s+(-?\d+\.\d+)\s+(\S+)\s+(\S+)", L[j])
        if m:
            k = int(m.group(1))
            try:
                if k < len(r.vibrations):
                    r.vibrations[k].ir = float(m.group(4))
            except ValueError:
                pass
        elif L[j].strip().startswith("*") or (j > i + 7 and not L[j].strip()):
            break
        j += 1
    return j


def _orca_states(L, i, r, mult):
    j = i + 1
    cur = None
    while j < len(L):
        s = L[j]
        m = re.match(r"^STATE\s+(\d+):\s+E=\s*(-?\d+\.\d+)\s+au\s+(-?\d+\.\d+)\s+eV", s)
        if m:
            mm = re.search(r"Mult\s+(\d+)", s)
            cur = ExcitedState(int(m.group(1)), float(m.group(2)) * HARTREE_EV,
                               int(mm.group(1)) if mm else (mult or r.mult),
                               label=(re.search(r"Sym:\s*(\S+)", s).group(1) if "Sym:" in s else ""))
            r.states.append(cur)
        else:
            c = re.match(r"^\s+(\d+)([ab])\s+->\s+(\d+)([ab])\s+:\s+(-?\d+\.\d+)", s)
            if c and cur is not None:
                cur.conf.append((int(c.group(1)), int(c.group(3)), float(c.group(5)), c.group(2)))
            elif cur is not None and s.strip() and not s[0].isspace():
                break
        j += 1
    return j


def _orca_spectrum(L, i, r, title):
    """Spectrum tables → r.spectra[key] = [(state label, eV, value)]."""
    kind = "abs" if title.startswith("ABSORPTION") else "cd"
    gauge = "vel" if "VELOCITY" in title else "len"
    if "COMBINED" in title or "QUADRUPOLE" in title or "SOC" in title or "SPIN ORBIT" in title:
        return i + 1
    key = f"{kind}_{gauge}"
    rows, j, dashes = [], i + 1, 0
    while j < len(L) and dashes < 2 and j < i + 8:
        if L[j].strip().startswith("---"):
            dashes += 1
        j += 1
    while j < len(L):
        p = L[j].split()
        if not p:
            break
        try:
            if "->" in p:
                k = p.index("->")
                lab = p[k + 1]
                nums = [float(x) for x in p[k + 2:k + 6]]
                if len(nums) == 4 and nums[0] < 100 and nums[1] > 100:
                    ev, val = nums[0], nums[3]
                else:
                    ev, val = nums[0] / EV_CM, nums[2]
            else:
                lab = p[0]
                int(lab)
                cm, _nm, val = (float(x) for x in p[1:4])
                ev = cm / EV_CM
        except (ValueError, IndexError):
            break
        rows.append((lab, ev, val))
        j += 1
    if rows:
        r.spectra[key] = rows
    return j


# ======================================================================================
# Gaussian
# ======================================================================================
def _gaussian(L, r: QCResult):
    n = len(L)
    std = any("Standard orientation:" in s for s in L)
    orient = "Standard orientation:" if std else "Input orientation:"
    route = []
    i = 0
    vib_block = None
    while i < n:
        s = L[i]
        t = s.strip()
        if t.startswith("Gaussian ") and ("Revision" in t or "Rev." in t) and not r.version:
            r.version = t.rstrip(",")
        elif s.startswith(" #") and not route:
            j = i
            while j < n and not L[j].strip().startswith("---"):
                route.append(L[j].strip())
                j += 1
        elif t.startswith("Charge =") and "Multiplicity" in t:
            p = t.split()
            try:
                r.charge, r.mult = int(p[2]), int(p[5])
            except (ValueError, IndexError):
                pass
        elif t == orient:
            j, xyz, syms = i + 5, [], []
            while j < n and not L[j].strip().startswith("---"):
                p = L[j].split()
                if len(p) >= 6:
                    syms.append(SYMBOLS[int(p[1])] if 0 < int(p[1]) < len(SYMBOLS) else "X")
                    xyz.append([float(p[-3]), float(p[-2]), float(p[-1])])
                j += 1
            if xyz:
                r.symbols = syms
                r.frames.append(Frame(np.array(xyz)))
            i = j
            continue
        elif t.startswith("SCF Done:") and r.frames:
            try:
                r.frames[-1].energy = float(t.split("=")[1].split()[0])
            except (ValueError, IndexError):
                pass
        elif t.startswith("Maximum Force") and r.frames:
            r.frames[-1].max_force = _floats(t)[0]
        elif t.startswith("RMS     Force") and r.frames:
            r.frames[-1].rms_force = _floats(t)[0]
        elif (t.startswith("Optimization completed") or t.startswith("-- Stationary point found")) and r.frames:
            r.frames[-1].converged = True
        elif t.startswith("Normal termination of Gaussian"):
            r.normal = True
        elif t.startswith("Error termination"):
            r.normal = False
            r.warnings.append(t)
        elif t.startswith("Zero-point correction="):
            r.thermo["Zero-point correction"] = _floats(t)[0]
        elif t.startswith("Sum of electronic and zero-point Energies="):
            r.thermo["E + ZPE"] = _floats(t)[0]
        elif t.startswith("Sum of electronic and thermal Enthalpies="):
            r.thermo["Enthalpy H"] = _floats(t)[0]
        elif t.startswith("Sum of electronic and thermal Free Energies="):
            r.thermo["Gibbs free energy G"] = _floats(t)[0]
        elif t.startswith("Harmonic frequencies (cm**-1)"):
            r.vibrations, vib_block = [], True
        elif t.startswith("Frequencies --") and not t.startswith("Frequencies ---") and vib_block:
            i = _gauss_freq_block(L, i, r)
            continue
        elif t.startswith("Excitation energies and oscillator strengths:"):
            r.states = []
        elif t.startswith("Excited State") and ":" in t:
            m = re.match(r"Excited State\s+(\d+):\s+(\S+)\s+(-?\d+\.\d+)\s+eV\s+(-?\d+\.\d+)\s+nm\s+f=\s*(-?\d+\.\d+)", t)
            if m:
                lab = m.group(2)
                mult = {"Singlet": 1, "Doublet": 2, "Triplet": 3, "Quartet": 4, "Quintet": 5}.get(lab.split("-")[0], 0)
                st = ExcitedState(int(m.group(1)), float(m.group(3)), mult or r.mult, lab, f=float(m.group(5)))
                j = i + 1
                while j < n:
                    c = re.match(r"^\s+(\d+)([AB]?)\s*->\s*(\d+)([AB]?)\s+(-?\d+\.\d+)", L[j])
                    if c:
                        coef = float(c.group(5))
                        spin = "b" if c.group(2) == "B" else "a"
                        w = coef * coef * (1 if c.group(2) else 2)
                        st.conf.append((int(c.group(1)) - 1, int(c.group(3)) - 1, w, spin))
                    elif re.match(r"^\s+\d+[AB]?\s*<-\s*\d+", L[j]):
                        pass
                    else:
                        break
                    j += 1
                r.states.append(st)
                i = j
                continue
        elif t.startswith("Rotatory Strengths (R) in cgs"):
            hdr = L[i + 1]
            key = "cd_vel" if "R(velocity)" in hdr else "cd_len"
            col = 4
            rows, j = [], i + 2
            while j < n:
                p = L[j].split()
                if len(p) >= 5 and p[0].isdigit():
                    rows.append((p[0], None, float(p[col])))
                    j += 1
                else:
                    break
            r.spectra[key] = rows
            i = j
            continue
        elif "occ. eigenvalues --" in s or "virt. eigenvalues --" in s:
            i = _gauss_orbitals(L, i, r)
            continue
        i += 1
    r.method = " ".join(route).lstrip("#").strip()
    if r.states:
        r.spectra["abs_len"] = [(str(s.n), s.ev, s.f) for s in r.states]


def _gauss_freq_block(L, i, r):
    nat = len(r.symbols)
    freqs = _floats(L[i].split("--")[1])
    syms = L[i - 1].split() if i > 0 else []
    ir = []
    j = i + 1
    while j < len(L) and not L[j].strip().startswith("Atom"):
        if L[j].strip().startswith("IR Inten"):
            ir = _floats(L[j].split("--")[1])
        if j > i + 12:
            break
        j += 1
    modes = np.zeros((len(freqs), nat, 3))
    j += 1
    for a in range(nat):
        if j >= len(L):
            break
        p = L[j].split()
        vals = [float(x) for x in p[2:2 + 3 * len(freqs)]]
        for k in range(len(freqs)):
            modes[k, a] = vals[3 * k:3 * k + 3]
        j += 1
    for k, f in enumerate(freqs):
        r.vibrations.append(Vibration(f, ir[k] if k < len(ir) else None, modes[k],
                                      syms[k] if len(syms) == len(freqs) else ""))
    return j


def _gauss_orbitals(L, i, r):
    mos = {"a": [], "b": []}
    j = i
    while j < len(L) and "eigenvalues --" in L[j]:
        s = L[j]
        spin = "b" if s.strip().startswith("Beta") else "a"
        occ = 1.0 if "occ." in s else 0.0
        for e in _floats(s.split("--", 1)[1]):
            mos[spin].append((len(mos[spin]), occ, e * HARTREE_EV))
        j += 1
    if not mos["b"]:                                   # restricted: doubly occupied
        mos["a"] = [(k, 2.0 * o, e) for k, o, e in mos["a"]]
    r.mos = {k: v for k, v in mos.items() if v}
    return j


# ======================================================================================
def _link_spectra(r: QCResult):
    """Put f / R from the spectrum tables onto the excited states (matched by energy)."""
    if not r.states:
        return
    by_n = {s.n: s for s in r.states}
    for key, rows in r.spectra.items():
        attr = {"abs_len": "f", "cd_len": "r_len", "cd_vel": "r_vel"}.get(key)
        if not attr:
            continue
        for lab, ev, val in rows:
            st = None
            if ev is not None and r.program == "ORCA":
                st = min(r.states, key=lambda s: abs(s.ev - ev))
                if abs(st.ev - ev) > 2e-3:
                    st = None
            elif lab.isdigit():
                st = by_n.get(int(lab))
            if st is not None:
                setattr(st, attr, val)


def spectrum(states, attr, grid_nm, fwhm_ev, shift_ev=0.0):
    """Gaussian broadening in energy (SpecDis convention): ε for attr='f', Δε for 'r_len'/'r_vel'."""
    nu = 1e7 / np.asarray(grid_nm, float)
    sel = [s for s in states if getattr(s, attr) is not None]
    if not sel:
        return None
    e = np.array([s.ev for s in sel]) + shift_ev
    v = np.array([getattr(s, attr) for s in sel], float)
    nu_i = e * EV_CM
    sig = fwhm_ev / (2 * np.sqrt(np.log(2))) * EV_CM
    g = np.exp(-((nu[:, None] - nu_i[None, :]) / sig) ** 2) / (np.sqrt(np.pi) * sig)
    w = v / 4.319e-9 if attr == "f" else nu_i * v * 1e-40 / 2.296e-39
    return g @ w


def ir_spectrum(vibs, grid_cm, fwhm=20.0, scale=1.0):
    """Lorentzian IR spectrum (km/mol → relative absorbance)."""
    x = np.asarray(grid_cm, float)
    out = np.zeros_like(x)
    g = fwhm / 2
    for v in vibs:
        if v.ir and v.freq > 0:
            out += v.ir * g * g / ((x - v.freq * scale) ** 2 + g * g)
    return out
