"""
Read StrainViz results (C. E. Colwell, T. W. Price, T. Stauch, R. Jasti, Chem. Sci. 2020, 11, 3923).

Accepts the export zip made by the svui cluster interface (NAME_strainviz.zip), a StrainViz
output/NAME/ folder, or any file inside that folder. Files used:
  NAME.xyz                       the geometry (atoms numbered from 1 in StrainViz)
  total_force.txt                strain per bond, bond + angle + dihedral contributions
  bond_total.txt / angle_total.txt / dihedral_total.txt
                                 each line:  value_in_Hartree [i, j]
  strainviz_info.json            (export only) theory, job, flags
"""
from __future__ import annotations

import json
import os
import re
import tempfile
import zipfile
from dataclasses import dataclass, field

from rdkit import Chem

from . import core

HARTREE_TO_KCAL = 627.509           # the factor StrainViz itself uses
KINDS = [("Total", "total_force"), ("Bond", "bond_total"), ("Angle", "angle_total"),
         ("Dihedral", "dihedral_total")]
_PAIR = re.compile(r"^\s*(\S+)\s+\[\s*(\d+)\s*,\s*(\d+)\s*\]")


@dataclass
class StrainResult:
    name: str
    mol: Chem.Mol                                   # 3D, atoms in StrainViz order
    kinds: dict = field(default_factory=dict)       # label -> {(i, j) 0-based: kcal/mol}
    totals: dict = field(default_factory=dict)      # label -> kcal/mol (sum over bonds)
    info: dict = field(default_factory=dict)
    source: str = ""

    def values(self, kind="Total"):
        return self.kinds.get(kind, {})

    def top(self, kind="Total", n=10):
        return sorted(self.values(kind).items(), key=lambda kv: -kv[1])[:n]

    def label(self, i):
        a = self.mol.GetAtomWithIdx(i)
        return f"{a.GetSymbol()}{i + 1}"


def strain_rgb(f: float):
    """StrainViz/VMD color scale: green (lowest) → yellow → red (highest); f in [0, 1]."""
    f = min(1.0, max(0.0, f))
    return (min(1.0, 2 * f), min(1.0, 2 * (1 - f)), 0.0)


COLORMAPS = {
    "StrainViz (green → yellow → red)": None,
    "Blue → white → red": [(0.0, (0.13, 0.30, 0.75)), (0.5, (0.97, 0.97, 0.97)), (1.0, (0.75, 0.10, 0.12))],
    "Viridis (color-blind safe)": [(0.0, (0.267, 0.005, 0.329)), (0.25, (0.231, 0.322, 0.545)),
                                    (0.5, (0.129, 0.569, 0.549)), (0.75, (0.369, 0.788, 0.384)),
                                    (1.0, (0.993, 0.906, 0.144))],
}


def cmap_rgb(f: float, name=None):
    """Color for f in [0, 1] (clamped) in one of COLORMAPS."""
    f = min(1.0, max(0.0, f))
    stops = COLORMAPS.get(name) if name else None
    if not stops:
        return strain_rgb(f)
    for (f0, c0), (f1, c1) in zip(stops, stops[1:]):
        if f <= f1:
            t = (f - f0) / (f1 - f0) if f1 > f0 else 0.0
            return tuple(a + (b - a) * t for a, b in zip(c0, c1))
    return stops[-1][1]


def read_pairs(path):
    out = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            m = _PAIR.match(line)
            if m:
                i, j = int(m.group(2)) - 1, int(m.group(3)) - 1
                out[(min(i, j), max(i, j))] = out.get((min(i, j), max(i, j)), 0.0) + \
                    float(m.group(1)) * HARTREE_TO_KCAL
    return out


def _find_folder(path):
    """Folder that holds NAME.xyz and *_total.txt (searching a little downwards)."""
    cands = [path] if os.path.isdir(path) else [os.path.dirname(path)]
    for base in list(cands):
        for root, dirs, files in os.walk(base):
            if any(f.endswith("_total.txt") or f == "total_force.txt" for f in files):
                return root
            if root.count(os.sep) - base.count(os.sep) > 2:
                dirs[:] = []
    return None


def load(path: str) -> StrainResult:
    src = path
    if zipfile.is_zipfile(path):
        tmp = tempfile.mkdtemp(prefix="strainviz_")
        with zipfile.ZipFile(path) as z:
            for n in z.namelist():                       # no absolute paths / .. in members
                if n.startswith("/") or ".." in n.replace("\\", "/").split("/"):
                    raise ValueError(f"Unsafe file name in the zip: {n}")
            z.extractall(tmp)
        path = tmp
    folder = _find_folder(path)
    if not folder:
        raise ValueError("No StrainViz results found (need total_force.txt / *_total.txt and the .xyz).")
    xyzs = [f for f in os.listdir(folder) if f.lower().endswith(".xyz")]
    name = os.path.basename(folder.rstrip(os.sep))
    xyz = name + ".xyz" if name + ".xyz" in xyzs else (xyzs[0] if xyzs else None)
    if not xyz:
        raise ValueError(f"The result folder has no .xyz geometry ({folder}).")
    with open(os.path.join(folder, xyz), encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    mol = _mol_from_strainviz_xyz(text)
    res = StrainResult(os.path.splitext(xyz)[0], mol, source=src)
    for label, stem in KINDS:
        p = os.path.join(folder, stem + ".txt")
        if os.path.isfile(p):
            vals = read_pairs(p)
            if vals:
                n = mol.GetNumAtoms()
                bad = [k for k in vals if k[1] >= n]
                if bad:
                    raise ValueError(f"{stem}.txt refers to atom {bad[0][1] + 1}, but the geometry has {n} atoms.")
                res.kinds[label] = vals
                res.totals[label] = sum(vals.values())
    if not res.kinds:
        raise ValueError("The StrainViz result files contain no strain values.")
    info = os.path.join(folder, "strainviz_info.json")
    if os.path.isfile(info):
        try:
            with open(info) as fh:
                res.info = json.load(fh)
        except (OSError, ValueError):
            pass
    _add_missing_bonds(res)
    return res


def _mol_from_strainviz_xyz(text):
    lines = text.splitlines()
    n = int(lines[0].split()[0])
    body = [ln for ln in lines[2:2 + n] if ln.split()]
    clean = f"{n}\nStrainViz\n" + "\n".join(body) + "\n"
    m = core.mol_from_xyz(clean)
    if m is None:
        raise ValueError("The StrainViz geometry (.xyz) could not be read.")
    return m


def _add_missing_bonds(res):
    """Bonds StrainViz analyzed (from Gaussian's connectivity) that RDKit did not perceive."""
    rw = Chem.RWMol(res.mol)
    added = 0
    for vals in res.kinds.values():
        for i, j in vals:
            if rw.GetBondBetweenAtoms(i, j) is None:
                rw.AddBond(i, j, Chem.BondType.SINGLE)
                added += 1
    if added:
        m = rw.GetMol()
        m.UpdatePropertyCache(strict=False)
        res.mol = m
