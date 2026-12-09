"""
StrainViz fragments, made in Mol3D Bridge – no GUI code here.

A fragment is the optimized molecule with some atoms deleted; every bond that is cut gets a
capping H along the old bond direction. Atoms that stay keep their coordinates *exactly* (same
text in the .xyz files), which is how StrainViz maps fragment energies back onto the molecule.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from rdkit import Chem

FMT = "{:<2} {:14.8f} {:14.8f} {:14.8f}"
XH = {"C": 1.09, "N": 1.01, "O": 0.96, "S": 1.34, "Si": 1.48, "P": 1.42, "B": 1.19, "Se": 1.46, "Ge": 1.53}


@dataclass
class Fragment:
    name: str
    deleted: frozenset                    # base atom indices (incl. H that went with them)
    kept: list                            # base atom indices, in base order
    caps: list                            # (kept atom, deleted partner, xyz)
    warnings: list = field(default_factory=list)

    @property
    def n_atoms(self):
        return len(self.kept) + len(self.caps)


def base_lines(mol, conf_id=0):
    pos = mol.GetConformer(conf_id).GetPositions()
    return [FMT.format(a.GetSymbol(), *pos[a.GetIdx()]) for a in mol.GetAtoms()]


def xyz_text(lines, comment):
    # StrainViz reads every line after the comment as an atom: no blank line at the end
    return f"{len(lines)}\n{comment}\n" + "\n".join(lines) + "\n"


def complete_deletion(mol, sel):
    """Selected atoms + the H atoms on deleted heavy atoms. Lone H selections are ignored."""
    sel = {int(i) for i in sel}
    out = {i for i in sel if mol.GetAtomWithIdx(i).GetAtomicNum() != 1}
    for i in list(out):
        for nb in mol.GetAtomWithIdx(i).GetNeighbors():
            if nb.GetAtomicNum() == 1:
                out.add(nb.GetIdx())
    for i in sel:                                    # H whose partner is deleted anyway
        a = mol.GetAtomWithIdx(i)
        if a.GetAtomicNum() == 1 and all(nb.GetIdx() in out for nb in a.GetNeighbors()):
            out.add(i)
    return frozenset(out)


def make(mol, deleted, name, conf_id=0) -> Fragment:
    deleted = complete_deletion(mol, deleted)
    pos = mol.GetConformer(conf_id).GetPositions()
    kept = [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in deleted]
    caps, warn = [], []
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if (i in deleted) == (j in deleted):
            continue
        k, d = (i, j) if j in deleted else (j, i)
        ka = mol.GetAtomWithIdx(k)
        if ka.GetAtomicNum() == 1:
            continue
        v = pos[d] - pos[k]
        v /= np.linalg.norm(v)
        caps.append((k, d, pos[k] + XH.get(ka.GetSymbol(), 1.10) * v))
        if _looks_multiple(mol, b, float(np.linalg.norm(pos[d] - pos[k]))):
            warn.append(f"the bond {ka.GetSymbol()}{k + 1}–{mol.GetAtomWithIdx(d).GetSymbol()}{d + 1} that is cut "
                        "looks like a double/aromatic bond – a capping H on it changes the bonding")
    f = Fragment(name, deleted, kept, caps)
    if not kept:
        warn.append("everything is deleted")
    if not caps and deleted:
        warn.append("no bond is cut – this fragment is just a separate piece")
    # cap H too close to other atoms (its own heavy atom excepted)
    for n, (k, d, x) in enumerate(caps):
        near = [float(np.linalg.norm(x - pos[i])) for i in kept if i != k] + \
               [float(np.linalg.norm(x - c[2])) for m, c in enumerate(caps) if m != n]
        if near and min(near) < 1.4:
            warn.append(f"the capping H on {mol.GetAtomWithIdx(k).GetSymbol()}{k + 1} is only "
                        f"{min(near):.2f} Å from another atom")
    # still one piece?
    if kept:
        em = Chem.RWMol(mol)
        for i in sorted(deleted, reverse=True):
            em.RemoveAtom(i)
        n = len(Chem.GetMolFrags(em.GetMol(), sanitizeFrags=False))
        if n > 1:
            warn.append(f"the fragment falls apart into {n} pieces")
    f.warnings = sorted(set(warn), key=warn.index)
    return f


SINGLE_MIN = {frozenset(("C",)): 1.43, frozenset(("C", "N")): 1.39, frozenset(("C", "O")): 1.33,
              frozenset(("N",)): 1.36, frozenset(("C", "S")): 1.72}


def _looks_multiple(mol, b, length):
    """Bond orders read from xyz files are guesses (a ring can come out quinoid), so use lengths."""
    pair = frozenset((b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol()))
    if pair in SINGLE_MIN:
        return length < SINGLE_MIN[pair]
    return b.GetBondTypeAsDouble() > 1.0


def fragment_lines(mol, f: Fragment, conf_id=0):
    lines = base_lines(mol, conf_id)
    return [lines[i] for i in f.kept] + [FMT.format("H", *x) for _, _, x in f.caps]


def fragment_mol(mol, f: Fragment, conf_id=0):
    """RDKit molecule of the fragment (kept atoms + caps), for the 3D preview. Caps come last."""
    em = Chem.RWMol()
    pos = mol.GetConformer(conf_id).GetPositions()
    idx = {}
    for i in f.kept:
        a = Chem.Atom(mol.GetAtomWithIdx(i).GetAtomicNum())
        a.SetNoImplicit(True)
        idx[i] = em.AddAtom(a)
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in idx and j in idx:
            em.AddBond(idx[i], idx[j], b.GetBondType())
    caps = []
    for k, _, _ in f.caps:
        h = Chem.Atom(1)
        h.SetNoImplicit(True)
        c = em.AddAtom(h)
        em.AddBond(idx[k], c, Chem.BondType.SINGLE)
        caps.append(c)
    m = em.GetMol()
    conf = Chem.Conformer(m.GetNumAtoms())
    for i, n in idx.items():
        conf.SetAtomPosition(n, pos[i].tolist())
    for c, (_, _, x) in zip(caps, f.caps):
        conf.SetAtomPosition(c, x.tolist())
    m.AddConformer(conf, assignId=True)
    try:
        m.UpdatePropertyCache(strict=False)
    except Exception:  # noqa: BLE001
        pass
    return m, caps


def symmetric_copies(mol, deleted, limit=20000):
    """All different deletion sets equivalent to `deleted` by the symmetry of the bond graph."""
    heavy = Chem.RemoveHs(mol, sanitize=False)
    hmap = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() != 1]   # heavy index → mol index
    if heavy.GetNumAtoms() != len(hmap):
        hmap = list(range(mol.GetNumAtoms()))
        heavy = mol
    inv = {m: h for h, m in enumerate(hmap)}
    sel = {inv[i] for i in deleted if i in inv}
    try:
        matches = heavy.GetSubstructMatches(heavy, uniquify=False, maxMatches=limit, useChirality=False)
    except Exception:  # noqa: BLE001
        matches = []
    out, seen = [], set()
    for m in matches or [tuple(range(heavy.GetNumAtoms()))]:
        img = frozenset(hmap[m[i]] for i in sel)
        full = complete_deletion(mol, img)
        if full not in seen:
            seen.add(full)
            out.append(full)
    return out


def coverage(mol, frags):
    """How many fragments contain each base atom."""
    c = np.zeros(mol.GetNumAtoms(), int)
    for f in frags:
        c[f.kept] += 1
    return c


def check_molecule(mol, charge, mult):
    out = []
    if charge != 0 or mult != 1:
        out.append(("error", f"StrainViz writes charge 0 and multiplicity 1 into every Gaussian input; this "
                             f"molecule has charge {charge}, multiplicity {mult}."))
    return out
