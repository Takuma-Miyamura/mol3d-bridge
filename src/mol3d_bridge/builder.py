"""GaussView-style building on the 3D model (no GUI): change elements, replace H by groups, delete atoms,
bond orders with automatic hydrogens, bond / angle / dihedral with a choice of which side moves, mirror and
inversion, frozen atoms, ghost atoms for NICS, HOMA. Every function returns a NEW molecule (one conformer:
the one being edited) and never touches the input."""
from __future__ import annotations

import math

import numpy as np
from rdkit import Chem
from rdkit import RDLogger
from rdkit.Chem import AllChem

PT = Chem.GetPeriodicTable()
RDLogger.DisableLog("rdApp.warning")


def _quiet(fn):
    """RDKit complains loudly about half-built structures; building passes through those on purpose."""
    def wrap(*a, **k):
        RDLogger.DisableLog("rdApp.error")
        try:
            return fn(*a, **k)
        finally:
            RDLogger.EnableLog("rdApp.error")
    wrap.__name__, wrap.__doc__ = fn.__name__, fn.__doc__
    return wrap


def _kek(mol):
    """Kekulé copy (explicit single / double bonds) – element and bond edits are made on this form;
    aromaticity is perceived again afterwards."""
    m = Chem.RWMol(mol)
    try:
        Chem.Kekulize(m, clearAromaticFlags=True)
    except Exception:  # noqa: BLE001
        pass
    return m

# group name → SMILES with [*] at the attachment point
GROUPS = [
    ("Methyl", "[*]C"), ("Ethyl", "[*]CC"), ("iso-Propyl", "[*]C(C)C"), ("tert-Butyl", "[*]C(C)(C)C"),
    ("Phenyl", "[*]c1ccccc1"), ("Benzyl", "[*]Cc1ccccc1"), ("p-Tolyl", "[*]c1ccc(C)cc1"),
    ("Mesityl", "[*]c1c(C)cc(C)cc1C"), ("4-Pyridyl", "[*]c1ccncc1"), ("2-Thienyl", "[*]c1cccs1"),
    ("Vinyl", "[*]C=C"), ("Ethynyl", "[*]C#C"), ("Phenylethynyl", "[*]C#Cc1ccccc1"),
    ("TMS-ethynyl", "[*]C#C[Si](C)(C)C"), ("TIPS-ethynyl", "[*]C#C[Si](C(C)C)(C(C)C)C(C)C"),
    ("Hydroxy", "[*]O"), ("Methoxy", "[*]OC"), ("Amino", "[*]N"), ("Dimethylamino", "[*]N(C)C"),
    ("Nitro", "[*][N+](=O)[O-]"), ("Cyano", "[*]C#N"), ("Formyl", "[*]C=O"), ("Acetyl", "[*]C(C)=O"),
    ("Carboxy", "[*]C(=O)O"), ("Methyl ester", "[*]C(=O)OC"), ("Amide", "[*]C(N)=O"),
    ("Trifluoromethyl", "[*]C(F)(F)F"), ("Thiol", "[*]S"), ("Methylthio", "[*]SC"),
    ("Trimethylsilyl", "[*][Si](C)(C)C"), ("Bpin", "[*]B1OC(C)(C)C(C)(C)O1"),
    ("Triflate", "[*]OS(=O)(=O)C(F)(F)F"), ("Fluoro", "[*]F"), ("Chloro", "[*]Cl"), ("Bromo", "[*]Br"),
    ("Iodo", "[*]I"),
]
# whole molecules / rings to start from (placed where you click, or attached by one H)
RINGS = [
    ("Benzene", "c1ccccc1"), ("Cyclohexane", "C1CCCCC1"), ("Cyclopentane", "C1CCCC1"),
    ("Cyclopropane", "C1CC1"), ("Naphthalene", "c1ccc2ccccc2c1"), ("Anthracene", "c1ccc2cc3ccccc3cc2c1"),
    ("Pyrene", "c1cc2ccc3cccc4ccc(c1)c2c34"), ("Pyridine", "c1ccncc1"), ("Thiophene", "c1ccsc1"),
    ("Furan", "c1ccoc1"), ("Pyrrole", "c1cc[nH]c1"), ("Biphenyl", "c1ccc(cc1)-c1ccccc1"),
    ("Water", "O"), ("Ammonia", "N"), ("Methane", "C"), ("Ethylene", "C=C"), ("Acetylene", "C#C"),
]
QUICK_ELEMENTS = ("C", "H", "N", "O", "F", "Si", "P", "S", "Cl", "Br", "I", "B")
ELEMENTS = {PT.GetElementSymbol(z): z for z in range(1, 119)}

_FRAG_CACHE: dict = {}


class BuildError(ValueError):
    pass


# ----------------------------------------------------------------------------- small helpers
def _unit(v):
    n = float(np.linalg.norm(v))
    return v / n if n > 1e-9 else v * 0


def _rot(axis, ang):
    """Rotation matrix about a unit axis (Rodrigues)."""
    a = _unit(np.asarray(axis, float))
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + math.sin(ang) * K + (1 - math.cos(ang)) * K @ K


def _align(u, v):
    """Rotation taking unit vector u onto unit vector v."""
    u, v = _unit(u), _unit(v)
    c = float(np.dot(u, v))
    if c > 1 - 1e-9:
        return np.eye(3)
    if c < -1 + 1e-9:
        p = np.cross(u, [1, 0, 0])
        if np.linalg.norm(p) < 1e-6:
            p = np.cross(u, [0, 1, 0])
        return _rot(p, math.pi)
    return _rot(np.cross(u, v), math.acos(max(-1.0, min(1.0, c))))


def single_conf(mol, conf_id):
    """Copy of mol with only conformer conf_id (as conformer 0)."""
    m = Chem.Mol(mol, confId=int(conf_id))
    if m.GetNumConformers():
        m.GetConformer().SetId(0)
    return m


def positions(mol):
    return mol.GetConformer().GetPositions()


def _set_pos(mol, idx, xyz):
    mol.GetConformer().SetAtomPosition(int(idx), [float(x) for x in xyz])


def _sanitize(m):
    """Sanitize as far as possible – a half-built structure must still be shown and edited."""
    try:
        Chem.SanitizeMol(m)
        return True
    except Exception:  # noqa: BLE001
        try:
            m.UpdatePropertyCache(strict=False)
            Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE
                             ^ Chem.SanitizeFlags.SANITIZE_SETAROMATICITY ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES,
                             catchErrors=True)
        except Exception:  # noqa: BLE001
            pass
        Chem.FastFindRings(m)
        return False


def _rcov(z):
    return PT.GetRcovalent(int(z)) if z > 0 else 0.3


def bond_length(z1, z2, order=1.0):
    """Rough bond length from covalent radii, shortened for multiple bonds."""
    if 1 in (z1, z2):
        return {6: 1.09, 7: 1.01, 8: 0.96, 5: 1.19, 14: 1.48, 15: 1.42, 16: 1.34}.get(max(z1, z2), _rcov(z1) + _rcov(z2))
    d = _rcov(z1) + _rcov(z2)
    if z1 == 6 and z2 == 6:
        d = 1.53
    return d * {1.0: 1.0, 1.5: 0.91, 2.0: 0.87, 3.0: 0.78}.get(float(order), 1.0)


def _target_h(atom):
    """How many H the atom should carry for a normal valence, or None (metals, unknown)."""
    z, q = atom.GetAtomicNum(), atom.GetFormalCharge()
    if z in (0, 1):
        return None
    iso = z - q if 0 < z - q < 119 else z                # N+ like C, O- like F, B- like C
    vals = [v for v in PT.GetValenceList(iso) if v >= 0]
    if not vals:
        return None
    heavy = 0.0
    for b in atom.GetBonds():
        if b.GetOtherAtom(atom).GetAtomicNum() == 1:
            continue
        heavy += b.GetBondTypeAsDouble()
    heavy = int(math.ceil(heavy - 1e-6))
    for v in vals:
        if v >= heavy:
            return v - heavy
    return 0


def _h_neighbors(m, idx):
    return [n.GetIdx() for n in m.GetAtomWithIdx(int(idx)).GetNeighbors() if n.GetAtomicNum() == 1]


@_quiet
def fix_hydrogens(mol, atoms, remove_extra=True, add_missing=True):
    """Give each listed heavy atom the hydrogens its valence asks for (adding with sensible geometry,
    removing the surplus). Returns a new molecule."""
    rw = Chem.RWMol(mol)
    rw.UpdatePropertyCache(strict=False)
    remove = []
    add = {}
    for i in atoms:
        a = rw.GetAtomWithIdx(int(i))
        t = _target_h(a)
        if t is None:
            continue
        hs = _h_neighbors(rw, i)
        if len(hs) > t and remove_extra:
            remove += hs[t:]
        elif len(hs) < t and add_missing:
            add[int(i)] = t - len(hs)
    for i, k in add.items():
        a = rw.GetAtomWithIdx(i)
        a.SetNumRadicalElectrons(0)
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(k)
    for h in sorted(set(remove), reverse=True):
        rw.RemoveAtom(h)
    # indices of `add` keys may have shifted by the removals
    m = rw.GetMol()
    if add:
        shift = {i: i - sum(1 for h in remove if h < i) for i in add}
        m.UpdatePropertyCache(strict=False)
        m = Chem.AddHs(m, addCoords=True, onlyOnAtoms=tuple(shift.values()))
    for a in m.GetAtoms():
        if a.GetAtomicNum() > 1:
            a.SetNumExplicitHs(0)
            a.SetNoImplicit(True)
    _sanitize(m)
    return m


def _fragment_3d(smiles):
    """3D fragment with explicit H; returns (mol, dummy index, attach index or None)."""
    if smiles in _FRAG_CACHE:
        return Chem.Mol(_FRAG_CACHE[smiles][0]), *_FRAG_CACHE[smiles][1:]
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise BuildError(f"Fragment {smiles} not understood.")
    dummies = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 0]
    if dummies:  # embed with an H in place of the dummy, then remember where it was
        rw = Chem.RWMol(m)
        rw.GetAtomWithIdx(dummies[0]).SetAtomicNum(1)
        m = rw.GetMol()
        Chem.SanitizeMol(m)
    mh = Chem.AddHs(m)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = 0xF00D
    if AllChem.EmbedMolecule(mh, ps) != 0:
        AllChem.EmbedMolecule(mh, randomSeed=7, useRandomCoords=True)
    try:
        AllChem.MMFFOptimizeMolecule(mh, maxIters=500)
    except Exception:  # noqa: BLE001
        pass
    d = dummies[0] if dummies else None
    x = mh.GetAtomWithIdx(d).GetNeighbors()[0].GetIdx() if d is not None else None
    _FRAG_CACHE[smiles] = (Chem.Mol(mh), d, x)
    return mh, d, x


def piece_smiles(piece):
    """'C' / 'Si' → element; a GROUPS / RINGS name; or SMILES."""
    names = dict(GROUPS)
    names.update(dict(RINGS))
    if piece in names:
        return names[piece]
    if piece in ELEMENTS:
        return f"[*][{piece}]" if piece not in ("B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I") else f"[*]{piece}"
    return piece


def is_element(piece):
    return piece in ELEMENTS


# ----------------------------------------------------------------------------- building
@_quiet
def new_molecule(piece, at=(0.0, 0.0, 0.0)):
    """A fresh molecule from a piece (element: its hydride, e.g. C → CH4)."""
    smi = piece_smiles(piece)
    if "[*]" in smi:
        smi = smi.replace("[*]", "[H]", 1)
    m, _, _ = _fragment_3d(smi)
    p = positions(m)
    p = p - p.mean(axis=0) + np.asarray(at, float)
    for i, xyz in enumerate(p):
        _set_pos(m, i, xyz)
    return m, list(range(m.GetNumAtoms()))


def _open_direction(mol, idx):
    """Direction for a new bond on an atom without a free H."""
    p = positions(mol)
    a = mol.GetAtomWithIdx(int(idx))
    nb = [n.GetIdx() for n in a.GetNeighbors()]
    if not nb:
        return np.array([1.0, 0.0, 0.0])
    v = sum(_unit(p[n] - p[idx]) for n in nb)
    if np.linalg.norm(v) < 0.2:          # linear / planar: go perpendicular
        ref = _unit(p[nb[0]] - p[idx])
        v = np.cross(ref, [0, 0, 1])
        if np.linalg.norm(v) < 1e-3:
            v = np.cross(ref, [0, 1, 0])
        return _unit(v)
    return -_unit(v)


@_quiet
def attach(mol, site, piece, add_hydrogens=True):
    """Put a group (or element, or ring) on `site`. An H as site is replaced; a heavy atom loses one of its H
    (or gets a new bond on its open side). Returns (new mol, indices of the new atoms)."""
    m = Chem.Mol(mol)
    site = int(site)
    atom = m.GetAtomWithIdx(site)
    p = positions(m)
    if atom.GetAtomicNum() == 1:
        nb = atom.GetNeighbors()
        if not nb:
            raise BuildError("This H is not bonded to anything.")
        parent, replaced = nb[0].GetIdx(), site
        u = _unit(p[replaced] - p[parent])
    else:
        parent = site
        hs = _h_neighbors(m, site)
        replaced = hs[0] if hs else None
        u = _unit(p[replaced] - p[parent]) if replaced is not None else _open_direction(m, site)
    smi = piece_smiles(piece)
    if "[*]" not in smi:                      # a whole molecule (ring): bond through one of its H
        fm = Chem.AddHs(Chem.MolFromSmiles(smi))
        h = next((a.GetIdx() for a in fm.GetAtoms() if a.GetAtomicNum() == 1), None)
        if h is None:
            raise BuildError(f"{piece} has no H to bond through.")
        rw = Chem.RWMol(fm)
        rw.GetAtomWithIdx(h).SetAtomicNum(0)
        smi = Chem.MolToSmiles(Chem.RemoveHs(rw.GetMol(), sanitize=False)).replace("*", "[*]").replace("[[*]]", "[*]")
    frag, d, x = _fragment_3d(smi)
    fp = positions(frag)
    zx, zp = frag.GetAtomWithIdx(x).GetAtomicNum(), m.GetAtomWithIdx(parent).GetAtomicNum()
    L = bond_length(zp, zx)
    Rm = _align(fp[d] - fp[x], -u)            # fragment's x→dummy onto new-atom→parent
    target_x = p[parent] + u * L
    newp = (fp - fp[x]) @ Rm.T + target_x
    keep = [i for i in range(frag.GetNumAtoms()) if i != d]
    old = [i for i in range(m.GetNumAtoms()) if i != replaced]
    best, best_ang = -1.0, 0.0                 # spin about the new bond to avoid clashes
    for k in range(24):
        ang = 2 * math.pi * k / 24
        q = (newp[keep] - target_x) @ _rot(u, ang).T + target_x
        dmin = float(np.min(np.linalg.norm(q[:, None, :] - p[old][None, :, :], axis=2))) if old else 9.0
        if dmin > best + 1e-6:
            best, best_ang = dmin, ang
    newp = (newp - target_x) @ _rot(u, best_ang).T + target_x
    rw = Chem.RWMol(m)
    conf = rw.GetConformer()
    mapping = {}
    for i in keep:
        a = frag.GetAtomWithIdx(i)
        na = Chem.Atom(a.GetAtomicNum())
        na.SetFormalCharge(a.GetFormalCharge())
        na.SetIsAromatic(a.GetIsAromatic())
        na.SetNoImplicit(True)
        j = rw.AddAtom(na)
        mapping[i] = j
        conf.SetAtomPosition(j, newp[i].tolist())
    for b in frag.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if d in (i, j):
            continue
        rw.AddBond(mapping[i], mapping[j], b.GetBondType())
        if b.GetIsAromatic():
            rw.GetBondBetweenAtoms(mapping[i], mapping[j]).SetIsAromatic(True)
    btype = frag.GetBondBetweenAtoms(d, x).GetBondType()
    rw.AddBond(parent, mapping[x], btype)
    new = sorted(mapping.values())
    if replaced is not None:
        rw.RemoveAtom(replaced)
        new = [j - 1 if j > replaced else j for j in new]
        parent = parent - 1 if parent > replaced else parent
    out = rw.GetMol()
    _sanitize(out)
    if add_hydrogens and replaced is None:
        out = fix_hydrogens(out, [parent], remove_extra=True, add_missing=False)
    return out, new


@_quiet
def change_element(mol, atoms, symbol, add_hydrogens=True):
    """Change the element of atoms (hydrogens then follow the new valence)."""
    if symbol not in ELEMENTS:
        raise BuildError(f"'{symbol}' is not an element symbol.")
    z = ELEMENTS[symbol]
    atoms = [int(a) for a in atoms]
    if z == 1:          # an atom that becomes H first loses its own hydrogens
        drop = sorted({h for a in atoms for h in _h_neighbors(mol, a)} - set(atoms))
        if drop:
            rw0 = Chem.RWMol(mol)
            for h in reversed(drop):
                rw0.RemoveAtom(h)
            mol = rw0.GetMol()
            atoms = [a - sum(1 for h in drop if h < a) for a in atoms]
    m = _kek(mol)
    p = positions(m)
    for i in atoms:
        a = m.GetAtomWithIdx(int(i))
        if a.GetAtomicNum() == z:
            continue
        if z == 1 and len([n for n in a.GetNeighbors() if n.GetAtomicNum() > 1]) > 1:
            raise BuildError(f"Atom {i + 1} has several heavy neighbors – it cannot become H.")
        a.SetAtomicNum(z)
        a.SetFormalCharge(0)
        a.SetNumRadicalElectrons(0)
        a.SetIsAromatic(a.GetIsAromatic() and z in (5, 6, 7, 8, 15, 16, 34))
        if not a.GetIsAromatic():
            for b in a.GetBonds():
                if b.GetBondType() == Chem.BondType.AROMATIC and not b.GetOtherAtom(a).GetIsAromatic():
                    b.SetBondType(Chem.BondType.SINGLE)
        nb = [n.GetIdx() for n in a.GetNeighbors()]
        if len(nb) == 1:                        # keep a sensible bond length to the single neighbor
            j = nb[0]
            u = _unit(p[int(i)] - p[j])
            L = bond_length(m.GetAtomWithIdx(j).GetAtomicNum(), z,
                            m.GetBondBetweenAtoms(int(i), j).GetBondTypeAsDouble())
            shift = p[j] + u * L - p[int(i)]
            for k in [int(i)] + _h_neighbors(m, i):
                _set_pos(m, k, p[k] + shift)
    for i in atoms:                       # too many bonds for the neutral element → onium / ate charge
        a = m.GetAtomWithIdx(int(i))
        if a.GetAtomicNum() <= 1:
            continue
        v = int(math.ceil(sum(b.GetBondTypeAsDouble() for b in a.GetBonds()
                              if b.GetOtherAtom(a).GetAtomicNum() > 1) - 1e-6))
        vals = [x for x in PT.GetValenceList(a.GetAtomicNum()) if x >= 0]
        if vals and v > max(vals):
            for q in (1, -1):
                iso = a.GetAtomicNum() - q
                if 0 < iso < 119 and v in [x for x in PT.GetValenceList(iso) if x >= 0]:
                    a.SetFormalCharge(q)
                    break
    out = m.GetMol()
    _sanitize(out)
    if add_hydrogens:
        heavy = [int(i) for i in atoms if out.GetAtomWithIdx(int(i)).GetAtomicNum() > 1]
        heavy += [n.GetIdx() for i in atoms for n in out.GetAtomWithIdx(int(i)).GetNeighbors()
                  if out.GetAtomWithIdx(int(i)).GetAtomicNum() == 1 and n.GetAtomicNum() > 1]
        out = fix_hydrogens(out, sorted(set(heavy)))
    return out


@_quiet
def delete_atoms(mol, atoms, with_hydrogens=True, cap=True):
    """Delete atoms (and their H); neighbors that lose a bond get H (cap=True) or keep an open valence."""
    atoms = {int(a) for a in atoms}
    if with_hydrogens:
        atoms |= {h for a in list(atoms) if mol.GetAtomWithIdx(a).GetAtomicNum() > 1 for h in _h_neighbors(mol, a)}
    only_h = all(mol.GetAtomWithIdx(a).GetAtomicNum() == 1 for a in atoms)
    nbrs = {n.GetIdx() for a in atoms for n in mol.GetAtomWithIdx(a).GetNeighbors()} - atoms
    rw = _kek(mol)
    for a in sorted(atoms, reverse=True):
        rw.RemoveAtom(a)
    out = rw.GetMol()
    left = sorted(n - sum(1 for a in atoms if a < n) for n in nbrs)
    for n in left:
        at = out.GetAtomWithIdx(n)
        at.SetNoImplicit(True)
        at.SetNumExplicitHs(0)
    _sanitize(out)
    if cap and not only_h and left:
        out = fix_hydrogens(out, [n for n in left if out.GetAtomWithIdx(n).GetAtomicNum() > 1],
                            remove_extra=False)
    return out


BOND_TYPES = {0: None, 1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE,
              1.5: Chem.BondType.AROMATIC}


@_quiet
def set_bond(mol, i, j, order, adjust_h=True):
    """Make / change / remove (order 0) the bond i–j; hydrogens follow (adjust_h)."""
    i, j = int(i), int(j)
    if i == j:
        raise BuildError("Pick two different atoms.")
    bt = BOND_TYPES[order]
    rw = Chem.RWMol(mol) if bt == Chem.BondType.AROMATIC else _kek(mol)
    b = rw.GetBondBetweenAtoms(i, j)
    if bt is None:
        if b is None:
            raise BuildError("These atoms are not bonded.")
        rw.RemoveBond(i, j)
    elif b is None:
        rw.AddBond(i, j, bt)
    else:
        b.SetBondType(bt)
        b.SetIsAromatic(bt == Chem.BondType.AROMATIC)
    if bt == Chem.BondType.AROMATIC:
        rw.GetAtomWithIdx(i).SetIsAromatic(True)
        rw.GetAtomWithIdx(j).SetIsAromatic(True)
    elif bt is not None:
        b2 = rw.GetBondBetweenAtoms(i, j)
        b2.SetIsAromatic(False)
    out = rw.GetMol()
    _sanitize(out)
    if adjust_h:
        out = fix_hydrogens(out, [k for k in (i, j) if out.GetAtomWithIdx(k).GetAtomicNum() > 1])
    return out


@_quiet
def add_hydrogens(mol):
    return fix_hydrogens(mol, [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1], remove_extra=False)


@_quiet
def remove_hydrogens(mol):
    hs = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 1]
    rw = Chem.RWMol(mol)
    for h in sorted(hs, reverse=True):
        rw.RemoveAtom(h)
    out = rw.GetMol()
    for a in out.GetAtoms():
        a.SetNoImplicit(True)
    _sanitize(out)
    return out


# ----------------------------------------------------------------------------- geometry
def side(mol, keep, move):
    """Atoms on the `move` side of the bond keep–move ([] in a ring or without a bond)."""
    b = mol.GetBondBetweenAtoms(int(keep), int(move))
    if b is None:
        return []
    rw = Chem.RWMol(mol)
    rw.RemoveBond(int(keep), int(move))
    for frag in Chem.GetMolFrags(rw.GetMol(), sanitizeFrags=False):
        if move in frag:
            return [] if keep in frag else list(frag)
    return [int(move)]


def measure(p, atoms):
    a = [np.asarray(p[i], float) for i in atoms]
    if len(a) == 2:
        return float(np.linalg.norm(a[1] - a[0]))
    if len(a) == 3:
        u, v = a[0] - a[1], a[2] - a[1]
        c = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
        return math.degrees(math.acos(max(-1.0, min(1.0, c))))
    b0, b1, b2 = a[0] - a[1], a[2] - a[1], a[3] - a[2]
    b1n = _unit(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return math.degrees(math.atan2(np.dot(np.cross(b1n, v), w), np.dot(v, w)))


MOVE_MODES = (("last", "the group on the last atom's side"), ("first", "the group on the first atom's side"),
              ("both", "both groups (half each)"), ("atom", "only the last atom (and its H)"))


def groups_for(mol, atoms, mode):
    """(atoms moved forwards, atoms moved backwards) for a change of the internal coordinate."""
    n = len(atoms)
    if n == 2:
        last, first = side(mol, atoms[0], atoms[1]), side(mol, atoms[1], atoms[0])
    elif n == 3:
        last, first = side(mol, atoms[1], atoms[2]), side(mol, atoms[1], atoms[0])
    else:
        last, first = side(mol, atoms[1], atoms[2]), side(mol, atoms[2], atoms[1])
    tip = [atoms[-1]] + _h_neighbors(mol, atoms[-1]) if mol.GetAtomWithIdx(atoms[-1]).GetAtomicNum() > 1 else [atoms[-1]]
    tip0 = [atoms[0]] + _h_neighbors(mol, atoms[0]) if mol.GetAtomWithIdx(atoms[0]).GetAtomicNum() > 1 else [atoms[0]]
    ring = not last
    if not last:
        last = tip
    if not first:
        first = tip0
    if mode == "atom":
        return tip, [], ring
    if mode == "first":
        return [], first, ring
    if mode == "both":
        return last, first, ring
    return last, [], ring


def set_internal(mol, atoms, value, mode="last", frozen=()):
    """Set a distance (Å) / angle / dihedral (°) by moving the chosen part. Returns (new mol, note)."""
    atoms = [int(a) for a in atoms]
    if not 2 <= len(atoms) <= 4 or len(set(atoms)) != len(atoms):
        raise BuildError("Select 2, 3 or 4 different atoms.")
    m = Chem.Mol(mol)
    p = positions(m)
    cur = measure(p, atoms)
    fwd, back, ring = groups_for(m, atoms, mode)
    fz = set(frozen)
    fwd = [a for a in fwd if a not in fz]
    back = [a for a in back if a not in fz]
    if mode == "both":
        parts = ((fwd, 0.5), (back, -0.5))
    elif mode == "first":
        parts = ((back, -1.0),)
    else:
        parts = ((fwd, 1.0),)
    delta = value - cur
    if len(atoms) == 4:
        delta = (delta + 180.0) % 360.0 - 180.0
    q = p.copy()

    def apply(sign):
        out = p.copy()
        for grp, f in parts:
            if not grp:
                continue
            g = list(grp)
            if len(atoms) == 2:
                out[g] = p[g] + sign * f * delta * _unit(p[atoms[1]] - p[atoms[0]])
            elif len(atoms) == 3:
                n = np.cross(p[atoms[0]] - p[atoms[1]], p[atoms[2]] - p[atoms[1]])
                if np.linalg.norm(n) < 1e-6:
                    n = np.cross(p[atoms[0]] - p[atoms[1]], [0, 0, 1])
                    if np.linalg.norm(n) < 1e-6:
                        n = np.cross(p[atoms[0]] - p[atoms[1]], [0, 1, 0])
                R = _rot(n, math.radians(sign * f * delta))
                out[g] = (p[g] - p[atoms[1]]) @ R.T + p[atoms[1]]
            else:
                R = _rot(p[atoms[2]] - p[atoms[1]], math.radians(sign * f * delta))
                out[g] = (p[g] - p[atoms[1]]) @ R.T + p[atoms[1]]
        return out

    for sign in (1.0, -1.0):
        q = apply(sign)
        got = measure(q, atoms)
        err = got - value
        if len(atoms) == 4:
            err = (err + 180.0) % 360.0 - 180.0
        if abs(err) < 1e-3 or len(atoms) == 2:
            break
    for i in range(m.GetNumAtoms()):
        _set_pos(m, i, q[i])
    note = ""
    if ring and mode in ("last", "both"):
        note = "in a ring: only the end atom (and its H) moved – minimize to relax the ring"
    return m, note


def mirror(mol, plane_normal=(0, 0, 1)):
    """Mirror image (enantiomer) through the plane through the centroid."""
    m = Chem.Mol(mol)
    p = positions(m)
    c = p.mean(axis=0)
    n = _unit(np.asarray(plane_normal, float))
    q = p - 2 * np.outer((p - c) @ n, n)
    for i in range(len(q)):
        _set_pos(m, i, q[i])
    return m


def invert(mol, center_atom=None):
    """Point inversion through an atom (or the centroid)."""
    m = Chem.Mol(mol)
    p = positions(m)
    c = p[int(center_atom)] if center_atom is not None else p.mean(axis=0)
    q = 2 * c - p
    for i in range(len(q)):
        _set_pos(m, i, q[i])
    return m


def set_xyz(mol, idx, xyz):
    m = Chem.Mol(mol)
    _set_pos(m, idx, xyz)
    return m


# ----------------------------------------------------------------------------- frozen atoms
def frozen(mol):
    return [a.GetIdx() for a in mol.GetAtoms() if a.HasProp("frozen") and a.GetIntProp("frozen")]


def set_frozen(mol, atoms, on=True):
    m = Chem.Mol(mol)
    for i in atoms:
        m.GetAtomWithIdx(int(i)).SetIntProp("frozen", int(bool(on)))
    return m


# ----------------------------------------------------------------------------- ghost atoms (NICS)
def is_ghost(atom):
    return atom.GetAtomicNum() == 0 and atom.HasProp("ghost")


def ring_frame(p, ring):
    pts = np.asarray([p[i] for i in ring], float)
    c = pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts - c)
    n = vt[2]
    return c, _unit(n)


def nics_points(p, ring, heights=(0.0, 1.0), both_faces=True):
    c, n = ring_frame(p, ring)
    out = []
    for h in heights:
        out.append((c + n * h, f"NICS({h:g})"))
        if both_faces and h > 0:
            out.append((c - n * h, f"NICS(-{h:g})"))
    return out


@_quiet
def add_ghosts(mol, pts):
    """Add ghost atoms (Bq in Gaussian, H: with a dummy basis in ORCA) at the given points."""
    rw = Chem.RWMol(mol)
    conf = rw.GetConformer()
    new = []
    for xyz, label in pts:
        a = Chem.Atom(0)
        a.SetProp("ghost", label)
        a.SetNoImplicit(True)
        j = rw.AddAtom(a)
        conf.SetAtomPosition(j, [float(x) for x in xyz])
        new.append(j)
    out = rw.GetMol()
    _sanitize(out)
    return out, new


def remove_ghosts(mol):
    g = [a.GetIdx() for a in mol.GetAtoms() if is_ghost(a)]
    return delete_atoms(mol, g, with_hydrogens=False, cap=False) if g else Chem.Mol(mol)


# ----------------------------------------------------------------------------- HOMA
# Krygowski (J. Chem. Inf. Comput. Sci. 1993, 33, 70): R_opt (Å), alpha
HOMA = {frozenset((6,)): (1.388, 257.7), frozenset((6, 7)): (1.334, 93.52), frozenset((6, 8)): (1.265, 157.38),
        frozenset((7,)): (1.309, 130.33), frozenset((7, 8)): (1.248, 57.21), frozenset((6, 16)): (1.677, 94.09),
        frozenset((6, 15)): (1.698, 118.91), frozenset((6, 5)): (1.4235, 104.507)}


def ring_order(mol, atoms):
    """Put ring atoms in bonded cyclic order (None if they do not form one cycle)."""
    atoms = [int(a) for a in atoms]
    s = set(atoms)
    order = [atoms[0]]
    while len(order) < len(atoms):
        nxt = [n.GetIdx() for n in mol.GetAtomWithIdx(order[-1]).GetNeighbors()
               if n.GetIdx() in s and n.GetIdx() not in order]
        if not nxt:
            return None
        order.append(nxt[0])
    if mol.GetBondBetweenAtoms(order[0], order[-1]) is None:
        return None
    return order


def homa(mol, ring):
    """HOMA of a ring (atoms in cyclic order) and the bond-length alternation; None if a bond type has no
    parameters."""
    p = positions(mol)
    terms, L = [], []
    for k in range(len(ring)):
        i, j = ring[k], ring[(k + 1) % len(ring)]
        key = frozenset((mol.GetAtomWithIdx(i).GetAtomicNum(), mol.GetAtomWithIdx(j).GetAtomicNum()))
        if key not in HOMA:
            return None, None
        r0, al = HOMA[key]
        r = float(np.linalg.norm(p[i] - p[j]))
        terms.append(al * (r - r0) ** 2)
        L.append(r)
    h = 1.0 - sum(terms) / len(ring)
    bla = float(np.mean(L[0::2]) - np.mean(L[1::2])) if len(L) % 2 == 0 else float("nan")
    return h, abs(bla)


def all_rings(mol):
    m = Chem.Mol(mol)
    Chem.FastFindRings(m)
    out = []
    for r in m.GetRingInfo().AtomRings():
        o = ring_order(m, r)
        if o:
            out.append(o)
    return out


@_quiet
def tidy(mol, moving, iters=300):
    """Short force-field relaxation of the `moving` atoms with everything else held (MMFF94, else UFF)."""
    moving = set(int(a) for a in moving)
    if not moving or any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        return Chem.Mol(mol)
    m = Chem.Mol(mol)
    try:
        Chem.SanitizeMol(m)
    except Exception:  # noqa: BLE001
        return Chem.Mol(mol)
    ff = None
    try:
        props = AllChem.MMFFGetMoleculeProperties(m)
        if props is not None:
            ff = AllChem.MMFFGetMoleculeForceField(m, props, confId=0)
    except Exception:  # noqa: BLE001
        ff = None
    if ff is None:
        try:
            ff = AllChem.UFFGetMoleculeForceField(m, confId=0)
        except Exception:  # noqa: BLE001
            return Chem.Mol(mol)
    if ff is None:
        return Chem.Mol(mol)
    for i in range(m.GetNumAtoms()):
        if i not in moving:
            ff.AddFixedPoint(i)
    ff.Minimize(maxIts=iters)
    out = Chem.Mol(mol)
    pos = m.GetConformer().GetPositions()
    for i in moving:
        _set_pos(out, i, pos[i])
    return out
