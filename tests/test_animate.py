"""1.19.0: animation of structures – atom matching, alignment, smooth path."""
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from mol3d_bridge import animate as AN


def _conf(smi, seed):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    AllChem.EmbedMolecule(m, randomSeed=seed)
    AllChem.MMFFOptimizeMolecule(m)
    return m


def test_axis_frame_and_kabsch():
    P = np.random.RandomState(1).normal(size=(6, 3))
    A = AN.axis_frame(P, 0, 1, 2)
    assert np.allclose(A[0], 0) and np.allclose(A[1, 1:], 0) and abs(A[2, 2]) < 1e-12 and A[1, 0] > 0
    th = 0.7
    R = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1]])
    Q = P @ R.T + [1, 2, 3]
    assert AN.rmsd_fit(P, Q) < 1e-10


def test_match_atoms_renumbered():
    a = _conf("CCO", 1)
    perm = [5, 2, 0, 8, 1, 7, 3, 6, 4]
    b = Chem.RenumberAtoms(Chem.Mol(a), perm)
    p, changed, _ = AN.match_atoms(a, b)
    assert changed and AN.rmsd_fit(b.GetConformer().GetPositions()[p], a.GetConformer().GetPositions()) < 1e-6
    p2, changed2, _ = AN.match_atoms(a, Chem.Mol(a))                 # consistent numbering is kept
    assert not changed2 and p2 == list(range(a.GetNumAtoms()))


def test_prepare_path_and_dashed_bonds():
    a, b = _conf("CCCC", 1), _conf("CCCC", 7)
    d = AN.prepare([("a", a, None, "MMFF94"), ("b", b, None, "MMFF94")], align="three", atoms3=[0, 1, 2])
    F = d["frames"]
    assert F.shape == (2, 14, 3) and np.allclose(F[:, 0], 0) and d["dashed"] == []
    for smooth in (True, False):
        assert np.allclose(AN.path_point(F, 0.0, smooth), F[0]) and np.allclose(AN.path_point(F, 1.0, smooth), F[1])
    txt = AN.xyz_frames(["C"] * 14 + [], [F[0][:14]], ["x"])
    assert txt.startswith("14\nx\nC ")
