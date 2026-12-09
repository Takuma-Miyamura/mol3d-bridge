"""Builder (GaussView-like editing), multi-step inputs and job fitting."""
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from mol3d_bridge import builder as B, calcjobs as J, core, inputs as I


def mk(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    AllChem.EmbedMolecule(m, randomSeed=3)
    AllChem.MMFFOptimizeMolecule(m)
    return m


def heavy_smiles(m):
    return Chem.MolToSmiles(Chem.RemoveHs(m))


def test_groups_attach_with_sane_geometry():
    benz = mk("c1ccccc1")
    h = next(a.GetIdx() for a in benz.GetAtoms() if a.GetAtomicNum() == 1)
    for name, _ in B.GROUPS:
        m, new = B.attach(benz, h, name)
        p = B.positions(m)
        d = np.linalg.norm(p[:, None] - p[None], axis=2) + np.eye(len(p)) * 9
        assert d.min() > 0.7, name
        assert all(0.85 < d[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] < 2.3 for b in m.GetBonds()), name
    assert heavy_smiles(B.attach(benz, h, "tert-Butyl")[0]) == "CC(C)(C)c1ccccc1"


def test_elements_bonds_delete():
    assert heavy_smiles(B.change_element(mk("c1ccccc1"), [0], "N")) == "c1ccncc1"
    assert heavy_smiles(B.change_element(mk("CC"), [0], "O")) == "CO"
    assert heavy_smiles(B.set_bond(mk("CC"), 0, 1, 2)) == "C=C"
    assert heavy_smiles(B.set_bond(mk("CC"), 0, 1, 3)) == "C#C"
    assert heavy_smiles(B.delete_atoms(mk("CCC"), [2])) == "CC"
    assert Chem.MolToSmiles(B.add_hydrogens(B.delete_atoms(mk("CCC"), [3], cap=True))) == Chem.MolToSmiles(mk("CCC"))


def test_internal_coordinates_all_modes():
    but = mk("CCCC")
    for mode, _ in B.MOVE_MODES:
        m, _ = B.set_internal(but, [0, 1, 2, 3], 60.0, mode)
        assert abs(B.measure(B.positions(m), [0, 1, 2, 3]) - 60.0) < 1e-3
        m, _ = B.set_internal(but, [0, 1, 2], 120.0, mode)
        assert abs(B.measure(B.positions(m), [0, 1, 2]) - 120.0) < 1e-3
        m, _ = B.set_internal(but, [1, 2], 1.7, mode)
        assert abs(B.measure(B.positions(m), [1, 2]) - 1.7) < 1e-6


def test_frozen_ghosts_in_inputs_and_homa():
    benz = B.set_frozen(mk("c1ccccc1"), [0])
    ring = B.all_rings(benz)[0]
    g, new = B.add_ghosts(benz, B.nics_points(B.positions(benz), ring, (0.0, 1.0)))
    assert len(new) == 3 and core.formula_and_mass(g)[0] == "C6H6"
    gj = core.gaussian_input(g, 0, "#p nmr=giao b3lyp/6-31g(d)")
    assert gj.count(" Bq ") == 3 and " C  -1 " in gj
    oi = core.orca_input(g, 0, "! B3LYP def2-SVP NMR")
    assert oi.count("H: ") == 3 and "{C 0 C}" in oi
    h, bla = B.homa(benz, ring)
    assert h > 0.95 and bla < 0.01


def test_casscf_and_two_step_inputs_fit_the_cluster():
    m = mk("C=C")
    syms = [a.GetSymbol() for a in m.GetAtoms()]
    xyz = m.GetConformer().GetPositions()
    line, after, _ = I.build("ORCA", "casscf", "def2-SVP", opts={"cas_nel": 2, "cas_norb": 2},
                             symbols=syms, xyz=xyz)
    t = core.orca_input(m, 0, line, 0, 1, 4, 2000, after).replace("JOBNAME", "a")
    assert "natorbs true" in t and "$new_job" in t and "nel 2" in t and "NEVPT2" in t
    f, _ = J.fit_input(t, "ORCA", "b", 16, "64gb")
    assert '%moinp "b.mp2nat"' in f and f.count("%pal nprocs 16 end") == 2
    line, after, _ = I.build("Gaussian", "optsp", "B3LYP/6-31G(d)", symbols=syms, xyz=xyz)
    g = core.gaussian_input(m, 0, line, 0, 1, 4, "4GB", "a.chk", "", after)
    f, _ = J.fit_input(g, "Gaussian", "b", 16, "64gb")
    assert f.count("%chk=b.chk") == 2 and f.count("%NProcShared=16") == 2 and "geom=check" in f
