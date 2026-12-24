"""1.18.0: structure list (ΔE per molecule and method, Excel table) and xtb charge / multiplicity labels."""
from rdkit import Chem
from rdkit.Chem import AllChem
from mol3d_bridge import core, structure_list as sl

KC = core.KCAL_PER_EH


def _mol(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    AllChem.EmbedMolecule(m, randomSeed=1)
    return m


def test_delta_e_groups_by_molecule_and_method():
    b = _mol("CCCC")
    o = _mol("O=O")
    rows = [sl.make_row(b, 0, "anti", -13.66512 * KC, "GFN2-xTB"),
            sl.make_row(b, 0, "gauche", -13.66403 * KC, "GFN2-xTB"),
            sl.make_row(b, 0, "mmff", 5.0, "MMFF94"),
            sl.make_row(o, 0, "O2 singlet", -7.906752 * KC, "spGFN2-xTB", charge=0, mult=1),
            sl.make_row(o, 0, "O2 triplet", -7.931970 * KC, "spGFN2-xTB", charge=0, mult=3),
            sl.make_row(b, 0, "none", None, "–")]
    d = sl.delta_e(rows)
    assert d[0] == 0 and abs(d[1] - 0.684) < 0.01 and d[2] == 0          # own reference per method
    assert d[4] == 0 and abs(d[3] - 15.8) < 0.1                            # spin states of one molecule compared
    assert d[5] is None
    t = sl.table_text(rows).splitlines()
    assert t[0].split("\t")[:4] == ["Name", "Formula", "Charge / mult.", "Method"]
    assert t[5].split("\t")[2] == "0 / 3" and t[1].split("\t")[4] == "-13.66512000"
    assert sl.mol_of(rows[0]).GetNumAtoms() == b.GetNumAtoms()


def test_xtb_label():
    st = core.XtbSettings(spinpol=True, solvent="water")
    assert sl.xtb_label("GFN2-xTB", st) == "spGFN2-xTB ALPB(water)"
    assert sl.xtb_label("GFN-FF", core.XtbSettings()) == "GFN-FF"


def test_xyz_comment_energy_pysis(tmp_path):
    """pysisyphus writes '  -131.77981821 , ' as the comment line of ts_opt.xyz."""
    from mol3d_bridge import readers
    p = tmp_path / "ts_opt.xyz"
    p.write_text("3\n       -76.12345678 , \nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n")
    assert readers.read_xyz(str(p)).energies == [-76.12345678]
