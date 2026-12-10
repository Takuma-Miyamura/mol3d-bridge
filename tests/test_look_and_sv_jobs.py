"""View / appearance looks and templates; newest Gaussian/ORCA output of StrainViz jobs."""
import os
import time

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("MOL3D_NO_GPU", "1")

from PySide6.QtCore import QSettings  # noqa: E402
from PySide6.QtGui import QImage, QPainter  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402

from mol3d_bridge import cluster as C  # noqa: E402


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def _render(view, w=200, h=160):
    img = QImage(w, h, QImage.Format_ARGB32)
    p = QPainter(img)
    view._paint(p, w, h, None)
    p.end()
    return img


def _view(app):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from mol3d_bridge.app import MolView
    MolView.use_gpu = False
    m = Chem.AddHs(Chem.MolFromSmiles("OC(=O)CN"))
    AllChem.EmbedMolecule(m, randomSeed=1)
    v = MolView()
    v.resize(200, 160)
    v.set_molecule(m)
    return v


def test_templates_roundtrip(tmp_path, app):
    from mol3d_bridge import look
    st = QSettings(str(tmp_path / "s.ini"), QSettings.IniFormat)
    assert "Chemcraft-like (matte, pastel)" in look.templates(st)
    lk = look.full({"spec": 0.1, "colors": {"C": "#123456"}, "atom_alpha": 0.4})
    look.save_template("Mine", lk, st)
    got = look.templates(st)["Mine"]
    assert got["spec"] == 0.1 and got["colors"]["C"] == "#123456" and got["atom_alpha"] == 0.4
    st.setValue("looks/default", "Mine")
    assert look.initial(st)["colors"]["C"] == "#123456"
    look.delete_template("Mine", st)
    assert "Mine" not in look.templates(st)
    assert look.initial(st) == look.full()            # default template gone → program default


def test_look_changes_picture(app):
    from mol3d_bridge import look
    v = _view(app)
    a = _render(v)
    look.apply(v, look.full({"colors": {"O": "#00ff00", "C": "#ff00ff"}}))
    b = _render(v)
    assert a != b
    look.apply(v, look.full({"background": "#000000"}))
    assert _render(v).pixelColor(2, 150).name() == "#000000"
    look.apply(v, look.full({"atom_alpha": 0.3, "bond_alpha": 0.3}))
    c = _render(v)
    look.apply(v, look.full({"atom_scale": 1.8, "bond_scale": 2.0, "spec": 1.1, "shin": 150, "amb": 0.1}))
    d = _render(v)
    assert len({a.cacheKey(), c.cacheKey(), d.cacheKey()}) == 3 and c != d != a


def test_dialog_live_and_apply_all(app):
    from mol3d_bridge import look
    v1, v2 = _view(app), _view(app)
    d = look.LookDialog(v1)
    d.spec.setValue(0.05)
    d.atom_alpha.setValue(0.5)
    d.style.setCurrentText("Sticks")
    assert v1.look["spec"] == pytest.approx(0.05) and v1.look["atom_alpha"] == pytest.approx(0.5)
    assert v1.style == "Sticks"
    d._apply_all()
    assert v2.look["spec"] == pytest.approx(0.05) and v2.style == "Sticks"
    d.close()


def test_newest_output_orca_and_gaussian(tmp_path):
    b = C.LocalBackend()
    root = tmp_path / "proj"
    w = root / "orca" / "mol"
    w.mkdir(parents=True)
    (w / "mol_frag1.out").write_text("ORCA frag1")
    time.sleep(0.02)
    (w / "mol_frag2.out").write_text("ORCA TERMINATED NORMALLY")
    (w / "slurm-1.out").write_text("slurm")
    p = C.Project(b, str(root))
    job = {"id": "1", "kind": "strainviz", "engine": "ORCA", "molecule": "mol", "work": str(w), "submitted": 0}
    name, txt = p.newest_output(job)
    assert name == "mol_frag2.out" and "TERMINATED" in txt and p.job_program(job) == "ORCA"
    g = root / "input" / "mol"
    g.mkdir(parents=True)
    (g / "mol_frag1.out").write_text("Gaussian")
    gjob = {"id": "2", "kind": "strainviz", "molecule": "mol", "submitted": 0}
    assert p.newest_output(gjob)[0] == "mol_frag1.out" and p.job_program(gjob) == "Gaussian"
    o = root / "opt"
    o.mkdir()
    (o / "mol.out").write_text("ORCA opt")
    ojob = {"id": "3", "kind": "opt", "engine": "ORCA", "molecule": "mol", "log": str(o / "mol.out"), "submitted": 0}
    assert p.newest_output(ojob) == ("mol.out", "ORCA opt")


def test_single_bonds_only(app):
    from mol3d_bridge import look
    v = _view(app)                      # glycine: one C=O double bond
    assert look.current(v)["orders"] is True
    a = _render(v)
    v.set_orders(False)
    assert v.look["orders"] is False and _render(v) != a
    assert look.templates()["Simple ball & stick (single bonds only)"]["orders"] is False


def test_atom_numbers_orca_or_gaussian(app, tmp_path, monkeypatch):
    from mol3d_bridge.app import MolView
    v = _view(app)
    m = v.fill_label_menu(v._lab_menu)
    names = [a.text() for a in m.actions() if a.text()]
    assert "Numbering as ORCA  (first atom = 0)" in names and "Numbering as Gaussian  (first atom = 1)" in names
    [a for a in m.actions() if a.text().startswith("Numbering as Gaussian")][0].trigger()
    assert v.index_base == 1 and v.labels == "symindex" and MolView.numbering() == 1
    assert MolView().index_base == 1                          # new views follow the saved choice
    a = _render(v)
    v.set_numbering(0)
    assert MolView.numbering() == 0 and _render(v) != a        # other numbers drawn
