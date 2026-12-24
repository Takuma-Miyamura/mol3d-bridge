"""1.19.1: templates keep charge, multiplicity and the exact keywords; keyword edits survive rebuilds."""
import os
from PySide6.QtCore import QSettings
from PySide6.QtWidgets import QApplication
from rdkit import Chem
from rdkit.Chem import AllChem

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
app = QApplication.instance() or QApplication([])


def _mol(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    AllChem.EmbedMolecule(m, randomSeed=1)
    return m


def test_edits_and_template(tmp_path):
    from mol3d_bridge.input_dialog import InputDialog

    class Orca(InputDialog):
        program = "ORCA"

    st = QSettings(str(tmp_path / "s.ini"), QSettings.IniFormat)
    d = Orca(None, _mol("CCO"), 0, st, "ethanol")
    assert "TightSCF" in d.route.text()
    d.route.setText(d.route.text().replace(" TightSCF", "") + " VeryTightOpt")
    d._route_edited()
    d.mult.setValue(3)
    d.charge.setValue(1)
    d.method.setCurrentText("B3LYP D3BJ def2-SVP")
    assert d.route.text() == "! B3LYP D3BJ def2-SVP Opt VeryTightOpt"
    d.templates.save("t", d.template_state())
    d2 = Orca(None, _mol("c1ccccc1O"), 0, st, "phenol")
    d2.apply(d2.templates.all()["t"])
    assert (d2.charge.value(), d2.mult.value()) == (1, 3) and d2.route.text() == d.route.text()
    assert "* xyz 1 3" in d2.text() and d2.title.text() == "phenol"
    d2.reset_route()
    assert "TightSCF" in d2.route.text()


def test_job_name_from_title(tmp_path):
    from mol3d_bridge.input_dialog import InputDialog
    st = QSettings(str(tmp_path / "s.ini"), QSettings.IniFormat)
    d = InputDialog(None, _mol("CC=O"), 0, st, "C2H4O")
    assert d.job_name() == "C2H4O"
    d.title.setText("3rd-gen C2 TS opt")
    assert d.job_name() == "3rd-gen_C2_TS_opt"
