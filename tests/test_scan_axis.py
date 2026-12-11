"""Scan plots: x = the scanned bond / angle / dihedral (read from the Gaussian or ORCA output)."""
import numpy as np
import pytest

from mol3d_bridge import qcout


@pytest.mark.parametrize("text,kind,atoms", [
    (" The following ModRedundant input section has been read:\n D       3       4       9      10 S  12 30.000\n \n",
     "dihedral", [2, 3, 8, 9]),
    (" The following ModRedundant input section has been read:\n B       1       2 S  10 0.1000\n \n", "bond", [0, 1]),
    (" The following ModRedundant input section has been read:\n B 5 6 F\n A 1 2 3 S 8 5.0\n \n", "angle", [0, 1, 2]),
    ("|  9> %geom Scan\n| 10> B 0 1 = 1.0, 2.0, 11\n", "bond", [0, 1]),
    ("    *    Relaxed Surface Scan    *\n\n        Angle (  4,   0,   1):   range= 100 .. 120  steps = 5\n",
     "angle", [4, 0, 1]),
    ("    *    Relaxed Surface Scan    *\n\n        Dihedral (  9,   8,   3,   2):   range=   0 .. 360  steps = 12\n",
     "dihedral", [9, 8, 3, 2]),
])
def test_scan_coordinate(tmp_path, text, kind, atoms):
    p = tmp_path / "x.out"
    p.write_text("header\n" + text + "rest\n")
    c = qcout.scan_coordinate(str(p))
    assert c == {"kind": kind, "atoms": atoms}


def test_parameter_scan_values(tmp_path):
    p = tmp_path / "x.out"
    p.write_text("".join(f"   TRAJECTORY STEP   {i + 1}\n                 D7  :   {v:.8f}\n" for i, v in enumerate([0, 30, 60])))
    assert qcout.scan_coordinate(str(p)) == {"kind": "parameter", "name": "D7", "values": [0.0, 30.0, 60.0]}


def test_measure():
    x = np.array([[0, 0, 0], [1.5, 0, 0], [1.5, 1.2, 0], [1.5, 1.2, 1.0]], float)
    assert qcout.measure(x, "bond", [0, 1]) == pytest.approx(1.5)
    assert qcout.measure(x, "angle", [0, 1, 2]) == pytest.approx(90)
    assert abs(qcout.measure(x, "dihedral", [0, 1, 2, 3])) == pytest.approx(90)
