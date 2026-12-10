"""Structures from .wfn / .wfx / ORCA .hess / .mol2; helpful message for binary .chk / .gbw."""
import os

import numpy as np
import pytest

from mol3d_bridge import core

# water, bohr: O (0, 0, 0.2214), H (0, ±1.4304, -0.8857)  →  O–H 0.9573 Å
WFN = """water
GAUSSIAN              7 MOL ORBITALS     21 PRIMITIVES        3 NUCLEI
  O    1    (CENTRE  1)   0.00000000  0.00000000  0.22140000  CHARGE =  8.0
  H    2    (CENTRE  2)   0.00000000  1.43040000 -0.88570000  CHARGE =  1.0
  H    3    (CENTRE  3)   0.00000000 -1.43040000 -0.88570000  CHARGE =  1.0
CENTRE ASSIGNMENTS    1  1  1
"""
WFX = """<Title>
water
</Title>
<Number of Nuclei>
3
</Number of Nuclei>
<Atomic Numbers>
8 1 1
</Atomic Numbers>
<Nuclear Cartesian Coordinates>
0.0 0.0 0.2214
0.0 1.4304 -0.8857
0.0 -1.4304 -0.8857
</Nuclear Cartesian Coordinates>
"""
HESS = """
$orca_hessian_file

$atoms
3
 O     15.99900      0.000000   0.000000   0.221400
 H      1.00800      0.000000   1.430400  -0.885700
 H      1.00800      0.000000  -1.430400  -0.885700

$end
"""
MOL2 = """@<TRIPOS>MOLECULE
water
 3 2 0 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
      1 O1          0.0000    0.0000    0.1172 O.3     1  HOH1        0.0000
      2 H1          0.0000    0.7569   -0.4687 H       1  HOH1        0.0000
      3 H2          0.0000   -0.7569   -0.4687 H       1  HOH1        0.0000
@<TRIPOS>BOND
     1     1     2    1
     2     1     3    1
"""


@pytest.mark.parametrize("ext,text", [(".wfn", WFN), (".wfx", WFX), (".hess", HESS), (".mol2", MOL2)])
def test_water(tmp_path, ext, text):
    f = tmp_path / ("w" + ext)
    f.write_text(text)
    m = core.load_file(str(f))
    assert [a.GetSymbol() for a in m.GetAtoms()] == ["O", "H", "H"]
    p = m.GetConformer().GetPositions()
    assert np.linalg.norm(p[0] - p[1]) == pytest.approx(0.957, abs=0.01)
    assert m.GetNumBonds() == 2


@pytest.mark.parametrize("name,hint", [("job.chk", "formchk job.chk"), ("job.gbw", "orca_2mkl job -molden")])
def test_binary_help(tmp_path, name, hint):
    f = tmp_path / name
    f.write_bytes(b"\x00\x01binary")
    with pytest.raises(ValueError, match=hint):
        core.load_file(str(f))


def test_molden_fast_reader_progress_and_indented_headers(tmp_path):
    from mol3d_bridge import readers
    src = os.path.join(os.path.dirname(__file__), "data", "nci", "water_dimer.molden")
    st, wf = readers.read_molden(src)
    seen = []
    st2, wf2 = readers.read_molden(src, progress=seen.append)
    assert seen and max(seen) <= 1 and np.allclose(wf.mo_a, wf2.mo_a)
    txt = open(src).read().replace("\n[", "\n  [")                  # indented [Section] lines
    p = tmp_path / "indented.molden"
    p.write_text(txt)
    st3, wf3 = readers.read_molden(str(p))
    assert np.allclose(wf.mo_a, wf3.mo_a) and np.allclose(wf.e_a, wf3.e_a)


def test_staffane_bridgeheads_no_valence_error():
    """Bicyclo[1.1.1]pentane bridgeheads are 1.9 Å apart: bonding by distance gave a 5-bonded carbon and the
    error 'Explicit valence for atom # … C, 5, is greater than permitted'. Now the cross-cage contact is dropped."""
    from rdkit import Chem
    from mol3d_bridge import readers
    st, _ = readers.read(os.path.join(os.path.dirname(__file__), "data", "formats_staffane.gjf"))
    m = core.mol_from_xyz(st.xyz())
    ref = Chem.MolFromSmiles("c1ccc(cc1)C12CC(C1)(C2)C12CC(C1)(C2)c1ccccc1")
    assert Chem.MolToSmiles(Chem.RemoveHs(m), isomericSmiles=False) == Chem.MolToSmiles(ref, isomericSmiles=False)


def test_repair_never_raises():
    from rdkit import Chem
    bad = Chem.MolFromSmiles("C(C)(C)(C)(C)C", sanitize=False)          # 5-bonded carbon, no coordinates
    m, note = core.repair(bad)
    assert m.GetNumAtoms() == 6 and note
