"""Host–guest inputs / results and diradical character (reference values from PySCF BS-UHF/6-31G for H2)."""
import os

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from mol3d_bridge import calcjobs as J, diradical as D, hostguest as H

DATA = os.path.join(os.path.dirname(__file__), "data", "diradical")


def mk(smi, seed=1):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    AllChem.EmbedMolecule(m, randomSeed=seed)
    return m


def test_uno_occupations_match_pyscf():
    # PySCF UNO occupations of BS-UHF H2: R = 1.5 Å → 1.6356 / 0.3644; R = 4.0 Å → 1.0122 / 0.9878
    for f, hono, luno in (("h2_1.5.molden", 1.6356, 0.3644), ("h2_4.0.molden", 1.0122, 0.9878)):
        o = D.read(os.path.join(DATA, f))
        assert abs(o.occ[0] - hono) < 2e-4 and abs(o.occ[1] - luno) < 2e-4
    ix = D.indices(D.read(os.path.join(DATA, "h2_4.0.molden")))
    assert abs(ix.y[0] - 0.976) < 2e-3 and abs(ix.nu_hg - 1.976) < 2e-3


def test_yamaguchi_and_active_space(tmp_path):
    assert abs(D.yamaguchi(2.0, 0.0)) < 1e-12 and abs(D.yamaguchi(1.0, 1.0) - 1.0) < 1e-12
    f = tmp_path / "cas.out"
    f.write_text("* O   R   C   A *\nN[  4] =   1.90000\nN[  5] =   1.40000\nN[  6] =   0.60000\nN[  7] =   0.10000\n")
    ix = D.indices(D.read(str(f)))
    assert ix.n_el == 4 and abs(ix.y[0] - 0.3103) < 1e-3


def test_hostguest_inputs_and_results(tmp_path):
    host, guest = mk("C1COCCOCCOCCOCCOCCO1"), mk("[NH4+]")
    c, h, g = H.place_guest(host, guest)
    assert H.host_guest(c) == (h, g)
    text, gx = H.docker_input(c, h, g, "guest.xyz")
    assert '%DOCKER' in text and J.needed_files(text, "ORCA") == ["guest.xyz"] and gx.splitlines()[1] == "1 1"
    gj = H.gaussian_cp_input(c, h, g, "wB97XD/def2TZVP")
    assert "counterpoise=2" in gj and "1 1 0 1 1 1" in gj and gj.count("(Fragment=2)") == 5
    oi = H.orca_cp_input(c, h, g, "r2SCAN-3c")
    assert oi.count("$new_job") == 4 and sum(1 for l in oi.splitlines() if l.split() and l.split()[0].endswith(":")) == 47
    f = tmp_path / "b.out"
    f.write_text("* O   R   C   A *\n" + "".join(f"FINAL SINGLE POINT ENERGY   {e}\n"
                                               for e in (-100.050, -60.010, -40.020, -60.000, -40.015)))
    b = H.read_result(str(f))
    assert np.isclose(b.de_cp, -0.02 * H.KCAL) and np.isclose(b.bsse, 0.015 * H.KCAL)
