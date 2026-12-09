"""Mol3D Bridge's StrainViz analysis (used for ORCA) reproduces the original StrainViz on Gaussian outputs."""
import glob
import gzip
import os
import shutil

from mol3d_bridge import strain_engine as E

D = os.path.join(os.path.dirname(__file__), "data", "strainviz_cpp5")


def _read(p):
    out = {}
    for l in open(p):
        if l.strip():
            v, b = l.split(" ", 1)
            out[tuple(sorted(int(x) for x in b.strip(" []\n").split(",")))] = float(v) * E.HARTREE_KCAL
    return out


import pytest


@pytest.mark.parametrize("trim,ref,total", [(False, "ref", 107.045), (True, "ref_fixed", 109.149)])
def test_same_as_strainviz(tmp_path, trim, ref, total):
    """trim=False: StrainViz before its July 2026 trimming fix; trim=True (default): current StrainViz."""
    outs = {}
    for gz in glob.glob(os.path.join(D, "frag*.out.gz")):
        p = tmp_path / os.path.basename(gz)[:-3]
        with gzip.open(gz, "rb") as a, open(p, "wb") as b:
            shutil.copyfileobj(a, b)
        outs[os.path.join(D, os.path.basename(gz)[:-7] + ".xyz")] = str(p)
    totals, notes = E.analyse_folder(os.path.join(D, "cpp5.xyz"), outs, str(tmp_path / "out"), "cpp5", "Gaussian",
                                     log=lambda m: None, trim=trim)
    for f in ("total_force", "bond_total", "angle_total", "dihedral_total"):
        r, mine = _read(os.path.join(D, ref, f + ".txt")), _read(str(tmp_path / "out" / (f + ".txt")))
        assert set(r) == set(mine), f
        assert max(abs(r[b] - mine[b]) for b in r) < 0.005, f        # kcal/mol per bond
    assert abs(totals["total"] - total) < 0.01
