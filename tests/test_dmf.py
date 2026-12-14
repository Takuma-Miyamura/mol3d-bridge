"""DMF (PyDMF) option of the TS search: inputs and the pysisyphus refinement step."""
import json
import os

from mol3d_bridge import dmf, ts


def test_inputs_and_tsopt_yaml(tmp_path):
    s = ts.TSSettings(pal=8, charge=-1, mult=2, solvent="water", gfn=2)
    dmf.write_inputs(str(tmp_path), s, dmf.DMFSettings(nmove=7, beta=15.0, tol="tight"), "/opt/xtb/bin/xtb")
    p = json.load(open(tmp_path / "dmf_settings.json"))
    assert p["nmove"] == 7 and p["beta"] == 15.0 and p["tol"] == "tight" and p["xtb"] == "/opt/xtb/bin/xtb"
    assert p["charge"] == -1 and p["mult"] == 2 and p["solvent"] == "water"
    code = open(tmp_path / "dmf_run.py").read()
    compile(code, "dmf_run.py", "exec")
    assert "DirectMaxFlux" in code and "interpolate_fbenm" in code and "dmf_ts_guess.xyz" in code
    y = dmf.tsopt_yaml(s)
    assert "fn: dmf_ts_guess.xyz" in y and "tsopt:" in y and "irc:" in y and "cos:" not in y
    assert "alpb: water" in y and "mult: 2" in y


def test_micromamba_pins():
    assert set(dmf.MICROMAMBA) == {"win", "linux", "mac-arm", "mac-x86"}
    assert all(len(sha) == 64 for _, sha in dmf.MICROMAMBA.values())
    assert dmf.find_dmf_python("/nonexistent") is None


def test_dmf_guess_is_a_ts_result(tmp_path):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(m, randomSeed=1)
    pos = m.GetConformer().GetPositions()
    with open(tmp_path / "dmf_ts_guess.xyz", "w") as fh:
        fh.write(f"{m.GetNumAtoms()}\n-154.1234567890\n")
        for a, (x, y, z) in zip(m.GetAtoms(), pos):
            fh.write(f"{a.GetSymbol()} {x:.6f} {y:.6f} {z:.6f}\n")
    r = ts.collect_results(str(tmp_path), m)
    assert r.ts is not None and r.files["ts"] == "dmf_ts_guess.xyz" and abs(r.energies["ts"] + 154.123456789) < 1e-6
    assert ts.current_stage(str(tmp_path))[0] == "tsopt"
