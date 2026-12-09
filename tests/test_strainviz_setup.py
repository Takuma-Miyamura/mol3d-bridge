"""Setting up StrainViz on the cluster (LocalBackend in a temporary HOME, no network)."""
import os
import zipfile

from mol3d_bridge import cluster as C

OLD_BASH = "#!bin/bash\nset -e\npython scripts/proton_opt.py $1 $2 $3\nmodule load gaussian\n" \
           "g09 < \"$f.inp\" > \"$f.out\"\npython scripts/StrainViz.py $1\n"


def _zip(tmp_path, fixed=True):
    z = tmp_path / "sv.zip"
    with zipfile.ZipFile(z, "w") as f:
        f.writestr("StrainViz-master/StrainViz.bash", OLD_BASH)
        f.writestr("StrainViz-master/scripts/StrainViz.py", "print('sv')\n")
        f.writestr("StrainViz-master/scripts/bond_scripts.py",
                   "bond_atoms.append(line[1])\n" if fixed else "bond_atoms.append(bond_forces[1])\n")
        f.writestr("StrainViz-master/input/example.xyz", "x")
        f.writestr("StrainViz-master/../evil", "x")
    return z


def _backend(tmp_path, monkeypatch, zipfile_):
    home = tmp_path / "home"
    home.mkdir()
    b = C.LocalBackend(env=dict(os.environ, HOME=str(home)))
    real = b.run
    b.run = lambda cmd, timeout=60: (1, "", "offline") if "git clone" in cmd else real(cmd, timeout)
    monkeypatch.setattr(C, "STRAINVIZ_ZIP", zipfile_.as_uri())
    return b, home


def test_setup_with_code_via_upload(tmp_path, monkeypatch):
    b, home = _backend(tmp_path, monkeypatch, _zip(tmp_path))
    root, how = C.Project.setup(b, "", True, "g16")
    assert root == str(home / "StrainViz-master") and "uploaded" in how
    assert C.Project.find_root(b, "") == root and C.Project(b, root).has_code()
    bash = open(os.path.join(root, "StrainViz.bash")).read()
    assert bash.startswith("#!/bin/bash") and "g09" not in bash and "module load gaussian" not in bash
    assert bash.count("python3 scripts/") == 2
    assert not os.path.exists(os.path.join(root, "input", "example.xyz"))        # only code, no examples
    assert not (tmp_path / "evil").exists()


def test_orca_only_and_update(tmp_path, monkeypatch):
    b, home = _backend(tmp_path, monkeypatch, _zip(tmp_path, fixed=True))
    root, how = C.Project.setup(b, "proj", False)
    p = C.Project(b, root)
    assert C.Project.find_root(b, "proj") == root and not p.has_code() and "ORCA" in how
    os.makedirs(os.path.join(root, "scripts"))
    open(os.path.join(root, "StrainViz.bash"), "w").write(OLD_BASH)
    open(os.path.join(root, "scripts", "StrainViz.py"), "w").write("old")
    open(os.path.join(root, "scripts", "bond_scripts.py"), "w").write("bond_atoms.append(bond_forces[1])\n")
    assert p.has_code() and p.code_outdated()
    old, how = p.update_code()
    assert not p.code_outdated() and os.path.isdir(old)
    assert open(os.path.join(root, "StrainViz.bash")).read() == OLD_BASH        # their script untouched
