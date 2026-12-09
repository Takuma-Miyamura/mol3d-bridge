"""Job scripts: NAME/ keeps only the files you look at; the rest stays in the scratch folder.
Runs the real scripts with bash and stand-ins for orca / g16 / formchk."""
import os
import shutil
import stat
import subprocess

import pytest

from mol3d_bridge import calcjobs as cj

FAKE = {
    "orca": '#!/bin/bash\nn=${1%.inp}; touch $n.gbw $n.property.txt $n.bibtex $n.cis $n.hess $n.xyz ${n}_trj.xyz '
            '$n.densities $n.docker.xyz; echo "ORCA TERMINATED NORMALLY"\n',
    "orca_2mkl": "#!/bin/bash\ntouch $1.molden.input\n",
    "orca_2json": "#!/bin/bash\ntouch ${1%.gbw}.json\n",
    "g16": '#!/bin/bash\ncat > /dev/null; touch mol.chk; echo "Normal termination"\n',
    "formchk": "#!/bin/bash\ntouch $2\n",
}

pytestmark = pytest.mark.skipif(shutil.which("bash") is None, reason="needs bash")


def _run(tmp_path, program, inp):
    b = tmp_path / "bin"
    b.mkdir()
    for n, t in FAKE.items():
        (b / n).write_text(t)
        (b / n).chmod(stat.S_IRWXU)
    sub, scr = tmp_path / "calcs", tmp_path / "scr"
    sub.mkdir()
    s = dict(cj.DEFAULTS[program], scratch=str(scr) + "/${SLURM_JOB_ID}", modules="",
             command=str(b / "orca") if cj.is_orca(program) else "g16")
    (sub / "mol.sh").write_text(cj.job_script("mol", s, program))
    (sub / inp).write_text("input\n")
    if cj.is_orca(program):
        (sub / "mol.needs").write_text("")
    (sub / "mol.slurm-5.txt").write_text("")
    env = dict(os.environ, PATH=f"{b}:{os.environ['PATH']}", SLURM_SUBMIT_DIR=str(sub), SLURM_JOB_ID="5")
    r = subprocess.run(["bash", "mol.sh"], cwd=sub, env=env, capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr
    return sorted(os.listdir(sub)), sorted(os.listdir(sub / "mol")), sorted(os.listdir(scr / "5"))


def test_orca_keeps_out_molden_json_inp_slurm(tmp_path):
    top, res, scr = _run(tmp_path, "ORCA", "mol.inp")
    assert top == ["mol"]
    assert res == ["mol.docker.xyz", "mol.inp", "mol.json", "mol.molden.input", "mol.out", "mol.slurm-5.txt"]
    for f in ("mol.gbw", "mol.hess", "mol.cis", "mol.bibtex", "mol.property.txt", "mol.sh", "mol.needs"):
        assert f in scr


def test_gaussian_keeps_log_gjf_fchk_slurm(tmp_path):
    top, res, scr = _run(tmp_path, "Gaussian", "mol.gjf")
    assert top == ["mol"]
    assert res == ["mol.fchk", "mol.gjf", "mol.log", "mol.slurm-5.txt"]
    assert scr == ["mol.chk", "mol.sh"]
