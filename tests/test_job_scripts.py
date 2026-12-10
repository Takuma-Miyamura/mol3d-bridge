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


def test_strainviz_orca_runs_fragments_side_by_side(tmp_path):
    from mol3d_bridge import cluster as C
    assert C.parallel_split(24, 5) == (3, 8) and C.parallel_split(8, 5) == (1, 8) and C.parallel_split(4, 2) == (1, 4)
    b = tmp_path / "bin"
    b.mkdir()
    trace = tmp_path / "trace"
    (b / "orca").write_text("#!/bin/bash\nn=${1%.inp}\n"
                            f"echo \"$(date +%s.%N) start $n $(grep -o 'nprocs [0-9]*' $1)\" >> {trace}\n"
                            "sleep 1; touch $n.xyz ${n}_trj.xyz $n.gbw; echo 'ORCA TERMINATED NORMALLY'\n")
    (b / "orca").chmod(stat.S_IRWXU)
    frags = [f"m_frag{i}" for i in range(1, 6)]
    s = dict(cores="24", time="1:00:00", memory="48GB", orca_keywords="r2SCAN-3c", orca_module="",
             orca_command=str(b / "orca"), scratch=str(tmp_path / "scr"))
    work = tmp_path / "root" / "orca" / "m"
    work.mkdir(parents=True)
    for f in frags:
        (work / f"{f}_protonopt.inp").write_text("! x Opt\n%pal nprocs 8 end\n")
        (work / f"{f}.inp").write_text("! x Opt\n%pal nprocs 8 end\n")
    (tmp_path / "job.sh").write_text(C.orca_job_script(str(tmp_path / "root"), "m", frags, s))
    r = subprocess.run(["bash", str(tmp_path / "job.sh")], capture_output=True, text=True, timeout=120,
                       env=dict(os.environ, SLURM_JOB_ID="1"))
    assert r.stdout.count("ORCA run done") == 5 and "3 fragment(s) at a time × 8 cores" in r.stdout
    starts = sorted(float(l.split()[0]) for l in trace.read_text().splitlines())
    assert starts[2] - starts[0] < 0.8                      # three fragments started together
    names = os.listdir(work)
    assert all(f"{f}.out" in names and f"{f}.xyz" in names for f in frags) and not any(n.endswith(".gbw") for n in names)


def test_strainviz_orca_out_of_memory_runs_again_with_all_cores(tmp_path):
    """frag3 is killed for memory with 8 cores (as on RAMSES: 'exited on signal 9 (Killed)') → it runs again alone
    with all cores at the end and the job still finishes all fragments."""
    from mol3d_bridge import cluster as C
    b = tmp_path / "bin"
    b.mkdir()
    (b / "orca").write_text(
        "#!/bin/bash\nn=${1%.inp}; np=$(grep -o 'nprocs [0-9]*' $1 | awk '{print $2}')\n"
        "if [[ $n == frag3* && $np -lt 32 ]]; then echo 'Warning (ORCA_SCF): Not enough memory available!';"
        " echo 'mpirun noticed that process rank 0 with PID 1 on node x exited on signal 9 (Killed).';"
        " echo 'ORCA finished by error termination in LEANSCF'; exit 1; fi\n"
        "touch $n.xyz ${n}_trj.xyz; echo \"np=$np\"; echo 'ORCA TERMINATED NORMALLY'\n")
    (b / "orca").chmod(stat.S_IRWXU)
    frags = [f"frag{i}" for i in range(1, 5)]
    s = dict(cores="32", time="1:00:00", memory="20gb", orca_keywords="r2SCAN-3c", orca_module="",
             orca_command=str(b / "orca"), scratch=str(tmp_path / "scr"))
    work = tmp_path / "root" / "orca" / "m"
    work.mkdir(parents=True)
    for f in frags:
        (work / f"{f}_protonopt.inp").write_text("! x Opt\n%pal nprocs 8 end\n%maxcore 480\n")
        (work / f"{f}.inp").write_text("! x Opt\n%pal nprocs 8 end\n%maxcore 480\n")
    (tmp_path / "job.sh").write_text(C.orca_job_script(str(tmp_path / "root"), "m", frags, s))
    r = subprocess.run(["bash", str(tmp_path / "job.sh")], capture_output=True, text=True, timeout=120,
                       env=dict(os.environ, SLURM_JOB_ID="1"))
    assert r.stdout.count("ORCA run done") == 4, r.stdout
    assert "frag3 ran out of memory with 8 cores" in r.stdout and "failed" not in r.stdout
    assert "np=32" in (work / "frag3.out").read_text()
    info = C.parse_log(r.stdout, 4) if hasattr(C, "parse_log") else None
    if info:
        assert not info["failed"] and info["gauss"] == 4
