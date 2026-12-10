"""StrainViz Jobs ▸ Remove…: files go to the scratch space, the job leaves the list, shared folders stay."""
import os

import pytest

from mol3d_bridge import cluster as C


def _proj(tmp_path):
    root = tmp_path / "sv"
    for d in ("logs", ".svui/jobscripts", "orca/m", "output/m_ORCA", "input/m", "optimizations/m"):
        (root / d).mkdir(parents=True)
    for f, t in {"logs/strainviz_sv_orca_m_11.log": "log", ".svui/jobscripts/m_orca.sh": "#!",
                 "orca/m/frag1.out": "out", "output/m_ORCA/m_total.pml": "pml", "input/m/frag1.xyz": "xyz",
                 "input/m.xyz": "xyz", "optimizations/m/m.out": "opt", "logs/opt_m_10.log": "x"}.items():
        (root / f).write_text(t)
    p = C.Project(C.LocalBackend(), str(root))
    p.REMOVED = str(tmp_path / "scratch" / "strainviz-removed-calculations")
    jobs = [{"id": "11", "kind": "strainviz", "engine": "ORCA", "molecule": "m", "work": str(root / "orca/m"),
             "result": "m_ORCA", "log": str(root / "logs/strainviz_sv_orca_m_11.log"),
             "script": str(root / ".svui/jobscripts/m_orca.sh"), "submitted": 0},
            {"id": "10", "kind": "opt", "engine": "ORCA", "molecule": "m", "log": str(root / "optimizations/m/m.out"),
             "submitted": 0}]
    p._save_jobs(jobs)
    for j in jobs:
        p.state[j["id"]] = {"state": "COMPLETED"}
    return p, root, jobs


def test_remove_orca_job_moves_files_to_scratch(tmp_path):
    p, root, jobs = _proj(tmp_path)
    dest, moved = p.remove_job(jobs[0])
    assert dest.startswith(p.REMOVED) and dest.endswith("_m_11")
    assert set(moved) == {"logs/strainviz_sv_orca_m_11.log", ".svui/jobscripts/m_orca.sh", "output/m_ORCA", "orca/m"}
    assert (tmp_path / "scratch").exists() and os.path.isfile(os.path.join(dest, "orca/m/frag1.out"))
    assert not (root / "orca/m").exists() and not (root / "output/m_ORCA").exists()
    assert (root / "input/m/frag1.xyz").exists() and (root / "optimizations/m/m.out").exists()   # not this job's
    assert [j["id"] for j in p.jobs()] == ["10"]
    assert os.path.isfile(os.path.join(dest, "README.txt"))


def test_shared_result_folder_stays_with_the_newer_job(tmp_path):
    p, root, jobs = _proj(tmp_path)
    newer = dict(jobs[0], id="12", log=str(root / "logs/strainviz_sv_orca_m_12.log"))
    p._save_jobs([newer] + jobs)
    p.state["12"] = {"state": "COMPLETED"}
    dest, moved = p.remove_job(jobs[0])
    assert "output/m_ORCA" not in moved and "orca/m" not in moved and (root / "output/m_ORCA").exists()


def test_running_job_is_not_removed(tmp_path):
    p, root, jobs = _proj(tmp_path)
    p.state["11"] = {"state": "RUNNING"}
    p.job_state = lambda j: p.state[j["id"]]
    with pytest.raises(C.ClusterError, match="cancel it first"):
        p.remove_job(jobs[0])
    assert (root / "orca/m").exists()


def test_gaussian_job_keeps_fragment_xyz(tmp_path):
    p, root, jobs = _proj(tmp_path)
    (root / "input/m/frag1.log").write_text("gaussian")
    (root / "input/m/frag1.chk").write_text("chk")
    (root / "output/m").mkdir()
    g = {"id": "9", "molecule": "m", "log": str(root / "logs/strainviz_m_9.log"), "submitted": 0}
    (root / "logs/strainviz_m_9.log").write_text("x")
    p._save_jobs(jobs + [g])
    p.state["9"] = {"state": "COMPLETED"}
    dest, moved = p.remove_job(g)
    assert {"input/m/frag1.log", "input/m/frag1.chk", "output/m", "logs/strainviz_m_9.log"} <= set(moved)
    assert (root / "input/m/frag1.xyz").exists() and not (root / "input/m/frag1.log").exists()
