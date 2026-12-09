"""The accelerated paths give the same numbers as the plain ones."""
import numpy as np

from mol3d_bridge import calcjobs, volume as V


def _wf():
    rng = np.random.default_rng(1)
    shells = []
    coords = np.array([[0.0, 0.0, 0.0], [2.2, 0.3, -0.4], [-1.1, 1.9, 0.8]])
    for c in coords:
        for l, pure in ((0, False), (1, False), (2, True), (2, False), (3, True)):
            shells.append(V.Shell(l, 0, pure, np.array([3.1, 0.7, 0.18]), np.array([0.3, 0.5, 0.4]), c))
    wf = V.Wavefunction([6, 7, 8], coords, shells, 0, np.zeros((1, 1)), np.zeros(1), n_alpha=1, n_beta=1)
    wf.nbf = sum(V.nfunc(s) for s in shells)
    wf.mo_a = rng.normal(size=(3, wf.nbf))
    return wf


def test_separable_equals_pointwise():
    wf = _wf()
    g, _ = V.auto_grid(wf.coords, spacing=0.4)
    ev = V.Evaluator(wf, thresh=1e-14)
    P = wf.mo_a[:2].T @ wf.mo_a[:2]
    jobs = [("a", "mo", wf.mo_a[0]), ("b", "mo", wf.mo_a[2]), ("d", "density", P)]
    a, b = ev.fields(g, jobs, method="points"), ev.fields(g, jobs)
    for k in a:
        assert np.abs(a[k] - b[k]).max() < 1e-7 * max(1.0, np.abs(a[k]).max()), k


def test_isosurface_closed_and_oriented():
    g = V.Grid(np.array([-3.0, -3.0, -3.0]), np.eye(3) * 0.2, (31, 31, 31))
    x = np.arange(31) * 0.2 - 3
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    f = np.exp(-(X ** 2 + Y ** 2 + Z ** 2))
    T, N = V.isosurface(f, g, 0.5)
    r = np.linalg.norm(T.reshape(-1, 3), axis=1) / V.BOHR
    assert abs(r.mean() - np.sqrt(np.log(2))) < 0.02
    n_out = np.einsum("ij,ij->i", N.reshape(-1, 3), T.reshape(-1, 3))
    assert (n_out > 0).mean() > 0.99                  # normals point outwards (towards lower values)


def test_job_inputs_follow_slurm():
    gjf = "%nprocshared=4\n%mem=2GB\n#p opt b3lyp/6-31g(d)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n\n"
    t, _ = calcjobs.fit_input(gjf, "Gaussian", "h2", 32, "150gb")
    assert "%NProcShared=32" in t and "%Mem=135GB" in t and "%chk=h2.chk" in t and "nprocshared=4" not in t
    inp = "! B3LYP def2-SVP Opt PAL8\n%maxcore 100\n* xyz 0 1\nH 0 0 0\nH 0 0 .74\n*\n"
    t, _ = calcjobs.fit_input(inp, "ORCA", "h2", 16, "64gb")
    assert "%pal nprocs 16 end" in t and "%maxcore 3072" in t and "PAL8" not in t
