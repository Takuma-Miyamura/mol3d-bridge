"""NCI analysis (water dimer RHF/6-31G*, PySCF) and the calculation guide."""
import os

import numpy as np

from mol3d_bridge import guide, inputs, nci, readers

DATA = os.path.join(os.path.dirname(__file__), "data", "nci")


def test_water_dimer_hydrogen_bond_spike():
    _, wf = readers.read_molden(os.path.join(DATA, "water_dimer.molden"))
    r = nci.compute(wf, 0.10)
    assert abs(r.rho.sum() * r.grid.dv - 20) < 0.5                  # electrons on the grid
    x, y = nci.scatter(r, 0.5)
    assert len(x) and -0.032 < x.min() < -0.015 and x.max() < 0.0  # one attractive H-bond spike
    sf = nci.surface(r)
    assert sf is not None and sf["vcolors"].shape == sf["tris"].shape
    assert sf["vcolors"][..., 2].mean() > sf["vcolors"][..., 0].mean()   # blue, not red


def test_guide_covers_every_job_with_references():
    for job, _ in inputs.JOBS:
        k = guide.JOB_TOPIC.get(job, "missing")
        assert k is None or k in guide.GUIDE, job
    for key, g in guide.GUIDE.items():
        assert g["title"] and g["what"] and g["example"] and g["setup"], key
        assert "<h3>" in guide.html_for(key)
