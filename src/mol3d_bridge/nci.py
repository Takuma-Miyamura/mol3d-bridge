"""NCI (non-covalent interaction) analysis, as in NCIPLOT and Multiwfn.

Reduced density gradient   s(r) = |∇ρ| / (2 (3π²)^(1/3) ρ^(4/3))
Low s at low ρ marks a non-covalent contact. The sign of λ2 (second eigenvalue of the density Hessian)
tells its kind: sign(λ2)ρ < 0 attractive (H-bond, blue), ≈ 0 van der Waals (green), > 0 steric
repulsion / ring strain (red).

The density comes from the wavefunction (.fchk / .molden) on a regular grid; its gradient and Hessian are
taken by central differences on that grid (fine enough at the default 0.1 Å spacing for the picture and the
scatter plot). Isosurface s = 0.5 a.u. with ρ < 0.05 a.u. (NCIPLOT defaults), colored by sign(λ2)ρ.

References: E. R. Johnson et al., J. Am. Chem. Soc. 2010, 132, 6498; J. Contreras-García et al., J. Chem.
Theory Comput. 2011, 7, 625 (NCIPLOT); T. Lu, F. Chen, J. Comput. Chem. 2012, 33, 580 (Multiwfn)."""
from __future__ import annotations

import math
import os
from dataclasses import dataclass

import numpy as np

from . import volume as V

CS = 1.0 / (2.0 * (3.0 * math.pi ** 2) ** (1.0 / 3.0))


@dataclass
class NCIResult:
    grid: V.Grid
    rho: np.ndarray            # a.u.
    s: np.ndarray              # reduced density gradient (100 where ρ > cutoff)
    sl2rho: np.ndarray         # sign(λ2)ρ, a.u. (0 where not computed)
    numbers: list
    coords: np.ndarray         # bohr
    source: str


def density_matrix(wf):
    """Total SCF density in the AO basis (from the file, or from the occupied orbitals)."""
    if wf.P_total is not None:
        return wf.P_total
    Ca = wf.mo_a[:wf.n_alpha]
    if wf.mo_b is None:
        nocc = (wf.n_alpha + wf.n_beta) // 2 if wf.n_beta else wf.n_alpha
        Cd = wf.mo_a[:nocc]
        return 2.0 * Cd.T @ Cd
    Cb = wf.mo_b[:wf.n_beta]
    return Ca.T @ Ca + Cb.T @ Cb


def nci_grid(coords, spacing_A=0.10, margin_A=2.5, max_points=6_000_000, atoms=None):
    """Box around the atoms (or around a chosen subset, e.g. the host–guest contact)."""
    c = coords if atoms is None else coords[list(atoms)]
    lo = c.min(axis=0) - margin_A / V.BOHR
    hi = c.max(axis=0) + margin_A / V.BOHR
    sp = spacing_A / V.BOHR
    while True:
        shape = tuple(int(math.ceil(x / sp)) + 1 for x in hi - lo)
        if np.prod(shape) <= max_points:
            break
        sp *= 1.08
    return V.Grid(lo, np.eye(3) * sp, shape)


def analyse(rho, grid, rho_cut=0.05, s_max=2.0):
    """(s, sign(λ2)ρ) from ρ on an axis-aligned grid."""
    h = np.diag(grid.axes)
    gx, gy, gz = np.gradient(rho, *h)
    g = np.sqrt(gx * gx + gy * gy + gz * gz)
    r = np.maximum(rho, 1e-12)
    s = CS * g / r ** (4.0 / 3.0)
    s[rho > rho_cut] = 100.0
    s[rho < 1e-7] = 100.0                         # far from the molecule: no information
    sl = np.zeros_like(rho)
    m = s < s_max                                  # λ2 only where it is needed
    if m.any():
        idx = np.nonzero(m)
        H = np.empty((len(idx[0]), 3, 3))
        comps = (gx, gy, gz)
        for a in range(3):
            da = np.gradient(comps[a], *h)
            for b in range(a, 3):
                H[:, a, b] = H[:, b, a] = da[b][idx]
        lam = np.linalg.eigvalsh(H)                # ascending → λ2 is the middle one
        sl[idx] = np.sign(lam[:, 1]) * rho[idx]
    return s, sl


def compute(wf, spacing_A=0.10, rho_cut=0.05, progress=None, cancel=None, atoms=None, margin_A=2.5):
    if cancel is not None and hasattr(cancel, "is_set"):
        cancel = cancel.is_set
    grid = nci_grid(wf.coords, spacing_A, margin_A, atoms=atoms)
    ev = V.Evaluator(wf)
    rho = ev.fields(grid, [("rho", "density", density_matrix(wf))], progress, cancel)["rho"]
    s, sl = analyse(rho, grid, rho_cut)
    return NCIResult(grid, rho, s, sl, list(wf.numbers), np.asarray(wf.coords), wf.source or "")


def bgr(values, lo=-0.035, hi=0.02):
    """NCIPLOT / VMD-style colors: blue (attractive) – green (vdW) – red (repulsive). → (n, 3) 0..255."""
    v = np.asarray(values, float)
    out = np.empty(v.shape + (3,))
    neg = np.clip(v / lo, 0, 1) if lo < 0 else np.zeros_like(v)          # 0 at 0, 1 at lo
    pos = np.clip(v / hi, 0, 1) if hi > 0 else np.zeros_like(v)
    green = np.array([40, 190, 60.0])
    blue = np.array([30, 60, 230.0])
    red = np.array([220, 30, 30.0])
    w_n = neg[..., None]
    w_p = pos[..., None]
    out = green * (1 - w_n - w_p) + blue * w_n + red * w_p
    return np.clip(out, 0, 255)


def surface(r: NCIResult, s_iso=0.5, lo=-0.035, hi=0.02, smooth=2):
    """Isosurface s = s_iso, colored per vertex by sign(λ2)ρ → a view surface dict."""
    T, N = V.isosurface(-r.s, r.grid, -s_iso, 1, None, smooth)
    if not len(T):
        return None
    pts = (T.reshape(-1, 3) / V.BOHR - r.grid.origin) / np.diag(r.grid.axes)    # Å → grid index
    val = V._trilinear(r.sl2rho, pts)
    col = bgr(val, lo, hi).reshape(T.shape[0], 3, 3)
    return {"tris": T, "normals": N, "lo": None, "color": (60, 190, 70), "vcolors": col, "alpha": 1.0,
            "kind": "nci"}


def scatter(r: NCIResult, s_max=2.0, n=40000, seed=0):
    """(sign(λ2)ρ, s) pairs for the classic NCI plot (a random subset)."""
    m = (r.s < s_max) & (r.rho > 1e-7)
    x, y = r.sl2rho[m], r.s[m]
    if len(x) > n:
        k = np.random.default_rng(seed).choice(len(x), n, replace=False)
        x, y = x[k], y[k]
    return x, y


def write_cubes(r: NCIResult, base):
    """NCIPLOT-style cubes for VMD: base-dens.cube (sign(λ2)ρ ×100) and base-grad.cube (s)."""
    vol = V.Volume(r.numbers, r.coords, r.grid, {}, {}, "NCI", r.source)
    V.write_cube(base + "-dens.cube", vol_with(vol, r.sl2rho * 100.0), "f", "sign(lambda2)rho x 100")
    V.write_cube(base + "-grad.cube", vol_with(vol, np.minimum(r.s, 100.0)), "f", "reduced density gradient")
    return [base + "-dens.cube", base + "-grad.cube"]


def vol_with(vol, arr):
    vol.fields = {"f": arr}
    return vol


# ----------------------------------------------------------------------------- window
def open_nci(main):
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import (QDialog, QDialogButtonBox, QDoubleSpinBox, QFileDialog, QFormLayout,
                                   QHBoxLayout, QLabel, QMessageBox, QPushButton, QVBoxLayout, QCheckBox)
    from .plot import Plot

    class Dlg(QDialog):
        def __init__(self):
            super().__init__(main)
            self.setWindowTitle("NCI analysis – non-covalent interactions")
            self.resize(640, 700)
            lay = QVBoxLayout(self)
            self.src = QLabel("")
            self.src.setWordWrap(True)
            self.src.setTextFormat(Qt.RichText)
            lay.addWidget(self.src)
            row = QHBoxLayout()
            b = QPushButton("Open a wavefunction…")
            b.setToolTip(".fchk (Gaussian) or .molden / .molden.input (ORCA via orca_2mkl)")
            b.clicked.connect(self.pick)
            row.addWidget(b)
            row.addStretch()
            lay.addLayout(row)
            f = QFormLayout()
            self.spacing = QDoubleSpinBox(); self.spacing.setRange(0.04, 0.4); self.spacing.setSingleStep(0.02)
            self.spacing.setValue(0.10); self.spacing.setSuffix(" Å")
            self.siso = QDoubleSpinBox(); self.siso.setRange(0.1, 1.5); self.siso.setSingleStep(0.05)
            self.siso.setValue(0.5)
            self.lo = QDoubleSpinBox(); self.lo.setRange(-0.2, -0.001); self.lo.setDecimals(3)
            self.lo.setSingleStep(0.005); self.lo.setValue(-0.035)
            self.hi = QDoubleSpinBox(); self.hi.setRange(0.001, 0.2); self.hi.setDecimals(3)
            self.hi.setSingleStep(0.005); self.hi.setValue(0.02)
            self.only_sel = QCheckBox("Only the region around the selected atoms (faster for big molecules)")
            f.addRow("Grid spacing", self.spacing)
            f.addRow("RDG isovalue s", self.siso)
            crow = QHBoxLayout()
            crow.addWidget(QLabel("blue at"))
            crow.addWidget(self.lo)
            crow.addWidget(QLabel("green at 0, red at"))
            crow.addWidget(self.hi)
            crow.addStretch()
            f.addRow("Colors sign(λ2)ρ (a.u.)", crow)
            f.addRow(self.only_sel)
            lay.addLayout(f)
            self.go = QPushButton("Compute NCI")
            self.go.setStyleSheet("font-weight:bold")
            self.go.clicked.connect(self.run)
            lay.addWidget(self.go)
            self.info = QLabel("Blue = attractive (H-bond), green = van der Waals, red = steric repulsion / strain.")
            self.info.setWordWrap(True)
            lay.addWidget(self.info)
            self.plot = Plot()
            self.plot.setMinimumHeight(260)
            lay.addWidget(self.plot, 1)
            bb = QDialogButtonBox(QDialogButtonBox.Close)
            from .guide import guide_button
            bb.addButton(guide_button(self, "nci"), QDialogButtonBox.HelpRole)
            bc = bb.addButton("Save cubes (VMD)…", QDialogButtonBox.ActionRole)
            bc.clicked.connect(self.save_cubes)
            self.siso.valueChanged.connect(self.redraw)
            self.lo.valueChanged.connect(self.redraw)
            self.hi.valueChanged.connect(self.redraw)
            bb.rejected.connect(self.close)
            lay.addWidget(bb)
            self.wf, self.res, self.worker = None, None, None
            self._take_current()

        def _take_current(self):
            sp = getattr(main, "surface_panel", None)
            wf = getattr(sp, "wf", None) if sp is not None else None
            if wf is not None:
                self.wf = wf
                self.src.setText(f"Wavefunction: <b>{os.path.basename(wf.source or '')}</b> "
                                 f"({len(wf.numbers)} atoms, {wf.nbf} basis functions)")
            else:
                self.src.setText("Open a .fchk or .molden first (any calculation: a single point of the complex "
                                 "is enough).")

        def pick(self):
            p, _ = QFileDialog.getOpenFileName(self, "Wavefunction", main.st.value("lastdir", ""),
                                               "Wavefunctions (*.fchk *.fch *.molden *.molden.input);;All files (*)")
            if not p:
                return
            main.load_path(p)
            self._take_current()

        def run(self):
            if self.wf is None:
                return QMessageBox.information(self, "NCI", "No wavefunction yet – open a .fchk or .molden.")
            from .app import StreamWorker
            wf, sp = self.wf, self.spacing.value()
            atoms = None
            if self.only_sel.isChecked() and main.view.sel and main.mol is not None and \
                    main.mol.GetNumAtoms() == len(wf.numbers):
                atoms = list(main.view.sel)
            self.go.setEnabled(False)
            self.res = None
            self.info.setText("Computing the density on the grid…")

            def fn(progress, cancel):
                return compute(wf, sp, 0.05, lambda f: progress(f"{int(100 * f)} %") if isinstance(f, float)
                               else progress(str(f)), cancel, atoms)
            w = StreamWorker(fn)
            w.setParent(self)
            w.frame.connect(lambda m: self.info.setText(f"Computing… {m}"))
            w.done.connect(self._done)
            w.failed.connect(lambda e: (self.go.setEnabled(True), self.info.setText("Failed: " + e.splitlines()[0])))
            self.worker = w
            w.start()

        def _done(self, r):
            self.go.setEnabled(True)
            self.res = r
            n = r.grid.shape
            self.info.setText(f"Grid {n[0]}×{n[1]}×{n[2]} ({r.grid.size / 1e6:.1f} M points). Blue = attractive "
                              "(H-bond), green = van der Waals, red = steric repulsion / ring strain.")
            self.redraw()

        def redraw(self, *_):
            r = self.res
            if r is None:
                return
            sf = surface(r, self.siso.value(), self.lo.value(), self.hi.value())
            main.view.surfaces = [sf] if sf else []
            main.view.update()
            x, y = scatter(r, n=25000)
            series = []
            lo, hi = self.lo.value(), self.hi.value()
            edges = np.linspace(-0.05, 0.05, 21)
            names = {0: "attractive", 10: "van der Waals", 19: "repulsive"}
            for k in range(20):
                m = (x >= edges[k]) & (x < edges[k + 1]) if k < 19 else (x >= edges[k])
                if k == 0:
                    m |= x < edges[0]
                if not m.any():
                    continue
                c = bgr(np.array([0.5 * (edges[k] + edges[k + 1])]), lo, hi)[0].astype(int)
                series.append({"x": x[m], "y": y[m], "kind": "points", "size": 1.3,
                               "color": "#%02x%02x%02x" % tuple(c), "name": names.get(k, "")})
            self.plot.set(series, xlabel="sign(λ2)ρ  (a.u.)", ylabel="RDG  s", xrange=(-0.05, 0.05),
                          yrange=(0, 2))

        def save_cubes(self):
            if self.res is None:
                return
            base = os.path.splitext(self.res.source or "nci")[0]
            p, _ = QFileDialog.getSaveFileName(self, "NCI cubes (base name)", base + "_nci", "Cube (*.cube)")
            if p:
                files = write_cubes(self.res, os.path.splitext(p)[0])
                main.statusBar().showMessage("Saved " + ", ".join(os.path.basename(f) for f in files), 8000)

    d = getattr(main, "nci_win", None)
    if d is None:
        d = main.nci_win = Dlg()
    else:
        d._take_current()
    d.show()
    d.raise_()
    return d
