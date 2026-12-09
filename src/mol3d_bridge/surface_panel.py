"""Panel for orbitals, densities and EDDB: cube and fchk files → isosurfaces in the 3D view."""
from __future__ import annotations

import math
import os
import threading

import numpy as np
from PySide6.QtCore import QObject, Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QCheckBox, QColorDialog, QComboBox, QDockWidget, QDoubleSpinBox, QFileDialog,
                               QHBoxLayout, QLabel, QListWidget, QListWidgetItem, QProgressBar, QPushButton,
                               QSlider, QVBoxLayout, QWidget)

from . import core
from . import volume as V

POS_C, NEG_C, DENS_C = (40, 110, 230), (225, 60, 50), (40, 170, 150)
QUALITY = [("Draft (fast)", 0.40), ("Normal", 0.25), ("Fine (publication)", 0.15)]


class _Bridge(QObject):
    done = Signal(object, object, object)     # callback, result, error
    progress = Signal(float)


def _nice(x):
    """Round to one significant digit (0.0237 → 0.02)."""
    if x <= 0 or not math.isfinite(x):
        return 0.02
    e = math.floor(math.log10(x))
    return round(x / 10 ** e) * 10 ** e


class SurfacePanel(QDockWidget):
    def __init__(self, main):
        super().__init__("Surfaces", main)
        self.setObjectName("Surfaces")
        self.main = main
        self.vol: V.Volume | None = None          # cube data (or the grid computed from an fchk)
        self.wf: V.Wavefunction | None = None
        self.mol = None
        self.cache = {}                            # (label, spacing) -> array
        self.grid = None
        self.cur = None                            # label shown
        self.colors = {"pos": QColor(*POS_C), "neg": QColor(*NEG_C), "dens": QColor(*DENS_C)}
        self._busy = False
        self._grad = {}
        self.bridge = _Bridge()
        self.bridge.done.connect(lambda cb, r, e: cb(r, e))
        self.bridge.progress.connect(lambda f: self.bar.setValue(int(f * 100)))

        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        self.head = QLabel()
        self.head.setTextFormat(Qt.RichText)
        self.head.setWordWrap(True)
        lay.addWidget(self.head)
        self.list = QListWidget()
        self.list.currentRowChanged.connect(lambda _: self.show_current())
        lay.addWidget(self.list, 1)
        self.all_mos = QCheckBox("Show all orbitals")
        self.all_mos.toggled.connect(lambda _: self._fill())
        lay.addWidget(self.all_mos)

        row = QHBoxLayout()
        row.addWidget(QLabel("Iso value"))
        self.iso = QDoubleSpinBox()
        self.iso.setDecimals(4)
        self.iso.setRange(0.0001, 100.0)
        self.iso.setSingleStep(0.005)
        self.iso.setKeyboardTracking(False)
        self.iso.valueChanged.connect(lambda _: self.rebuild())
        row.addWidget(self.iso, 1)
        b_auto = QPushButton("Auto")
        b_auto.setToolTip("Iso value enclosing ~85 % of the orbital (or of the density)")
        b_auto.clicked.connect(self.auto_iso)
        row.addWidget(b_auto)
        lay.addLayout(row)

        row = QHBoxLayout()
        self.b_pos = QPushButton("＋ color")
        self.b_neg = QPushButton("− color")
        self.b_pos.clicked.connect(lambda: self._pick("pos"))
        self.b_neg.clicked.connect(lambda: self._pick("neg"))
        row.addWidget(self.b_pos)
        row.addWidget(self.b_neg)
        lay.addLayout(row)
        row = QHBoxLayout()
        row.addWidget(QLabel("Opacity"))
        self.alpha = QSlider(Qt.Horizontal)
        self.alpha.setRange(20, 100)
        self.alpha.setValue(100)
        self.alpha.valueChanged.connect(lambda _: self.rebuild(keep=True))
        row.addWidget(self.alpha, 1)
        lay.addLayout(row)
        row = QHBoxLayout()
        row.addWidget(QLabel("Grid"))
        self.quality = QComboBox()
        self.quality.addItems([q for q, _ in QUALITY])
        self.quality.setCurrentIndex(1)
        self.quality.setToolTip("Grid spacing for orbitals computed from an .fchk file")
        self.quality.currentIndexChanged.connect(lambda _: self.show_current())
        row.addWidget(self.quality, 1)
        lay.addLayout(row)
        self.bar = QProgressBar()
        self.bar.setVisible(False)
        lay.addWidget(self.bar)
        self.info = QLabel()
        self.info.setWordWrap(True)
        self.info.setStyleSheet("color: gray")
        lay.addWidget(self.info)
        row = QHBoxLayout()
        b_cube = QPushButton("Save as .cube…")
        b_cube.clicked.connect(self.save_cube)
        b_hide = QPushButton("Hide surface")
        b_hide.clicked.connect(self.hide_surface)
        row.addWidget(b_cube)
        row.addWidget(b_hide)
        lay.addLayout(row)
        self.setWidget(w)
        self.setMinimumWidth(300)
        self._paint_buttons()
        main.view.moleculeChanged.connect(self._mol_changed)

    # ------------------------------------------------------------------ data
    def set_volume(self, vol: V.Volume, mol):
        self.vol, self.wf, self.mol, self.cache = vol, None, mol, {}
        self.grid = vol.grid
        g = vol.grid
        step = np.linalg.norm(g.axes, axis=1)
        self.head.setText(f"<b>{os.path.basename(vol.source)}</b><br><span style='color:gray'>cube · "
                          f"{g.shape[0]}×{g.shape[1]}×{g.shape[2]} points, spacing "
                          f"{step.mean() * V.BOHR:.3f} Å · {len(vol.fields)} field"
                          f"{'s' if len(vol.fields) != 1 else ''}</span>")
        self.quality.setEnabled(False)
        self.all_mos.setVisible(False)
        self._fill()

    def add_volume_fields(self, vol: V.Volume):
        """More fields on the same grid (e.g. EDLB / BDF next to EDDB) into the list."""
        if self.vol is None or tuple(vol.grid.shape) != tuple(self.vol.grid.shape):
            return False
        base = os.path.splitext(os.path.basename(vol.source))[0]
        for lab, arr in vol.fields.items():
            name = lab if lab not in self.vol.fields else f"{lab} ({base})"
            self.vol.fields[name] = arr
            self.vol.kinds[name] = vol.kinds[lab]
        self._fill()
        return True

    def set_wavefunction(self, wf: V.Wavefunction, mol):
        self.vol, self.wf, self.mol, self.cache = None, wf, mol, {}
        kind = "restricted" if wf.restricted else "unrestricted"
        self.head.setText(f"<b>{os.path.basename(wf.source)}</b><br><span style='color:gray'>{wf.route[:80]}"
                          f"<br>{wf.nbf} basis functions · {kind} · charge {wf.charge}, mult. {wf.mult}</span>")
        self.quality.setEnabled(True)
        self.all_mos.setVisible(True)
        self._fill()

    def _entries(self):
        """[(label, kind, payload)] for the list."""
        if self.vol is not None:
            return [(lab, self.vol.kinds[lab], None) for lab in self.vol.fields]
        wf = self.wf
        out = []
        for spin, C, E, nocc in (("a", wf.mo_a, wf.e_a, wf.n_alpha), ("b", wf.mo_b, wf.e_b, wf.n_beta)):
            if C is None:
                continue
            ks = range(len(C)) if self.all_mos.isChecked() else range(max(0, nocc - 6), min(len(C), nocc + 6))
            sp = "" if wf.restricted else ("α " if spin == "a" else "β ")
            for k in reversed(list(ks)):
                lab = f"{sp}MO {k + 1}  {wf.mo_label(k, spin)}  ({E[k] * 27.211386:.2f} eV)"
                out.append((lab, "orbital", ("mo", spin, k)))
        if wf.P_total is not None:
            out.append(("Total density", "density", ("P", "total")))
        if wf.P_spin is not None and not wf.restricted:
            out.append(("Spin density", "orbital", ("P", "spin")))
        return out

    def _fill(self):
        self.entries = self._entries()
        self.list.blockSignals(True)
        self.list.clear()
        sel = 0
        for k, (lab, kind, payload) in enumerate(self.entries):
            it = QListWidgetItem(lab)
            if payload and payload[0] == "mo" and payload[1] == "a" and self.wf and payload[2] == self.wf.homo:
                sel = k
                it.setForeground(QColor("#2e7d32"))
            self.list.addItem(it)
        self.list.blockSignals(False)
        if self.entries:
            self.list.setCurrentRow(sel)

    def _spacing(self):
        return QUALITY[self.quality.currentIndex()][1]

    def current(self):
        r = self.list.currentRow()
        return self.entries[r] if 0 <= r < len(self.entries) else None

    def show_current(self):
        e = self.current()
        if e is None or self._busy:
            return
        lab, kind, payload = e
        if self.vol is not None:
            self._new_field(lab, kind, self.vol.fields[lab])
            return
        key = (lab, self._spacing())
        if key in self.cache:
            return self._new_field(lab, kind, self.cache[key])
        wf = self.wf
        grid, sp = V.auto_grid(wf.coords, spacing=self._spacing())
        if payload[0] == "mo":
            C = wf.mo_a if payload[1] == "a" else wf.mo_b
            job = [(lab, "mo", C[payload[2]])]
        else:
            job = [(lab, "density", wf.P_total if payload[1] == "total" else wf.P_spin)]
        self._busy = True
        self.bar.setVisible(True)
        self.bar.setValue(0)
        self.info.setText(f"Computing {lab.split('  (')[0]} on {grid.shape[0]}×{grid.shape[1]}×{grid.shape[2]} "
                          f"points (spacing {sp * V.BOHR:.2f} Å)…")

        def work():
            ev = V.Evaluator(wf)
            return grid, ev.fields(grid, job, progress=lambda f: self.bridge.progress.emit(f))[lab]

        def done(res, err):
            self._busy = False
            self.bar.setVisible(False)
            if err is not None:
                self.info.setText(f"Error: {err}")
                return
            self.grid = res[0]
            self.cache[key] = res[1]
            if self.current() and self.current()[0] == lab:
                self._new_field(lab, kind, res[1])
            else:
                self.show_current()

        def run():
            try:
                r = work()
                self.bridge.done.emit(done, r, None)
            except Exception as ex:  # noqa: BLE001
                self.bridge.done.emit(done, None, ex)

        threading.Thread(target=run, daemon=True).start()

    def _new_field(self, lab, kind, arr):
        self.cur = (lab, kind, arr)
        self.iso.blockSignals(True)
        if kind == "orbital":
            iso = 0.03 if self.wf is not None or lab.startswith("MO") else _nice(
                V.iso_for_fraction(arr, self.grid.dv, 0.85, True))
            if "Spin" in lab:
                iso = 0.004
        elif "Total density" in lab:
            iso = 0.002
        else:
            iso = _nice(V.iso_for_fraction(arr, self.grid.dv, 0.8, False))
        self.iso.setValue(iso)
        self.iso.blockSignals(False)
        self._paint_buttons()
        self.rebuild()

    def auto_iso(self):
        if self.cur:
            lab, kind, arr = self.cur
            self.iso.setValue(_nice(V.iso_for_fraction(arr, self.grid.dv, 0.85, kind == "orbital")))

    def rebuild(self, keep=False):
        if not self.cur or self.main.view.mol is not self.mol:
            return
        lab, kind, arr = self.cur
        iso = self.iso.value()
        alpha = self.alpha.value() / 100
        if keep and self.main.view.surfaces:
            for sf in self.main.view.surfaces:
                sf["alpha"] = alpha
            self.main.view.update()
            return
        grid = self.grid
        step = 1
        surfs = []
        parts = [(arr, self.colors["pos"] if kind == "orbital" else self.colors["dens"])]
        if kind == "orbital":
            parts.append((-arr, self.colors["neg"]))
        ntri = 0
        gkey = (id(arr), "grad")
        if gkey not in self._grad:
            self._grad = {gkey: np.gradient(arr)}
        grad = self._grad[gkey]
        for sign, (a, col) in zip((1, -1), parts):
            g = grad if sign == 1 else [-x for x in grad]
            T, n = V.isosurface(a, grid, iso, step, g)
            lo = None
            if len(T) > 6000:                        # lighter mesh while rotating
                lo = V.isosurface(a, grid, iso, 2)
            ntri += len(T)
            surfs.append({"tris": T, "normals": n, "lo": lo, "color": (col.red(), col.green(), col.blue()),
                          "alpha": alpha})
        self.main.view.surfaces = surfs
        self.main.view.update()
        enc = ""
        if kind != "orbital":
            tot = float(np.clip(arr, 0, None).sum() * grid.dv)
            inside = float(arr[arr >= iso].sum() * grid.dv)
            enc = f" · integral {tot:.3f}, {100 * inside / tot:.0f} % inside" if tot > 0 else ""
        self.info.setText(f"{lab.split('  (')[0]}: iso {('±' if kind == 'orbital' else '')}{iso:g}{enc} · "
                          f"{ntri} triangles. Right-click the view to save a picture.")

    def _pick(self, which):
        key = which if (self.cur is None or self.cur[1] == "orbital" or which == "neg") else "dens"
        c = QColorDialog.getColor(self.colors[key], self, "Surface color")
        if c.isValid():
            self.colors[key] = c
            self._paint_buttons()
            self.rebuild()

    def _paint_buttons(self):
        orb = self.cur is None or self.cur[1] == "orbital"
        pc = self.colors["pos"] if orb else self.colors["dens"]
        for b, c in ((self.b_pos, pc), (self.b_neg, self.colors["neg"])):
            b.setStyleSheet(f"QPushButton {{ background: {c.name()}; color: white; font-weight: bold }}")
        self.b_neg.setVisible(orb)
        self.b_pos.setText("＋ color" if orb else "Color")

    def hide_surface(self):
        self.main.view.surfaces = []
        self.main.view.update()

    def save_cube(self):
        if not self.cur:
            return
        lab, kind, arr = self.cur
        base = os.path.splitext(os.path.basename((self.wf or self.vol).source))[0]
        nice = lab.split("  (")[0].replace(" ", "_").replace("α", "a").replace("β", "b")
        path, _ = QFileDialog.getSaveFileName(self, "Save cube", f"{base}_{nice}.cube", "Cube (*.cube *.cub)")
        if not path:
            return
        src = self.wf or self.vol
        vol = V.Volume(list(src.numbers), src.coords, self.grid, {lab: arr}, {lab: kind}, base, path)
        V.write_cube(path, vol, lab, lab)
        self.info.setText(f"Saved {os.path.basename(path)}")

    def _mol_changed(self):
        if self.mol is not None and self.main.view.mol is not self.mol:
            self.main.view.surfaces = []


def mol_from_numbers(numbers, coords_bohr, charge=0):
    xyz = f"{len(numbers)}\n\n" + "".join(
        f"{V.SYMBOLS[z]} {x * V.BOHR:.8f} {y * V.BOHR:.8f} {w * V.BOHR:.8f}\n" for z, (x, y, w) in
        zip(numbers, coords_bohr))
    m = core.mol_from_xyz(xyz, charge=charge)
    if m is None:
        raise ValueError("The atoms could not be read.")
    return m


def open_volume(main, path):
    """File ▸ Open of a .cube / .cub / .fchk / .fch file."""
    try:
        from . import busy, readers
        if readers.kind_of(path) == "molden":
            st, wf = busy.run(main, path, lambda p: readers.read_molden(path, progress=p))
            mol = mol_from_numbers(wf.numbers if wf else [V.SYMBOLS.index(x) for x in st.symbols],
                                   (wf.coords if wf else st.frames[0] / V.BOHR), 0)
            if wf is None:
                main.load_external_3d(mol, os.path.basename(path))
                main.statusBar().showMessage(f"{os.path.basename(path)}: geometry only (no orbitals).", 15000)
                return None
            data = ("wf", wf)
        elif path.lower().endswith((".fchk", ".fch")):
            try:
                wf = busy.run(main, path, lambda p: V.read_fchk(path))
            except ValueError as ex:                 # no basis / MOs: still show the geometry
                sec = V._fchk_sections(path)
                if "Atomic numbers" not in sec or "Current cartesian coordinates" not in sec:
                    raise
                mol = mol_from_numbers([int(z) for z in sec["Atomic numbers"]],
                                       np.asarray(sec["Current cartesian coordinates"], float).reshape(-1, 3),
                                       int(sec.get("Charge", 0)))
                main.load_external_3d(mol, os.path.basename(path))
                main.statusBar().showMessage(f"{os.path.basename(path)}: geometry only – {ex}", 15000)
                return None
            mol = mol_from_numbers(wf.numbers, wf.coords, wf.charge)
            data = ("wf", wf)
        else:
            vol = busy.run(main, path, lambda p: V.read_cube(path))
            mol = mol_from_numbers(vol.numbers, vol.coords)
            data = ("vol", vol)
    except Exception as ex:  # noqa: BLE001
        return main.error(f"Could not read {os.path.basename(path)}:\n{ex}")
    main.load_external_3d(mol, os.path.basename(path))
    panel = getattr(main, "surface_panel", None)
    if panel is None:
        panel = main.surface_panel = SurfacePanel(main)
        main.addDockWidget(Qt.RightDockWidgetArea, panel)
    if data[0] == "wf":
        panel.set_wavefunction(data[1], mol)
    else:
        panel.set_volume(data[1], mol)
    panel.show()
    panel.raise_()
    return panel
