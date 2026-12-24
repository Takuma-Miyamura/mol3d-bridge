"""Panel for ORCA / Gaussian outputs: steps + energies, frequencies (animated), excited states, orbitals."""
from __future__ import annotations

import math
import os

import numpy as np
from PySide6.QtCore import Qt, QTimer, QUrl
from PySide6.QtGui import QColor, QDesktopServices
from PySide6.QtWidgets import (QAbstractItemView, QCheckBox, QComboBox, QDockWidget, QHBoxLayout,
                               QLabel, QPushButton, QSlider, QSplitter, QTableWidget, QTableWidgetItem,
                               QTabWidget, QVBoxLayout, QWidget)

from rdkit import Chem

from . import core, qcout
from .plot import Plot

KCAL = 627.509474
RED, ORANGE, GREEN = "#c62828", "#b26a00", "#2e7d32"


def _item(v, fmt=None, color=None, align=Qt.AlignRight | Qt.AlignVCenter):
    it = QTableWidgetItem("" if v is None else (fmt.format(v) if fmt else str(v)))
    it.setFlags(it.flags() & ~Qt.ItemIsEditable)
    if v is not None and not isinstance(v, str):
        it.setData(Qt.UserRole, v)
    if color:
        it.setForeground(QColor(color))
    it.setTextAlignment(align)
    return it


def _table(heads):
    t = QTableWidget(0, len(heads))
    t.setHorizontalHeaderLabels(heads)
    t.verticalHeader().setVisible(False)
    t.setSelectionBehavior(QAbstractItemView.SelectRows)
    t.setSelectionMode(QAbstractItemView.SingleSelection)
    t.setAlternatingRowColors(True)
    t.horizontalHeader().setStretchLastSection(True)
    t.verticalHeader().setDefaultSectionSize(22)
    return t


def mo_name(i, homo):
    if homo is None:
        return str(i)
    d = i - homo if i <= homo else i - homo - 1
    base = "HOMO" if i <= homo else "LUMO"
    return base if d == 0 else f"{base}{d:+d}"


def conf_text(st: qcout.ExcitedState, homo, n=3):
    out = []
    for a, b, w, spin in sorted(st.conf, key=lambda c: -c[2])[:n]:
        if w < 0.05:
            break
        sp = "β " if spin == "b" else ""
        out.append(f"{sp}{mo_name(a, homo)}→{mo_name(b, homo)} ({w * 100:.0f}%)")
    return ", ".join(out)


class CalcPanel(QDockWidget):
    def __init__(self, main):
        super().__init__("Calculation", main)
        self.setObjectName("Calculation")
        self.main = main
        self.r: qcout.QCResult | None = None
        self.mol = None
        self.frame = 0
        self.timer = QTimer(self)
        self.timer.timeout.connect(self._tick)
        self.anim = None          # ("traj", None) | ("vib", k)
        self.phase = 0.0

        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        self.head = QLabel()
        self.head.setTextFormat(Qt.RichText)
        self.head.setWordWrap(True)
        self.head.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.warn = QLabel()
        self.warn.setWordWrap(True)
        self.warn.setStyleSheet(f"color: {ORANGE}")
        lay.addWidget(self.head)
        lay.addWidget(self.warn)
        self.tabs = QTabWidget()
        self.tabs.addTab(self._steps_tab(), "Steps")
        self.tabs.addTab(self._freq_tab(), "Frequencies")
        self.tabs.addTab(self._states_tab(), "Excited states")
        self.tabs.addTab(self._mo_tab(), "Orbitals")
        self.tabs.currentChanged.connect(lambda _: self.stop())
        lay.addWidget(self.tabs, 1)
        row = QHBoxLayout()
        b1 = QPushButton("Show file")
        b1.clicked.connect(lambda: self.r and QDesktopServices.openUrl(QUrl.fromLocalFile(os.path.dirname(self.r.path))))
        b2 = QPushButton("Reload")
        b2.setToolTip("Read the file again (e.g. while the calculation is still running)")
        b2.clicked.connect(lambda: self.r and open_output(self.main, self.r.path, keep_frame=True))
        b3 = QPushButton("→ Structure list")
        b3.setToolTip("Add the step shown (geometry and energy) to the structure list (View ▸ Structure list)")
        b3.setToolTip("Add the selected steps (Ctrl / Shift + click in the list for several) with geometry and "
                      "energy to the structure list")
        b3.clicked.connect(self.add_to_list)
        row.addWidget(b1)
        row.addWidget(b2)
        row.addWidget(b3)
        b4 = QPushButton("Animate…")
        b4.setToolTip("Smooth animation of the selected steps (or all scan points): speed, alignment on 3 atoms, "
                      "export as .xyz or GIF")
        b4.clicked.connect(self.animate)
        row.addWidget(b4)
        row.addStretch(1)
        lay.addLayout(row)
        self.setWidget(w)
        self.setMinimumWidth(380)
        main.view.moleculeChanged.connect(self._mol_changed)

    # ------------------------------------------------------------------ tabs
    def _steps_tab(self):
        w = QWidget()
        v = QVBoxLayout(w)
        sp = QSplitter(Qt.Vertical)
        self.eplot = Plot()
        self.eplot.clicked.connect(self._plot_pick_step)
        sp.addWidget(self.eplot)
        self.step_tbl = _table(["Step", "Opt. step", "Value", "E (Eh)", "ΔE (kcal/mol)", "Max force", "RMS force", ""])
        self.step_tbl.setSelectionMode(QAbstractItemView.ExtendedSelection)   # Ctrl/Shift: several steps
        self.step_tbl.itemSelectionChanged.connect(self._step_selected)
        sp.addWidget(self.step_tbl)
        sp.setSizes([220, 260])
        v.addWidget(sp, 1)
        row = QHBoxLayout()
        self.play = QPushButton("▶ Play")
        self.play.clicked.connect(self.toggle_traj)
        self.only_scan = QCheckBox("Scan points only")
        self.only_scan.toggled.connect(lambda _: self._fill_steps())
        row.addWidget(self.play)
        row.addWidget(self.only_scan)
        row.addStretch(1)
        v.addLayout(row)
        return w

    def _freq_tab(self):
        w = QWidget()
        v = QVBoxLayout(w)
        sp = QSplitter(Qt.Vertical)
        self.irplot = Plot()
        self.irplot.empty = "No IR intensities"
        self.irplot.clicked.connect(self._plot_pick_freq)
        sp.addWidget(self.irplot)
        self.freq_tbl = _table(["#", "cm⁻¹", "IR (km/mol)", "Symmetry"])
        self.freq_tbl.itemSelectionChanged.connect(self._freq_selected)
        sp.addWidget(self.freq_tbl)
        sp.setSizes([200, 280])
        v.addWidget(sp, 1)
        row = QHBoxLayout()
        self.vib_anim = QCheckBox("Animate")
        self.vib_anim.setChecked(True)
        self.vib_anim.toggled.connect(lambda _: self._freq_selected())
        self.amp = QSlider(Qt.Horizontal)
        self.amp.setRange(5, 100)
        self.amp.setValue(35)
        self.amp.setToolTip("Amplitude of the animation / displacement (largest atom movement, 0.05–1 Å)")
        row.addWidget(self.vib_anim)
        row.addWidget(QLabel("Amplitude"))
        row.addWidget(self.amp, 1)
        v.addLayout(row)
        row2 = QHBoxLayout()
        bm = QPushButton("Displace −")
        bp = QPushButton("Displace +")
        for b, sgn in ((bm, -1), (bp, 1)):
            b.setToolTip("Move the structure along this mode by the amplitude – e.g. to get rid of an "
                         "imaginary frequency – then minimize or write a new input")
            b.clicked.connect(lambda _=False, s=sgn: self.displace(s))
            row2.addWidget(b)
        self.scale = QComboBox()
        self.scale.setEditable(True)
        self.scale.addItems(["1.000", "0.967", "0.961", "0.950"])
        self.scale.setToolTip("Frequency scaling factor for the IR spectrum")
        self.scale.currentTextChanged.connect(lambda _: self._fill_ir())
        self.ir_fwhm = QComboBox()
        self.ir_fwhm.setEditable(True)
        self.ir_fwhm.addItems(["20", "10", "30", "50"])
        self.ir_fwhm.setToolTip("Line width (FWHM, cm⁻¹) of the Lorentzian broadening")
        self.ir_fwhm.currentTextChanged.connect(lambda _: self._fill_ir())
        b_exp = QPushButton("Export IR…")
        b_exp.setToolTip("Broadened spectrum and the frequency / intensity list as CSV or Excel")
        b_exp.clicked.connect(self.export_ir)
        row2.addStretch(1)
        row2.addWidget(QLabel("FWHM"))
        row2.addWidget(self.ir_fwhm)
        row2.addWidget(QLabel("Scale"))
        row2.addWidget(self.scale)
        row2.addWidget(b_exp)
        v.addLayout(row2)
        return w

    def _states_tab(self):
        w = QWidget()
        v = QVBoxLayout(w)
        sp = QSplitter(Qt.Vertical)
        top = QWidget()
        tv = QVBoxLayout(top)
        tv.setContentsMargins(0, 0, 0, 0)
        row = QHBoxLayout()
        self.spec_kind = QComboBox()
        self.spec_kind.addItems(["UV-vis (f)", "CD (R length)", "CD (R velocity)"])
        self.spec_kind.currentIndexChanged.connect(lambda _: self._fill_spec())
        self.fwhm = QComboBox()
        self.fwhm.setEditable(True)
        self.fwhm.addItems(["0.40", "0.30", "0.20", "0.50"])
        self.fwhm.currentTextChanged.connect(lambda _: self._fill_spec())
        self.shift = QComboBox()
        self.shift.setEditable(True)
        self.shift.addItems(["0.00", "-0.10", "-0.20", "-0.30"])
        self.shift.currentTextChanged.connect(lambda _: self._fill_spec())
        row.addWidget(self.spec_kind)
        row.addWidget(QLabel("FWHM"))
        row.addWidget(self.fwhm)
        row.addWidget(QLabel("shift eV"))
        row.addWidget(self.shift)
        b_sp = QPushButton("Spectra && MO diagram…")
        b_sp.setToolTip("UV-vis + CD with separate shifts, experimental overlay, CSV / Excel, live Excel workbook, "
                        "ChemDraw MO diagram")
        b_sp.clicked.connect(self.open_spectra)
        row.addWidget(b_sp)
        tv.addLayout(row)
        self.splot = Plot()
        self.splot.empty = "No excited states"
        tv.addWidget(self.splot, 1)
        sp.addWidget(top)
        self.state_tbl = _table(["State", "eV", "nm", "f", "R len", "R vel", "Main transitions"])
        self.state_tbl.itemSelectionChanged.connect(self._state_selected)
        sp.addWidget(self.state_tbl)
        sp.setSizes([240, 240])
        v.addWidget(sp, 1)
        return w

    def _mo_tab(self):
        w = QWidget()
        v = QVBoxLayout(w)
        self.mo_info = QLabel()
        self.mo_info.setTextFormat(Qt.RichText)
        v.addWidget(self.mo_info)
        self.mo_tbl = _table(["#", "Name", "Occ", "E (eV)"])
        v.addWidget(self.mo_tbl, 1)
        self.b_fchk = QPushButton("Show orbitals in 3D…")
        self.b_fchk.setToolTip("Opens the .fchk next to this output (Gaussian: formchk file.chk), or choose an "
                               ".fchk / .cube file")
        self.b_fchk.clicked.connect(self.open_fchk)
        v.addWidget(self.b_fchk)
        return w

    # ------------------------------------------------------------------ data
    def set_result(self, r: qcout.QCResult, mol, frame=None):
        self.stop()
        self.r, self.mol = r, mol
        e = r.final_energy
        rows = [f"<span style='font-size:14px'><b>{r.name}</b></span>  <span style='color:gray'>"
                f"{r.version or r.program}</span>",
                f"<span style='color:gray'>{_esc(r.method[:160])}</span>" if r.method else "",
                f"{r.kind()} · charge {r.charge}, multiplicity {r.mult} · {len(r.symbols)} atoms",
                (f"<b>E = {e:.8f} Eh</b>" if e is not None else "")]
        if r.thermo:
            rows.append(" · ".join(f"{k} {v:.6f}" for k, v in r.thermo.items()) + " Eh")
        status = (f"<span style='color:{GREEN}'>✓ normal termination</span>" if r.normal
                  else f"<span style='color:{ORANGE}'>● {r.version}</span>" if r.version.startswith("running")
                  else f"<span style='color:{RED}'>✗ not terminated normally</span>")
        conv = any(f.converged for f in r.frames)
        if len(r.frames) > 1:
            status += (f" · <span style='color:{GREEN}'>optimization converged</span>" if conv else
                       f" · <span style='color:{ORANGE}'>optimization not converged</span>")
        rows.append(status)
        self.head.setText("<br>".join(x for x in rows if x))
        self.warn.setText("\n".join("⚠ " + w for w in r.warnings))
        self.warn.setVisible(bool(r.warnings))
        self.only_scan.setVisible(bool(r.scan_points()))
        self.only_scan.setChecked(bool(r.scan_points()))
        self.tabs.setTabEnabled(0, True)
        self.tabs.setTabEnabled(1, bool(r.vibrations))
        self.tabs.setTabEnabled(2, bool(r.states))
        self.tabs.setTabEnabled(3, bool(r.mos))
        self._fill_steps()
        self._fill_freqs()
        self._fill_states()
        self._fill_mos()
        self.tabs.setCurrentIndex(1 if r.vibrations else 2 if r.states and len(r.frames) == 1 else 0)
        self.set_frame(len(r.frames) - 1 if frame is None else min(frame, len(r.frames) - 1))
        self.show()
        self.raise_()

    def _steps(self):
        pts = self.r.scan_points() if self.only_scan.isChecked() else []
        return pts or list(range(len(self.r.frames)))

    def _scan_values(self, steps):
        """x value of every listed step from the scanned coordinate (bond Å / angle ° / dihedral °), with its
        axis title – or (None, None) when the scanned coordinate is not known."""
        if not (self._is_scan() or self._is_rigid_scan()):
            return None, None
        c = self.r.scan or qcout.scan_coordinate(self.r.path)
        if not c:
            return None, None
        if c["kind"] == "parameter":
            vals = c["values"]
            if len(vals) != len(steps):
                return None, None
            return [float(v) for v in vals], f"Scanned parameter {c['name']}"
        try:
            vals = [qcout.measure(self.r.frames[k].coords, c["kind"], c["atoms"]) for k in steps]
        except (IndexError, ValueError):
            return None, None
        if c["kind"] == "dihedral":                     # one continuous run: …, 150, 180, 210 … (not −150)
            vals = list(np.degrees(np.unwrap(np.radians(vals))))
            if vals and vals[0] > 179.5:                 # Gaussian starting at 180°: show −180 … 180
                vals = [v - 360 for v in vals]
            elif vals and vals[0] <= -179.5 and max(vals) < 0:
                vals = [v + 360 for v in vals]
        vals = [float(v) + 0.0 for v in vals]           # no "-0.0"
        vals = [0.0 if abs(v) < 5e-3 else v for v in vals]
        nb = self.main.view.index_base
        name = "–".join(f"{self.r.symbols[a]}{a + nb}" for a in c["atoms"])
        unit = "Å" if c["kind"] == "bond" else "°"
        label = {"bond": "Bond", "angle": "Angle", "dihedral": "Dihedral"}[c["kind"]]
        return vals, f"{label} {name} ({unit})"

    def _fill_steps(self):
        if not self.r:
            return
        steps = self._steps()
        es = [self.r.frames[k].energy for k in steps]
        ok = [e for e in es if e is not None]
        ref = min(ok) if ok else 0.0
        scan = self._is_scan()
        vals, xlabel = self._scan_values(steps)
        self._scan_x, self._scan_label = vals, xlabel
        t = self.step_tbl
        t.blockSignals(True)
        t.setRowCount(len(steps))
        t.setHorizontalHeaderItem(0, QTableWidgetItem("Scan step" if scan or self._is_rigid_scan() else "Step"))
        head = "Value"
        if xlabel:
            head = (xlabel.split(" ")[0] + (" (Å)" if "(Å)" in xlabel else " (°)")
                    if xlabel.endswith(")") else xlabel.split(" ")[-1])
        t.setHorizontalHeaderItem(2, QTableWidgetItem(head))
        t.setColumnHidden(1, not scan)
        t.setColumnHidden(2, vals is None)
        unit_fmt = "{:.4f}" if xlabel and "(Å)" in xlabel else "{:.2f}"
        for row, k in enumerate(steps):
            f = self.r.frames[k]
            t.setItem(row, 0, _item(row + 1 if scan else k + 1))
            t.setItem(row, 1, _item(k + 1))
            t.setItem(row, 2, _item(vals[row] if vals else None, unit_fmt))
            t.setItem(row, 3, _item(f.energy, "{:.8f}"))
            t.setItem(row, 4, _item(None if f.energy is None else (f.energy - ref) * KCAL, "{:.2f}"))
            t.setItem(row, 5, _item(f.max_force, "{:.6f}"))
            t.setItem(row, 6, _item(f.rms_force, "{:.6f}"))
            t.setItem(row, 7, _item("✓ converged" if f.converged else "", color=GREEN, align=Qt.AlignLeft))
        t.blockSignals(False)
        t.resizeColumnsToContents()
        # x: the scanned bond / angle / dihedral; else the scan step (1, 2, 3 …); else the optimization step
        rows = [row for row, e in enumerate(es) if e is not None]
        xs = [self._x_of_row(row, steps) for row in rows]
        ys = [(es[row] - ref) * KCAL for row in rows]
        self._eplot_xy = (xs, ys)
        self._draw_eplot()

    def _is_scan(self):
        return bool(self.r and self.only_scan.isChecked() and self.r.scan_points())

    def _is_rigid_scan(self):
        """Unrelaxed scan: several single points, no optimization – every frame is a scan step."""
        return bool(self.r and len(self.r.frames) > 1 and all(f.max_force is None for f in self.r.frames))

    def _x_of_row(self, row, steps):
        vals = getattr(self, "_scan_x", None)
        if vals:
            return vals[row]
        return row + 1 if self._is_scan() else steps[row] + 1

    def _x_of_frame(self, k):
        steps = self._steps()
        return self._x_of_row(steps.index(k), steps) if k in steps else None

    def _draw_eplot(self):
        xs, ys = getattr(self, "_eplot_xy", ([], []))
        x = self._x_of_frame(self.frame) if self.r else None
        hl = xs.index(x) if x in xs else None
        label = getattr(self, "_scan_label", None) or (
            "Scan step" if self._is_scan() or self._is_rigid_scan() else "Optimization step")
        self.eplot.set([dict(x=xs, y=ys, color="#1e88e5", kind="line", points=len(xs) < 150, highlight=hl)],
                       label, "ΔE (kcal/mol)", title="Energy")

    def _fill_freqs(self):
        t = self.freq_tbl
        t.blockSignals(True)
        vib = self.r.vibrations
        t.setRowCount(len(vib))
        for k, v in enumerate(vib):
            col = RED if v.freq < 0 else None
            t.setItem(k, 0, _item(k + 1))
            t.setItem(k, 1, _item(f"{abs(v.freq):.1f}{'i' if v.freq < 0 else ''}", color=col))
            t.setItem(k, 2, _item(v.ir, "{:.2f}"))
            t.setItem(k, 3, _item(v.sym, align=Qt.AlignLeft))
        t.blockSignals(False)
        t.resizeColumnsToContents()
        self._fill_ir()

    def _scale(self):
        try:
            return float(self.scale.currentText())
        except ValueError:
            return 1.0

    def _fill_ir(self, sel=None):
        if not self.r:
            return
        vib = [v for v in self.r.vibrations if v.ir is not None and v.freq > 0]
        if not vib:
            self.irplot.set([])
            return
        sc = self._scale()
        hi = max(v.freq for v in vib) * sc
        grid = np.linspace(0, max(4000.0, hi + 200), 2400)
        fw = self._ir_fwhm()
        spec = qcout.ir_spectrum(vib, grid, fw, sc)
        top = max(spec.max(), 1e-9)
        mx = max(v.ir for v in vib) or 1
        self.irplot.set([dict(x=grid, y=spec / top * 100, color="#1e88e5", name=f"broadened (FWHM {fw:g} cm⁻¹)"),
                         dict(x=[v.freq * sc for v in vib], y=[v.ir / mx * 100 for v in vib], color="#777",
                              kind="sticks", width=1.0, name="intensities")],
                        "Wavenumber (cm⁻¹)", "IR intensity (relative, %)", title="IR spectrum", xrev=True)
        self.irplot.marker_x = sel

    def _ir_fwhm(self):
        try:
            return max(1.0, float(self.ir_fwhm.currentText()))
        except ValueError:
            return 20.0

    def export_ir(self):
        if not self.r or not self.r.vibrations:
            return
        from PySide6.QtWidgets import QFileDialog
        last = self.main.st.value("lastdir", os.path.dirname(self.r.path))
        path, filt = QFileDialog.getSaveFileName(self, "Export IR spectrum", os.path.join(last, self.r.name + "_IR.xlsx"),
                                                 "Excel (*.xlsx);;CSV (*.csv)")
        if not path:
            return
        sc, fw = self._scale(), self._ir_fwhm()
        vib = [v for v in self.r.vibrations if v.freq != 0]
        grid = np.arange(0.0, max(4000.0, max(v.freq for v in vib) * sc + 200) + 0.5, 1.0)
        spec = qcout.ir_spectrum([v for v in vib if v.ir is not None], grid, fw, sc)
        rows = [(k + 1, v.freq, v.freq * sc, v.ir, v.sym) for k, v in enumerate(vib)]
        head = ["Mode", "Frequency (cm-1)", f"Scaled x{sc:g} (cm-1)", "IR intensity (km/mol)", "Symmetry"]
        if path.lower().endswith(".csv"):
            import csv
            with open(path, "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["Wavenumber (cm-1)", f"Absorbance (Lorentzian FWHM {fw:g} cm-1, scaled x{sc:g})"])
                w.writerows([(f"{x:.1f}", f"{y:.6g}") for x, y in zip(grid, spec)])
            p2 = os.path.splitext(path)[0] + "_modes.csv"
            with open(p2, "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(head)
                w.writerows([[("" if x is None else x) for x in r] for r in rows])
        else:
            try:
                import openpyxl
            except ImportError:
                return self.main.error("Excel export needs openpyxl:  pip install openpyxl")
            wb = openpyxl.Workbook()
            ws = wb.active
            ws.title = "Spectrum"
            ws.append(["Wavenumber (cm-1)", f"Absorbance (Lorentzian FWHM {fw:g} cm-1, scaled x{sc:g})"])
            for x, y in zip(grid, spec):
                ws.append([float(x), float(y)])
            ws2 = wb.create_sheet("Modes")
            ws2.append(head)
            for r in rows:
                ws2.append(list(r))
            ws3 = wb.create_sheet("Settings")
            for k, v in (("File", self.r.path), ("Program", self.r.version), ("Scaling factor", sc),
                         ("FWHM (cm-1)", fw), ("Imaginary frequencies", self.r.n_imag)):
                ws3.append([k, v])
            try:
                wb.save(path)
            except PermissionError:
                return self.main.error(f"Cannot write {path} – close it in Excel first.")
        self.main.statusBar().showMessage(f"Saved {os.path.basename(path)}", 10000)

    def _fill_states(self):
        t = self.state_tbl
        t.blockSignals(True)
        homo = self.r.homo() if self.r.mos else self._guess_homo()
        st = self.r.states
        t.setRowCount(len(st))
        for k, s in enumerate(st):
            pre = {1: "S", 2: "D", 3: "T"}.get(s.mult, "")
            t.setItem(k, 0, _item(f"{pre}{s.n}", align=Qt.AlignLeft))
            t.setItem(k, 1, _item(s.ev, "{:.3f}"))
            t.setItem(k, 2, _item(s.nm, "{:.1f}"))
            t.setItem(k, 3, _item(s.f, "{:.4f}"))
            t.setItem(k, 4, _item(s.r_len, "{:.2f}"))
            t.setItem(k, 5, _item(s.r_vel, "{:.2f}"))
            t.setItem(k, 6, _item(conf_text(s, homo), align=Qt.AlignLeft))
        t.blockSignals(False)
        t.resizeColumnsToContents()
        has = {"f": any(s.f is not None for s in st), "r_len": any(s.r_len is not None for s in st),
               "r_vel": any(s.r_vel is not None for s in st)}
        for i, k in enumerate(("f", "r_len", "r_vel")):
            self.spec_kind.model().item(i).setEnabled(has[k])
        self._fill_spec()

    def _guess_homo(self):
        st = [c for s in self.r.states for c in s.conf]
        return max(a for a, *_ in st) if st else None

    def _fill_spec(self, sel=None):
        if not self.r or not self.r.states:
            self.splot.set([])
            return
        attr = ("f", "r_len", "r_vel")[self.spec_kind.currentIndex()]
        try:
            fwhm, shift = float(self.fwhm.currentText()), float(self.shift.currentText())
        except ValueError:
            return
        sts = [s for s in self.r.states if getattr(s, attr) is not None and s.ev + shift > 0]
        if not sts or fwhm <= 0:
            self.splot.set([])
            return
        nms = [qcout.HC_EV_NM / (s.ev + shift) for s in sts]
        lo, hi = max(100.0, min(nms) - 40), max(nms) + 80
        grid = np.linspace(lo, hi, 1200)
        y = qcout.spectrum(sts, attr, grid, fwhm, shift)
        vals = [getattr(s, attr) for s in sts]
        cd = attr != "f"
        col = "#c62828" if cd else "#1e88e5"
        self.splot.set([dict(x=grid, y=y, color=col),
                        dict(x=nms, y=vals, color="#777", kind="sticks", width=1.0, axis="right")],
                       "Wavelength (nm)", "Δε (M⁻¹ cm⁻¹)" if cd else "ε (M⁻¹ cm⁻¹)",
                       "R (10⁻⁴⁰ cgs)" if cd else "f", title="CD" if cd else "UV-vis", zero=cd)
        self.splot.marker_x = sel

    def _fill_mos(self):
        mos = self.r.mos
        t = self.mo_tbl
        if not mos:
            t.setRowCount(0)
            self.mo_info.setText("")
            return
        a = mos["a"]
        homo = self.r.homo()
        lumo = homo + 1 if homo is not None else None
        E = {i: e for i, _, e in a}
        info = []
        if homo is not None and lumo in E:
            info.append(f"HOMO {homo} ({E[homo]:.3f} eV) · LUMO {lumo} ({E[lumo]:.3f} eV) · "
                        f"<b>gap {E[lumo] - E[homo]:.3f} eV</b>")
        if "b" in mos:
            info.append("Unrestricted – α orbitals listed (β: see the output file).")
        info.append("Orbital numbers as in the output (ORCA and this list count from 0).")
        self.mo_info.setText("<br>".join(info))
        show = [x for x in a if homo is None or homo - 15 <= x[0] <= homo + 16]
        t.setRowCount(len(show))
        for k, (i, occ, e) in enumerate(reversed(show)):
            col = GREEN if i in (homo, lumo) else None
            t.setItem(k, 0, _item(i))
            t.setItem(k, 1, _item(mo_name(i, homo), color=col, align=Qt.AlignLeft))
            t.setItem(k, 2, _item(occ, "{:.2f}"))
            t.setItem(k, 3, _item(e, "{:.3f}"))
        t.resizeColumnsToContents()
        if homo is not None:
            t.scrollToItem(t.item(min(len(show) - 1, 16), 0), QAbstractItemView.PositionAtCenter)

    def open_spectra(self):
        if self.r and self.r.states:
            from .spectra_window import open_spectra
            open_spectra(self.main, self.r)

    def sibling_volume(self):
        if not self.r:
            return None
        base = os.path.splitext(self.r.path)[0]
        for ext in (".fchk", ".fch", ".FChk", ".FCHK", ".molden.input", ".molden", ".molden_input"):
            if os.path.isfile(base + ext):
                return base + ext
        return None

    def open_fchk(self):
        path = self.sibling_volume()
        if not path:
            from PySide6.QtWidgets import QFileDialog
            path, _ = QFileDialog.getOpenFileName(self, "Orbitals", os.path.dirname(self.r.path) if self.r else "",
                                                  "Orbitals, densities (*.fchk *.fch *.molden *.molden.input *.cube *.cub)")
            if not path:
                return
        if path.lower().endswith((".molden", ".molden.input", ".molden_input")):
            return self.main.load_path(path)
        from .surface_panel import open_volume
        open_volume(self.main, path)

    # ------------------------------------------------------------------ geometry on screen
    def _ensure_shown(self):
        if self.mol is None:                       # re-attach after a manual change
            self.mol = mol_for(self.r)
        if self.main.mol is not self.mol:
            self.main.load_external_3d(self.mol, f"{self.r.name} ({self.r.program})")

    def _set_coords(self, xyz):
        conf = self.mol.GetConformer(0)
        for i, (x, y, z) in enumerate(xyz):
            conf.SetAtomPosition(i, (float(x), float(y), float(z)))
        self.main.view.update()

    def set_frame(self, k):
        if not self.r:
            return
        self._ensure_shown()
        self.frame = k
        self._set_coords(self.r.frames[k].coords)
        self._draw_eplot()
        f = self.r.frames[k]
        e = f" · E = {f.energy:.8f} Eh" if f.energy is not None else ""
        self._energy_to_main(f)
        steps = self._steps()
        vals = getattr(self, "_scan_x", None)
        val = ""
        if vals and k in steps:
            lab = (getattr(self, "_scan_label", "") or "").rsplit(" (", 1)
            unit = lab[1].rstrip(")") if len(lab) > 1 else ""
            val = f" · {lab[0]} = {vals[steps.index(k)]:.{4 if unit == 'Å' else 1}f}" + (f" {unit}" if unit else "")
        if self._is_scan() and k in steps:
            where = f"scan step {steps.index(k) + 1} of {len(steps)} (optimization step {k + 1}){val}"
        elif self._is_rigid_scan():
            where = f"scan step {k + 1} of {len(self.r.frames)}{val}"
        else:
            where = f"step {k + 1} of {len(self.r.frames)}"
        self.main.statusBar().showMessage(f"{self.r.name}: {where}{e}")

    def _energy_to_main(self, f):
        """The main window shows this step's energy (method, charge, multiplicity) – Single point, the
        structure list and the status line then know it."""
        m = self.main
        if m.mol is None or f.energy is None or m.mol.GetNumAtoms() != len(self.r.symbols):
            return
        lab = self.r.method.split(" relaxed scan")[0] if self.r.program == "xtb" else \
            f"{self.r.program}: {self.r.method[:60]}".strip(": ")
        n = m.mol.GetNumConformers()
        m.energies, m.emeth = [f.energy * core.KCAL_PER_EH] * n, [lab] * n
        m.ext_spin = (m.mol, self.r.charge, self.r.mult)

    def _step_selected(self):
        rows = self.step_tbl.selectionModel().selectedRows()
        if rows and self.anim is None:
            cur = self.step_tbl.currentRow()
            k = cur if any(r.row() == cur for r in rows) else rows[0].row()
            self.set_frame(self._steps()[k])

    def selected_frames(self):
        """Frame indices of the selected rows of the step list (in list order); the shown step if none."""
        steps = self._steps()
        rows = sorted(r.row() for r in self.step_tbl.selectionModel().selectedRows())
        return [steps[i] for i in rows if i < len(steps)] or ([self.frame] if self.r else [])

    def add_to_list(self):
        """→ Structure list: every selected step (geometry, energy, method, charge, multiplicity)."""
        items = self._selected_items()
        if items:
            self.main.open_structure_list()
            self.main.structure_list.add_many(items)

    def animate(self):
        """Animate the selected steps (all scan points / steps if fewer than two are selected)."""
        if not self.r:
            return
        items = self._selected_items()
        if len(items) < 2:
            items = self._selected_items(self._steps())
        if len(items) < 2:
            return self.main.error("Nothing to animate – this result has only one structure.")
        from .animate import AnimateWindow
        self._anim_win = AnimateWindow(self.main, [(n, m, e, lab) for m, n, e, lab, _c, _u in items],
                                       title=self.r.name)
        self._anim_win.show()

    def _selected_items(self, frames=None):
        if not self.r:
            return []
        frames = self.selected_frames() if frames is None else frames
        try:
            base = mol_for(self.r)
        except Exception as ex:  # noqa: BLE001
            self.main.error(str(ex))
            return []
        lab = self.r.method.split(" relaxed scan")[0] if self.r.program == "xtb" else \
            f"{self.r.program}: {self.r.method[:60]}".strip(": ")
        steps = self._steps()
        vals = getattr(self, "_scan_x", None)
        unit = ((getattr(self, "_scan_label", "") or "").rsplit(" (", 1) + [""])[1].rstrip(")")
        items = []
        for k in frames:
            m = Chem.Mol(base)
            core.apply_positions(m, 0, self.r.frames[k].coords)
            f = self.r.frames[k]
            if self._is_scan() and k in steps or self._is_rigid_scan():
                i = steps.index(k) if k in steps else k
                name = f"{self.r.name} – scan {i + 1}"
                if vals and i < len(vals):
                    name += f" ({vals[i]:.{3 if unit == 'Å' else 1}f}{' ' + unit if unit == 'Å' else '°'})"
            else:
                name = f"{self.r.name} – step {k + 1}"
            items.append((m, name, None if f.energy is None else f.energy * core.KCAL_PER_EH, lab,
                          self.r.charge, self.r.mult))
        return items

    def _plot_pick_step(self, x, _y):
        """Click in the energy plot → that step is selected (and scrolled into view) in the list."""
        steps = self._steps()
        if not steps:
            return
        row = min(range(len(steps)), key=lambda i: abs(self._x_of_row(i, steps) - x))
        t = self.step_tbl
        t.selectRow(row)
        t.setCurrentCell(row, 0)
        t.scrollToItem(t.item(row, 0), QAbstractItemView.PositionAtCenter)
        t.setFocus()
        if self.anim is None:
            self.set_frame(steps[row])                # also when that row was already selected

    def _plot_pick_freq(self, x, _y):
        vib = self.r.vibrations if self.r else []
        cand = [k for k, v in enumerate(vib) if v.freq > 0 and v.ir is not None]
        if cand:
            sc = self._scale()
            k = min(cand, key=lambda i: abs(vib[i].freq * sc - x))
            self.freq_tbl.selectRow(k)

    def _cur_freq(self):
        rows = self.freq_tbl.selectionModel().selectedRows()
        return rows[0].row() if rows else None

    def _freq_selected(self):
        k = self._cur_freq()
        if k is None or not self.r:
            return
        v = self.r.vibrations[k]
        self._fill_ir(v.freq * self._scale() if v.freq > 0 else None)
        self.stop()
        if self.vib_anim.isChecked() and v.mode is not None:
            self._ensure_shown()
            self.anim, self.phase = ("vib", k), 0.0
            self.timer.start(33)

    def _state_selected(self):
        rows = self.state_tbl.selectionModel().selectedRows()
        if rows:
            s = self.r.states[rows[0].row()]
            try:
                shift = float(self.shift.currentText())
            except ValueError:
                shift = 0.0
            self._fill_spec(qcout.HC_EV_NM / (s.ev + shift) if s.ev + shift > 0 else None)

    def _mode_unit(self, k):
        m = self.r.vibrations[k].mode
        n = np.linalg.norm(m, axis=1).max()
        return m / n if n > 0 else m

    def displace(self, sign):
        k = self._cur_freq()
        if k is None or self.r.vibrations[k].mode is None:
            return
        self.stop()
        amp = self.amp.value() / 100
        base = self.r.frames[self.frame].coords
        new = base + sign * amp * self._mode_unit(k)
        self._ensure_shown()
        self.main.push_undo()
        self._set_coords(new)
        self.main.statusBar().showMessage(
            f"Displaced along mode {k + 1} ({self.r.vibrations[k].freq:.0f} cm⁻¹) by {sign * amp:+.2f} Å. "
            "Minimize (Ctrl+M) or write a new ORCA / Gaussian input.")
        self.detach()

    def detach(self):
        """The structure was changed by hand – the steps no longer describe it."""
        self.mol = None

    def toggle_traj(self):
        if self.anim and self.anim[0] == "traj":
            return self.stop()
        self.stop()
        if not self.r or len(self.r.frames) < 2:
            return
        self._ensure_shown()
        self.anim = ("traj", None)
        self.play.setText("■ Stop")
        self._traj_i = 0
        self.timer.start(max(30, int(3000 / len(self._steps()))))

    def _tick(self):
        if not self.anim or self.mol is None or self.main.mol is not self.mol:
            return self.stop()
        if self.anim[0] == "traj":
            steps = self._steps()
            self._traj_i = (self._traj_i + 1) % len(steps)
            self.frame = steps[self._traj_i]
            self._set_coords(self.r.frames[self.frame].coords)
            self._draw_eplot()
            return
        k = self.anim[1]
        self.phase += 2 * math.pi / 36
        amp = self.amp.value() / 100
        self._set_coords(self.r.frames[self.frame].coords + amp * math.sin(self.phase) * self._mode_unit(k))

    def stop(self):
        was = self.anim
        self.timer.stop()
        self.anim = None
        self.play.setText("▶ Play")
        if was and self.r and self.mol is not None and self.main.mol is self.mol:
            self._set_coords(self.r.frames[self.frame].coords)
            if was[0] == "traj":
                self.set_frame(self.frame)

    def _mol_changed(self):
        if self.mol is not None and self.main.view.mol is not self.mol:
            self.timer.stop()
            self.anim = None
            self.play.setText("▶ Play")

    def closeEvent(self, ev):
        self.stop()
        super().closeEvent(ev)


def _esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def mol_for(r: qcout.QCResult):
    m = core.mol_from_xyz(r.xyz(-1), charge=r.charge)
    if m is None:
        raise ValueError("The geometry could not be converted into a molecule.")
    return m


def open_result(main, r, mol):
    """Show an already-read result (e.g. a multi-frame xyz) in the panel."""
    panel = getattr(main, "calc_panel", None)
    if panel is None:
        panel = main.calc_panel = CalcPanel(main)
        main.addDockWidget(Qt.RightDockWidgetArea, panel)
    main.load_external_3d(mol, f"{r.name} ({r.version})")
    panel.set_result(r, mol)
    return r


def open_output(main, path, keep_frame=False):
    """File ▸ Open of an ORCA / Gaussian output."""
    try:
        from . import busy
        r = busy.run(main, path, lambda p: qcout.load(path))
        mol = mol_for(r)
    except Exception as ex:  # noqa: BLE001
        return main.error(f"Could not read {os.path.basename(path)}:\n{ex}")
    panel = getattr(main, "calc_panel", None)
    if panel is None:
        panel = main.calc_panel = CalcPanel(main)
        main.addDockWidget(Qt.RightDockWidgetArea, panel)
    frame = panel.frame if keep_frame and panel.r is not None and len(panel.r.frames) == len(r.frames) else None
    main.load_external_3d(mol, f"{r.name} ({r.program}, {r.kind()})")
    panel.set_result(r, mol, frame)
    return r
