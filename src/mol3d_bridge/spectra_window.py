"""UV-vis / CD spectra of a TDDFT output, exports (CSV, Excel, live Excel workbook) and the MO diagram."""
from __future__ import annotations

import csv
import os

import numpy as np
from PySide6.QtCore import QPointF, QRectF, QSize, Qt, QUrl
from PySide6.QtGui import QColor, QDesktopServices, QFont, QFontMetricsF, QGuiApplication, QImage, QPainter, QPen
from PySide6.QtWidgets import (QAbstractItemView, QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QFormLayout,
                               QGroupBox, QHBoxLayout, QLabel, QMainWindow, QMessageBox, QPushButton, QSpinBox,
                               QSplitter, QTableWidget, QTableWidgetItem, QTabWidget, QVBoxLayout, QWidget)

from . import qcout
from .plot import Plot

HC = qcout.HC_EV_NM


def _spin(lo, hi, val, step, dec=2, suffix=""):
    b = QDoubleSpinBox()
    b.setRange(lo, hi)
    b.setDecimals(dec)
    b.setSingleStep(step)
    b.setValue(val)
    b.setSuffix(suffix)
    b.setKeyboardTracking(False)
    return b


def read_xy(path):
    """Two-column experimental data (csv / txt / dat); first numeric columns; header lines skipped."""
    xs, ys = [], []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = [p for p in line.replace(";", " ").replace(",", " ").replace("\t", " ").split() if p]
            try:
                x, y = float(parts[0]), float(parts[1])
            except (ValueError, IndexError):
                continue
            xs.append(x)
            ys.append(y)
    if len(xs) < 3:
        raise ValueError("No two-column numeric data found.")
    x, y = np.array(xs), np.array(ys)
    o = np.argsort(x)
    return x[o], y[o]


class MODiagram(QWidget):
    """Preview of the ChemDraw MO diagram (same objects as the .cdxml)."""

    def __init__(self):
        super().__init__()
        self.lines, self.texts = [], []
        self.setMinimumSize(300, 380)
        self.setContextMenuPolicy(Qt.CustomContextMenu)
        self.customContextMenuRequested.connect(self._menu)

    def set_objects(self, lines, texts):
        self.lines, self.texts = lines, texts
        self.update()

    def _bounds(self):
        xs = [v for l in self.lines for v in (l["x1"], l["x2"])] + [t["x"] for t in self.texts]
        ys = [v for l in self.lines for v in (l["y1"], l["y2"])] + [t["y"] for t in self.texts]
        if not xs:
            return QRectF(0, 0, 1, 1)
        return QRectF(min(xs) - 20, min(ys) - 30, max(xs) - min(xs) + 220, max(ys) - min(ys) + 60)

    def paintEvent(self, _):
        p = QPainter(self)
        p.fillRect(self.rect(), Qt.white)
        self.render_to(p, QRectF(self.rect()))

    def render_to(self, p, target):
        if not self.lines:
            return
        from .tddft_export import SYM_ARROW, SYM_PSI
        p.setRenderHint(QPainter.Antialiasing)
        b = self._bounds()
        k = min(target.width() / b.width(), target.height() / b.height())
        p.save()
        p.translate(target.x() + (target.width() - b.width() * k) / 2, target.y() + (target.height() - b.height() * k) / 2)
        p.scale(k, k)
        p.translate(-b.x(), -b.y())
        for l in self.lines:
            col = QColor("#" + l["color"]) if l["color"] else QColor(0, 0, 0)
            w = {"level": 2.5, "axis": 1.0, "electron": 1.0, "transition": 1.4}[l["kind"]]
            pen = QPen(col, w)
            if l["kind"] == "transition":
                pen.setStyle(Qt.DashLine)
            p.setPen(pen)
            p.drawLine(QPointF(l["x1"], l["y1"]), QPointF(l["x2"], l["y2"]))
            if l["kind"] in ("axis", "electron", "transition"):          # arrow head at (x2, y2)
                v = np.array([l["x2"] - l["x1"], l["y2"] - l["y1"]], float)
                n = np.linalg.norm(v) or 1
                v /= n
                hs = 5.0 if l["kind"] != "electron" else 3.5
                pnt = np.array([l["x2"], l["y2"]])
                left = pnt - v * hs + np.array([-v[1], v[0]]) * hs * 0.45
                right = pnt - v * hs - np.array([-v[1], v[0]]) * hs * 0.45
                p.setBrush(col)
                p.setPen(Qt.NoPen)
                if l["kind"] == "electron":                               # half head
                    p.drawPolygon([QPointF(*pnt), QPointF(*left), QPointF(*(pnt - v * hs))])
                else:
                    p.drawPolygon([QPointF(*pnt), QPointF(*left), QPointF(*right)])
        for t in self.texts:
            p.save()
            p.translate(t["x"], t["y"])
            if t["rot"]:
                p.rotate(-90)
            x = 0.0
            for txt, font, face, size, color in t["runs"]:
                if font == "S":
                    txt = txt.replace(SYM_ARROW, "→").replace(SYM_PSI, "ψ")
                f = QFont("Arial")
                sz = size * (0.7 if face & 32 else 1.0)
                f.setPixelSize(max(1, int(round(sz))))
                f.setBold(bool(face & 1))
                f.setItalic(bool(face & 2))
                p.setFont(f)
                p.setPen(QColor("#" + color) if color else QColor(0, 0, 0))
                dy = size * 0.25 if face & 32 else 0
                p.drawText(QPointF(x, dy), txt)
                x += QFontMetricsF(f).horizontalAdvance(txt)
            p.restore()
        p.restore()

    def image(self, scale=4):
        b = self._bounds()
        img = QImage(int(b.width() * scale), int(b.height() * scale), QImage.Format_ARGB32)
        img.fill(Qt.white)
        p = QPainter(img)
        self.render_to(p, QRectF(0, 0, img.width(), img.height()))
        p.end()
        return img

    def _menu(self, pos):
        from PySide6.QtWidgets import QMenu
        m = QMenu(self)
        m.addAction("Copy picture", lambda: QGuiApplication.clipboard().setImage(self.image()))
        m.addAction("Save picture… (PNG / SVG)", self.save_picture)
        m.exec(self.mapToGlobal(pos))

    def save_picture(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save MO diagram picture", "MO_diagram.png", "PNG (*.png);;SVG (*.svg)")
        if not path:
            return
        if path.lower().endswith(".svg"):
            from PySide6.QtSvg import QSvgGenerator
            b = self._bounds()
            g = QSvgGenerator()
            g.setFileName(path)
            g.setSize(QSize(int(b.width()), int(b.height())))
            g.setViewBox(QRectF(0, 0, b.width(), b.height()))
            p = QPainter(g)
            p.fillRect(QRectF(0, 0, b.width(), b.height()), Qt.white)
            self.render_to(p, QRectF(0, 0, b.width(), b.height()))
            p.end()
        else:
            self.image().save(path)


class SpectraWindow(QMainWindow):
    def __init__(self, main, r: qcout.QCResult):
        super().__init__(None)
        self.main, self.st, self.r = main, main.st, r
        self.exp = {"uv": None, "cd": None}
        self.setWindowTitle(f"Spectra – {r.name} ({r.program})")
        self.resize(1250, 820)
        g = lambda k, d: float(self.st.value("spectra/" + k, d))
        left = QVBoxLayout()
        box = QGroupBox("UV-vis")
        f = QFormLayout(box)
        self.uv_shift = _spin(-3, 3, g("uv_shift", 0.0), 0.05, 2, " eV")
        self.uv_fwhm = _spin(0.02, 3, g("uv_fwhm", 0.40), 0.05, 2, " eV")
        f.addRow("Energy shift", self.uv_shift)
        f.addRow("FWHM", self.uv_fwhm)
        left.addWidget(box)
        box = QGroupBox("CD")
        f = QFormLayout(box)
        self.cd_shift = _spin(-3, 3, g("cd_shift", 0.0), 0.05, 2, " eV")
        self.cd_fwhm = _spin(0.02, 3, g("cd_fwhm", 0.40), 0.05, 2, " eV")
        self.gauge = QComboBox()
        self.gauge.addItems(["velocity", "length"])
        self.gauge.setToolTip("Velocity gauge is origin independent (recommended); length gauge as printed too")
        f.addRow("Energy shift", self.cd_shift)
        f.addRow("FWHM", self.cd_fwhm)
        f.addRow("Rotatory strength", self.gauge)
        left.addWidget(box)
        box = QGroupBox("Plot")
        f = QFormLayout(box)
        self.wmin = _spin(50, 2000, 200, 10, 0, " nm")
        self.wmax = _spin(60, 3000, 600, 10, 0, " nm")
        self.sticks = QCheckBox("Transition sticks")
        self.sticks.setChecked(True)
        self.only_s = QCheckBox("Singlet states only")
        self.only_s.setChecked(True)
        self.only_s.setVisible(r.mult == 1 and any(s.mult != 1 for s in r.states))
        f.addRow("λ from", self.wmin)
        f.addRow("λ to", self.wmax)
        f.addRow(self.sticks)
        f.addRow(self.only_s)
        left.addWidget(box)
        box = QGroupBox("Experimental spectrum (overlay)")
        v = QVBoxLayout(box)
        for key, lab in (("uv", "Load UV-vis…"), ("cd", "Load CD…")):
            b = QPushButton(lab)
            b.setToolTip("Two columns: wavelength (nm), intensity – CSV or text. Scaled to the calculated maximum.")
            b.clicked.connect(lambda _=False, k=key: self.load_exp(k))
            v.addWidget(b)
        b = QPushButton("Remove overlays")
        b.clicked.connect(lambda: (self.exp.update(uv=None, cd=None), self.redraw()))
        v.addWidget(b)
        left.addWidget(box)
        box = QGroupBox("Export")
        v = QVBoxLayout(box)
        for lab, fn, tip in (("CSV (spectrum + transitions)…", self.export_csv, ""),
                             ("Excel (spectrum, transitions, settings)…", self.export_excel, ""),
                             ("Excel workbook with live formulas + MO diagram…", self.export_workbook,
                              "Shifts, broadening and gauge stay editable in Excel; charts update"),
                             ("ChemDraw MO diagram (.cdxml)…", self.export_cdxml, "Open in ChemDraw, copy to PowerPoint")):
            b = QPushButton(lab)
            b.setToolTip(tip)
            b.clicked.connect(fn)
            v.addWidget(b)
        left.addWidget(box)
        box = QGroupBox("MO diagram")
        f = QFormLayout(box)
        self.n_arrows = QSpinBox()
        self.n_arrows.setRange(1, 10)
        self.n_arrows.setValue(3)
        self.n_occ = QSpinBox()
        self.n_occ.setRange(1, 10)
        self.n_occ.setValue(3)
        self.n_virt = QSpinBox()
        self.n_virt.setRange(1, 10)
        self.n_virt.setValue(3)
        self.one_based = QCheckBox("Orbital numbers from 1 (Gaussian style)")
        self.one_based.setChecked(r.program == "Gaussian")
        f.addRow("Transitions (S1…Sn)", self.n_arrows)
        f.addRow("Occupied MOs", self.n_occ)
        f.addRow("Virtual MOs", self.n_virt)
        f.addRow(self.one_based)
        left.addWidget(box)
        left.addStretch(1)
        lw = QWidget()
        lw.setLayout(left)
        lw.setFixedWidth(330)

        self.uv = Plot()
        self.cd = Plot()
        self.cd.empty = "No rotatory strengths in this output"
        self.tbl = QTableWidget(0, 9)
        self.tbl.setHorizontalHeaderLabels(["State", "E (eV)", "λ (nm)", "λ' UV (nm)", "λ' CD (nm)", "f",
                                            "R length", "R velocity", "Main transitions"])
        self.tbl.verticalHeader().setVisible(False)
        self.tbl.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.tbl.horizontalHeader().setStretchLastSection(True)
        self.tbl.itemSelectionChanged.connect(self._state_sel)
        plots = QSplitter(Qt.Vertical)
        plots.addWidget(self.uv)
        plots.addWidget(self.cd)
        plots.addWidget(self.tbl)
        plots.setSizes([300, 300, 200])
        self.mo = MODiagram()
        tabs = QTabWidget()
        tabs.addTab(plots, "Spectra")
        tabs.addTab(self.mo, "MO diagram")
        self.mo_note = QLabel()
        self.mo_note.setStyleSheet("color: gray")
        central = QWidget()
        h = QHBoxLayout(central)
        h.addWidget(lw)
        rv = QVBoxLayout()
        rv.addWidget(tabs, 1)
        rv.addWidget(self.mo_note)
        h.addLayout(rv, 1)
        self.setCentralWidget(central)
        for w in (self.uv_shift, self.uv_fwhm, self.cd_shift, self.cd_fwhm, self.wmin, self.wmax):
            w.valueChanged.connect(lambda _: self.redraw())
        for w in (self.gauge,):
            w.currentIndexChanged.connect(lambda _: self.redraw())
        for w in (self.sticks, self.only_s, self.one_based):
            w.toggled.connect(lambda _: self.redraw())
        for w in (self.n_arrows, self.n_occ, self.n_virt):
            w.valueChanged.connect(lambda _: self.redraw())
        self._auto_range()
        self.redraw()

    # ------------------------------------------------------------------ data
    def states(self):
        st = self.r.states
        if self.only_s.isVisible() and self.only_s.isChecked():
            st = [s for s in st if s.mult == 1]
        return sorted(st, key=lambda s: s.ev)

    def _auto_range(self):
        st = self.states()
        if not st:
            return
        nms = [HC / s.ev for s in st if s.ev > 0]
        self.wmin.setValue(max(100, round((min(nms) - 30) / 10) * 10))
        self.wmax.setValue(max(self.wmin.value() + 50, round((max(nms) + 80) / 10) * 10))

    def cd_attr(self):
        a = "r_vel" if self.gauge.currentText() == "velocity" else "r_len"
        if not any(getattr(s, a) is not None for s in self.r.states):
            a = "r_len" if a == "r_vel" else "r_vel"
        return a

    def compute(self):
        grid = np.linspace(self.wmin.value(), self.wmax.value(), 2000)
        st = self.states()
        uv = qcout.spectrum([s for s in st if s.ev + self.uv_shift.value() > 0], "f", grid, self.uv_fwhm.value(),
                            self.uv_shift.value())
        cd = qcout.spectrum([s for s in st if s.ev + self.cd_shift.value() > 0], self.cd_attr(), grid,
                            self.cd_fwhm.value(), self.cd_shift.value())
        return grid, uv, cd

    def redraw(self):
        for k, w in (("uv_shift", self.uv_shift), ("uv_fwhm", self.uv_fwhm), ("cd_shift", self.cd_shift),
                     ("cd_fwhm", self.cd_fwhm)):
            self.st.setValue("spectra/" + k, w.value())
        grid, uv, cd = self.compute()
        st = self.states()
        ser = []
        if uv is not None:
            ser.append(dict(x=grid, y=uv, color="#1e5aa8", name="calculated"))
            if self.sticks.isChecked():
                ser.append(dict(x=[HC / (s.ev + self.uv_shift.value()) for s in st if s.f is not None],
                                y=[s.f for s in st if s.f is not None], color="#888", kind="sticks", width=1.0,
                                axis="right"))
            if self.exp["uv"] is not None:
                ex, ey = self.exp["uv"]
                ser.append(dict(x=ex, y=ey / max(np.abs(ey).max(), 1e-30) * uv.max(), color="#222", dash=True,
                                name="experiment (scaled)"))
        self.uv.set(ser, "Wavelength (nm)", "ε (M⁻¹ cm⁻¹)", "f" if self.sticks.isChecked() else "",
                    title=f"UV-vis   (shift {self.uv_shift.value():+.2f} eV, FWHM {self.uv_fwhm.value():.2f} eV)",
                    xrange=(self.wmin.value(), self.wmax.value()))
        ser = []
        a = self.cd_attr()
        if cd is not None:
            ser.append(dict(x=grid, y=cd, color="#c0392b", name="calculated"))
            if self.sticks.isChecked():
                ser.append(dict(x=[HC / (s.ev + self.cd_shift.value()) for s in st if getattr(s, a) is not None],
                                y=[getattr(s, a) for s in st if getattr(s, a) is not None], color="#888",
                                kind="sticks", width=1.0, axis="right"))
            if self.exp["cd"] is not None:
                ex, ey = self.exp["cd"]
                ser.append(dict(x=ex, y=ey / max(np.abs(ey).max(), 1e-30) * np.abs(cd).max(), color="#222",
                                dash=True, name="experiment (scaled)"))
        gname = "velocity" if a == "r_vel" else "length"
        self.cd.set(ser, "Wavelength (nm)", "Δε (M⁻¹ cm⁻¹)", "R (10⁻⁴⁰ cgs)" if self.sticks.isChecked() else "",
                    title=f"CD   ({gname} gauge, shift {self.cd_shift.value():+.2f} eV, FWHM {self.cd_fwhm.value():.2f} eV)",
                    xrange=(self.wmin.value(), self.wmax.value()), zero=True)
        self._fill_table(st)
        self._mo_diagram()

    def _fill_table(self, st):
        from .calc_panel import conf_text
        homo = self.r.homo() if self.r.mos else None
        t = self.tbl
        t.setRowCount(len(st))
        for k, s in enumerate(st):
            pre = {1: "S", 2: "D", 3: "T"}.get(s.mult, "")
            vals = [f"{pre}{s.n}", f"{s.ev:.3f}", f"{s.nm:.1f}",
                    f"{HC / (s.ev + self.uv_shift.value()):.1f}" if s.ev + self.uv_shift.value() > 0 else "",
                    f"{HC / (s.ev + self.cd_shift.value()):.1f}" if s.ev + self.cd_shift.value() > 0 else "",
                    "" if s.f is None else f"{s.f:.4f}", "" if s.r_len is None else f"{s.r_len:.2f}",
                    "" if s.r_vel is None else f"{s.r_vel:.2f}", conf_text(s, homo)]
            for c, v in enumerate(vals):
                it = QTableWidgetItem(v)
                it.setFlags(it.flags() & ~Qt.ItemIsEditable)
                t.setItem(k, c, it)
        t.resizeColumnsToContents()

    def _state_sel(self):
        rows = self.tbl.selectionModel().selectedRows()
        st = self.states()
        if rows:
            s = st[rows[0].row()]
            self.uv.marker_x = HC / (s.ev + self.uv_shift.value())
            self.cd.marker_x = HC / (s.ev + self.cd_shift.value())
            self.uv.update()
            self.cd.update()

    def _mo_data(self):
        from . import tddft_export as T
        return T.from_result(self.r)

    def _mo_diagram(self):
        try:
            from . import tddft_export as T
            mos, states = self._mo_data()
            lines, texts = T.mo_diagram_objects(mos, states, self.n_arrows.value(), self.n_occ.value(),
                                                self.n_virt.value(), self.one_based.isChecked(),
                                                self.uv_shift.value())
            self.mo.set_objects(lines, texts)
            self.mo_note.setText("MO diagram: main configuration of S1…Sn, wavelengths with the UV-vis shift. "
                                 "Right-click it to copy or save a picture.")
        except ImportError:
            self.mo_note.setText("The MO diagram and the Excel workbook need openpyxl:  pip install openpyxl")
        except Exception as ex:  # noqa: BLE001
            self.mo.set_objects([], [])
            self.mo_note.setText(f"No MO diagram: {ex}")

    # ------------------------------------------------------------------ actions
    def load_exp(self, key):
        path, _ = QFileDialog.getOpenFileName(self, "Experimental spectrum", self.st.value("lastdir", ""),
                                              "Data (*.csv *.txt *.dat *.asc);;All files (*)")
        if not path:
            return
        try:
            self.exp[key] = read_xy(path)
        except Exception as ex:  # noqa: BLE001
            return QMessageBox.warning(self, "Spectrum", str(ex))
        self.redraw()

    def _ask(self, title, name, filt):
        last = self.st.value("lastdir", os.path.dirname(self.r.path))
        path, _ = QFileDialog.getSaveFileName(self, title, os.path.join(last, name), filt)
        if path:
            self.st.setValue("lastdir", os.path.dirname(path))
        return path

    def _base(self):
        return f"{self.r.name}_shift{self.uv_shift.value():+.2f}eV"

    def _tables(self):
        grid, uv, cd = self.compute()
        spec = {"Wavelength_nm": grid, "Energy_eV": HC / grid, "Wavenumber_cm-1": 1e7 / grid}
        if uv is not None:
            spec["Epsilon_M-1cm-1"] = uv
        if cd is not None:
            spec["DeltaEpsilon_M-1cm-1"] = cd
        trans = []
        for s in self.states():
            trans.append({"State": f"{ {1: 'S', 2: 'D', 3: 'T'}.get(s.mult, '')}{s.n}", "Energy_eV": s.ev,
                          "Wavelength_nm": s.nm,
                          "Wavelength_nm_UV_shifted": HC / (s.ev + self.uv_shift.value()),
                          "Wavelength_nm_CD_shifted": HC / (s.ev + self.cd_shift.value()),
                          "f_osc": s.f, "R_length_1e-40cgs": s.r_len, "R_velocity_1e-40cgs": s.r_vel})
        settings = {"File": self.r.path, "Program": self.r.version or self.r.program,
                    "UV shift (eV)": self.uv_shift.value(), "UV FWHM (eV)": self.uv_fwhm.value(),
                    "CD shift (eV)": self.cd_shift.value(), "CD FWHM (eV)": self.cd_fwhm.value(),
                    "CD gauge": "velocity" if self.cd_attr() == "r_vel" else "length",
                    "Broadening": "Gaussian in energy; eps = f/4.319e-9·g, deps = nu·R/2.296e-39·g (cm-1)"}
        return spec, trans, settings

    def export_csv(self):
        path = self._ask("Export CSV", self._base() + ".csv", "CSV (*.csv)")
        if not path:
            return
        spec, trans, _ = self._tables()
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(list(spec))
            for row in zip(*spec.values()):
                w.writerow([f"{v:.6g}" for v in row])
        tp = os.path.splitext(path)[0] + "_transitions.csv"
        with open(tp, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(trans[0]) if trans else ["State"])
            w.writeheader()
            for t in trans:
                w.writerow({k: ("" if v is None else v) for k, v in t.items()})
        self.statusBar().showMessage(f"Saved {os.path.basename(path)} and {os.path.basename(tp)}", 10000)

    def export_excel(self):
        try:
            import openpyxl
        except ImportError:
            return QMessageBox.warning(self, "Excel", "Excel export needs openpyxl:  pip install openpyxl")
        path = self._ask("Export Excel", self._base() + ".xlsx", "Excel (*.xlsx)")
        if not path:
            return
        spec, trans, settings = self._tables()
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.title = "Spectrum"
        ws.append(list(spec))
        for row in zip(*spec.values()):
            ws.append([float(v) for v in row])
        ws2 = wb.create_sheet("Transitions")
        if trans:
            ws2.append(list(trans[0]))
            for t in trans:
                ws2.append([v for v in t.values()])
        ws3 = wb.create_sheet("Settings")
        for k, v in settings.items():
            ws3.append([k, v])
        try:
            wb.save(path)
        except PermissionError:
            return QMessageBox.warning(self, "Excel", f"Cannot write {path} – close it in Excel first.")
        self.statusBar().showMessage(f"Saved {os.path.basename(path)}", 10000)

    def export_workbook(self):
        try:
            from . import tddft_export as T
        except ImportError:
            return QMessageBox.warning(self, "Excel", "The workbook needs openpyxl:  pip install openpyxl")
        path = self._ask("Excel workbook", f"{self.r.name}_MO_diagram.xlsx", "Excel (*.xlsx)")
        if not path:
            return
        try:
            mos, states = self._mo_data()
            sig = lambda fwhm: fwhm / (2 * np.sqrt(np.log(2)))          # the workbook uses σ (1/e half-width)
            msg = T.build(mos, states, os.path.basename(self.r.path), path, self.n_arrows.value(),
                          self.n_occ.value(), self.n_virt.value(), self.one_based.isChecked(),
                          self.uv_shift.value(), self.cd_shift.value(), sig(self.uv_fwhm.value()),
                          sig(self.cd_fwhm.value()), "velocity" if self.cd_attr() == "r_vel" else "length")
        except PermissionError:
            return QMessageBox.warning(self, "Excel", f"Cannot write {path} – close it in Excel first.")
        except Exception as ex:  # noqa: BLE001
            return QMessageBox.warning(self, "Excel", str(ex))
        self.statusBar().showMessage(f"Saved {os.path.basename(path)} – {msg}", 15000)
        QDesktopServices.openUrl(QUrl.fromLocalFile(path))

    def export_cdxml(self):
        try:
            from . import tddft_export as T
        except ImportError:
            return QMessageBox.warning(self, "ChemDraw", "The MO diagram needs openpyxl:  pip install openpyxl")
        path = self._ask("ChemDraw MO diagram", f"{self.r.name}_MO_diagram.cdxml", "ChemDraw XML (*.cdxml)")
        if not path:
            return
        mos, states = self._mo_data()
        T.build_cdxml(mos, states, path, self.n_arrows.value(), self.n_occ.value(), self.n_virt.value(),
                      self.one_based.isChecked(), self.uv_shift.value())
        self.statusBar().showMessage(f"Saved {os.path.basename(path)} – open it in ChemDraw and copy it into "
                                     "PowerPoint.", 15000)
        QDesktopServices.openUrl(QUrl.fromLocalFile(path))


def open_spectra(main, r):
    w = SpectraWindow(main, r)
    main._spectra_windows = getattr(main, "_spectra_windows", []) + [w]
    w.show()
    w.raise_()
    return w
