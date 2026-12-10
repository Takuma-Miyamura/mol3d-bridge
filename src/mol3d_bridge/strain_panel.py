"""StrainViz result view for Mol3D Bridge: bonds colored by strain, legend, totals, top bonds."""
from __future__ import annotations

import os

from PySide6.QtCore import QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QLinearGradient, QPainter, QPen
from PySide6.QtWidgets import (QCheckBox, QComboBox, QDockWidget, QDoubleSpinBox, QFileDialog, QHBoxLayout,
                               QLabel, QListWidget, QListWidgetItem, QPushButton, QVBoxLayout, QWidget)

from . import strain


class Legend(QWidget):
    """Color bar with the minimum and maximum of the shown strain type."""

    def __init__(self):
        super().__init__()
        self.lo = self.hi = 0.0
        self.cmap = None
        self.fixed = False
        self.setMinimumHeight(46)

    def set_range(self, lo, hi, cmap=None, fixed=False):
        self.lo, self.hi, self.cmap, self.fixed = lo, hi, cmap, fixed
        self.update()

    def paintEvent(self, _):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        r = QRectF(8, 6, self.width() - 16, 16)
        g = QLinearGradient(r.topLeft(), r.topRight())
        for k in range(11):
            g.setColorAt(k / 10, QColor.fromRgbF(*strain.cmap_rgb(k / 10, self.cmap)))
        p.setPen(QPen(QColor(120, 120, 120), 1))
        p.setBrush(g)
        p.drawRoundedRect(r, 4, 4)
        p.setPen(self.palette().text().color())
        f = QFont()
        f.setPointSize(8)
        p.setFont(f)
        p.drawText(QRectF(8, 24, 140, 16), Qt.AlignLeft, f"{self.lo:.3f}")
        p.drawText(QRectF(self.width() - 148, 24, 140, 16), Qt.AlignRight,
                   f"{self.hi:.3f} kcal/mol" + ("  (fixed)" if self.fixed else ""))


class ScaleBox(QWidget):
    """Color scale: this molecule's own min–max, or a fixed range (per strain type) that is kept for every
    molecule – so several molecules can be compared on the same scale."""
    changed = Signal()

    def __init__(self, st):
        super().__init__()
        self.st = st
        self.kind = "Total"
        self.auto_range = (0.0, 1.0)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        row = QHBoxLayout()
        self.fixed = QCheckBox("Fixed scale")
        self.fixed.setToolTip("Use the same minimum and maximum for every molecule (to compare them). "
                              "Bonds outside the range get the end colors.")
        self.lo = QDoubleSpinBox()
        self.hi = QDoubleSpinBox()
        for b in (self.lo, self.hi):
            b.setDecimals(3)
            b.setRange(-1000.0, 1000.0)
            b.setSingleStep(0.1)
            b.setKeyboardTracking(False)
            b.valueChanged.connect(self._values_edited)
        self.fixed.toggled.connect(self._edited)
        row.addWidget(self.fixed)
        row.addWidget(self.lo, 1)
        row.addWidget(QLabel("to"))
        row.addWidget(self.hi, 1)
        lay.addLayout(row)
        row = QHBoxLayout()
        b = QPushButton("Use this range")
        b.clicked.connect(self._take)
        self.cmap = QComboBox()
        self.cmap.addItems(list(strain.COLORMAPS))
        self.cmap.setCurrentText(st.value("strain/cmap", list(strain.COLORMAPS)[0]))
        self.cmap.currentTextChanged.connect(lambda t: (st.setValue("strain/cmap", t), self.changed.emit()))
        row.addWidget(b)
        row.addWidget(self.cmap, 1)
        lay.addLayout(row)

    def set_kind(self, kind, auto_lo, auto_hi):
        self.kind, self.auto_range = kind, (auto_lo, auto_hi)
        rng = self.st.value(f"strain/range_{kind}", None)
        on = self.st.value("strain/fixed", False, type=bool)
        for w in (self.fixed, self.lo, self.hi):
            w.blockSignals(True)
        self.fixed.setChecked(on)
        if rng:
            self.lo.setValue(float(rng[0]))
            self.hi.setValue(float(rng[1]))
        else:
            self.lo.setValue(round(auto_lo, 3))
            self.hi.setValue(round(auto_hi, 3))
            if on:                                  # first molecule shown defines this type's fixed range
                self.st.setValue(f"strain/range_{kind}", [self.lo.value(), self.hi.value()])
        for w in (self.fixed, self.lo, self.hi):
            w.blockSignals(False)

    def _take(self):
        self.lo.setValue(round(self.auto_range[0], 3))
        self.hi.setValue(round(self.auto_range[1], 3))
        self.fixed.setChecked(True)
        self._edited()

    def _values_edited(self, *_):
        if not self.fixed.isChecked():
            self.fixed.blockSignals(True)
            self.fixed.setChecked(True)                 # typing a range means: use it
            self.fixed.blockSignals(False)
        self._edited()

    def _edited(self, *_):
        on = self.fixed.isChecked()
        self.st.setValue("strain/fixed", on)
        if on:
            self.st.setValue(f"strain/range_{self.kind}", [self.lo.value(), self.hi.value()])
        self.changed.emit()

    def range(self):
        """(lo, hi, fixed?)"""
        if self.fixed.isChecked() and self.hi.value() > self.lo.value():
            return self.lo.value(), self.hi.value(), True
        return self.auto_range[0], self.auto_range[1], False

    def colormap(self):
        name = self.cmap.currentText()
        return None if strain.COLORMAPS.get(name) is None else name


def apply_scale(view, res, kind, box: ScaleBox, legend: Legend):
    """Color the bonds of `view` for strain type `kind`; returns (lo, hi, span, cmap)."""
    vals = res.values(kind)
    box.set_kind(kind, min(vals.values()), max(vals.values()))
    lo, hi, fixed = box.range()
    span = (hi - lo) or 1.0
    cmap = box.colormap()
    view.legend = (lo, hi, f"{kind} strain (kcal/mol)", cmap)
    view.bond_colors = {k: QColor.fromRgbF(*strain.cmap_rgb((v - lo) / span, cmap)) for k, v in vals.items()}
    view.update()
    legend.set_range(lo, hi, cmap, fixed)
    return lo, hi, span, cmap


class StrainPanel(QDockWidget):
    def __init__(self, main):
        super().__init__("StrainViz", main)
        self.main = main
        self.res: strain.StrainResult | None = None
        self.setObjectName("StrainViz")
        w = QWidget()
        lay = QVBoxLayout(w)
        self.title = QLabel("")
        self.title.setWordWrap(True)
        self.title.setTextFormat(Qt.RichText)
        self.kind = QComboBox()
        self.kind.currentTextChanged.connect(self.show_kind)
        row = QHBoxLayout()
        row.addWidget(QLabel("Show"))
        row.addWidget(self.kind, 1)
        self.legend = Legend()
        self.scale = ScaleBox(main.st)
        self.scale.changed.connect(lambda: self.show_kind(self.kind.currentText()))
        self.totals = QLabel("")
        self.totals.setTextFormat(Qt.RichText)
        self.flags = QLabel("")
        self.flags.setWordWrap(True)
        self.flags.setStyleSheet("color: #b05000")
        self.top = QListWidget()
        self.top.itemClicked.connect(self.pick)
        note = QLabel("Colors: least → most strained bond of the shown type, or your fixed scale (same "
                      "range for every molecule). Atom numbers as in StrainViz (from 1). Click a bond to select it.")
        note.setWordWrap(True)
        note.setStyleSheet("color: gray")
        b_close = QPushButton("Normal colors")
        b_close.clicked.connect(self.clear)
        lay.addWidget(self.title)
        lay.addLayout(row)
        lay.addWidget(self.legend)
        lay.addWidget(self.scale)
        lay.addWidget(self.totals)
        lay.addWidget(self.flags)
        lay.addWidget(QLabel("Most strained bonds"))
        lay.addWidget(self.top, 1)
        lay.addWidget(note)
        lay.addWidget(b_close)
        self.setWidget(w)
        self.setMinimumWidth(270)
        main.view.moleculeChanged.connect(self._mol_changed)

    # ------------------------------------------------------------------ data
    def set_result(self, res: strain.StrainResult):
        self.res = res
        info = res.info or {}
        sub = " · ".join(x for x in (info.get("theory"), f"job {info['job_id']}" if info.get("job_id") else "",
                                     os.path.basename(res.source)) if x)
        self.title.setText(f"<b>{res.name}</b><br><span style='color:gray'>{sub}</span>")
        self.kind.blockSignals(True)
        self.kind.clear()
        self.kind.addItems([k for k, _ in strain.KINDS if k in res.kinds])
        self.kind.blockSignals(False)
        rows = "".join(f"<tr><td>{'<b>' if k == 'Total' else ''}{k}{'</b>' if k == 'Total' else ''}</td>"
                       f"<td align='right'>{'<b>' if k == 'Total' else ''}{res.totals[k]:.2f}"
                       f"{'</b>' if k == 'Total' else ''}</td><td>&nbsp;kcal/mol</td></tr>"
                       for k, _ in strain.KINDS if k in res.totals)
        self.totals.setText(f"<table cellspacing='2'>{rows}</table>")
        flags = info.get("flags") or []
        self.flags.setText("\n".join("⚠ " + f for f in flags))
        self.flags.setVisible(bool(flags))
        self.show_kind(self.kind.currentText())
        self.show()
        self.raise_()

    def show_kind(self, kind):
        if not self.res or not kind:
            return
        view = self.main.view
        view.index_base = 1
        lo, hi, span, cmap = apply_scale(view, self.res, kind, self.scale, self.legend)
        self.top.clear()
        for (i, j), v in self.res.top(kind, 25):
            it = QListWidgetItem(f"{self.res.label(i)}–{self.res.label(j)}    {v:.3f} kcal/mol")
            it.setForeground(QColor.fromRgbF(*strain.cmap_rgb((v - lo) / span, cmap)).darker(150))
            it.setData(Qt.UserRole, (i, j))
            self.top.addItem(it)

    def pick(self, item):
        i, j = item.data(Qt.UserRole)
        v = self.main.view
        v.sel = [i, j]
        v.update()
        kind = self.kind.currentText()
        val = self.res.values(kind).get((min(i, j), max(i, j)), 0.0)
        import numpy as np
        pos = v.positions()
        d = float(np.linalg.norm(pos[i] - pos[j]))
        self.main.statusBar().showMessage(
            f"{self.res.label(i)}–{self.res.label(j)} (StrainViz numbering): {kind} strain {val:.3f} kcal/mol, "
            f"bond length {d:.3f} Å")

    def clear(self):
        self.main.view.bond_colors = None
        self.main.view.index_base = self.main.view.numbering()
        self.main.view.legend = None
        self.main.view.update()
        self.hide()

    def _mol_changed(self):
        if self.res is not None and self.main.view.mol is not self.res.mol:
            self.res = None
            self.main.view.index_base = self.main.view.numbering()
            self.hide()


def open_strain(main, path=None):
    """File ▸ Open StrainViz result…"""
    if not path:
        path, _ = QFileDialog.getOpenFileName(
            main, "Open StrainViz result", main.st.value("lastdir", os.path.expanduser("~")),
            "StrainViz result (*_strainviz.zip *.zip total_force.txt *.xyz);;All files (*)")
        if not path:
            return
    main.st.setValue("lastdir", os.path.dirname(path))
    try:
        res = strain.load(path)
    except Exception as ex:  # noqa: BLE001
        return main.error(f"Could not open the StrainViz result:\n{ex}")
    main.load_external_3d(res.mol, f"StrainViz result {res.name}")
    if getattr(main, "strain_panel", None) is None:
        main.strain_panel = StrainPanel(main)
        main.addDockWidget(Qt.RightDockWidgetArea, main.strain_panel)
    main.strain_panel.set_result(res)
    t = res.totals.get("Total")
    main.statusBar().showMessage(f"StrainViz: {res.name}" + (f" – total strain {t:.2f} kcal/mol" if t else ""))
