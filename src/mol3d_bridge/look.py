"""Appearance of a 3D view ("look"), Chemcraft-style: style, atom and bond sizes, element colors, bond color,
shine (highlight strength / size, shadow depth), opacity of atoms and bonds, background, outlines, label size.

Every MolView has its own look; named templates are stored in QSettings (looks/templates) and one of them
is the default for new views (looks/default). The View… window edits the look of one view live."""
from __future__ import annotations

import copy
import json

from PySide6.QtCore import QSettings, Qt
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QCheckBox, QColorDialog, QComboBox, QDialog, QDoubleSpinBox, QFormLayout,
                               QGridLayout, QGroupBox, QHBoxLayout, QInputDialog, QLabel, QMessageBox, QPushButton,
                               QScrollArea, QSlider, QToolButton, QVBoxLayout, QWidget)

DEFAULT = {"style": "Ball & Stick", "atom_scale": 1.0, "bond_scale": 1.0, "colors": {}, "bond_mode": "atoms",
           "bond_color": "#8c8c91", "spec": 0.55, "shin": 60.0, "amb": 0.30, "atom_alpha": 1.0, "bond_alpha": 1.0,
           "background": "", "outline": False, "label_scale": 1.0, "orders": True}

BUILTIN = {
    "Default (glossy, GaussView-like)": {},
    "Chemcraft-like (matte, pastel)": {"atom_scale": 0.9, "bond_scale": 0.8, "spec": 0.25, "shin": 20.0, "amb": 0.42,
                                       "colors": {"C": "#8f8f8f", "H": "#f2f2f2", "N": "#6f8fe8", "O": "#e86a5a",
                                                  "S": "#e8d26a"}},
    "Publication (white, outlines)": {"background": "#ffffff", "outline": True, "spec": 0.35, "shin": 40.0},
    "Thin sticks": {"style": "Sticks", "bond_scale": 0.7},
    "Space filling": {"style": "Space filling", "spec": 0.4},
    "Dark background": {"background": "#1c1e24", "spec": 0.6},
    "See-through atoms (50 %)": {"atom_alpha": 0.5, "bond_alpha": 0.8},
    "Grey bonds": {"bond_mode": "single", "bond_color": "#9a9aa0"},
    "Simple ball & stick (single bonds only)": {"orders": False},
}
COMMON = ("H", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Br", "I", "B")


def full(d=None):
    out = copy.deepcopy(DEFAULT)
    for k, v in (d or {}).items():
        if k in DEFAULT:
            out[k] = copy.deepcopy(v)
    return out


def _st(st=None):
    return st if st is not None else QSettings("Mol3DBridge", "Mol3DBridge")


def templates(st=None):
    """name → look (built-ins first, then your own)."""
    out = {k: full(v) for k, v in BUILTIN.items()}
    try:
        own = json.loads(_st(st).value("looks/templates", "") or "{}")
    except ValueError:
        own = {}
    for k, v in own.items():
        out[k] = full(v)
    return out


def own_templates(st=None):
    try:
        return json.loads(_st(st).value("looks/templates", "") or "{}")
    except ValueError:
        return {}


def save_template(name, look, st=None):
    st = _st(st)
    own = own_templates(st)
    own[name] = {k: v for k, v in full(look).items() if v != DEFAULT[k]}
    st.setValue("looks/templates", json.dumps(own))


def delete_template(name, st=None):
    st = _st(st)
    own = own_templates(st)
    own.pop(name, None)
    st.setValue("looks/templates", json.dumps(own))


def default_name(st=None):
    return _st(st).value("looks/default", "Default (glossy, GaussView-like)")


def initial(st=None):
    """The look new views start with."""
    t = templates(st)
    return copy.deepcopy(t.get(default_name(st)) or full())


def apply(view, look):
    """Give a MolView a look (and redraw)."""
    view.look = full(look)
    view.style = view.look["style"]
    view.outline = bool(view.look["outline"])
    view.look_version = getattr(view, "look_version", 0) + 1
    sig = getattr(view, "lookChanged", None)
    if sig is not None:
        sig.emit()
    view.update()


def current(view):
    """The view's look, including style / outlines changed elsewhere (View menu, right-click menu)."""
    lk = full(getattr(view, "look", None))
    lk["style"] = getattr(view, "style", lk["style"])
    lk["outline"] = bool(getattr(view, "outline", lk["outline"]))
    return lk


def all_views():
    from PySide6.QtWidgets import QApplication
    from .app import MolView
    out = []
    for w in QApplication.topLevelWidgets():
        out += [v for v in w.findChildren(MolView)]
        if isinstance(w, MolView):
            out.append(w)
    return out


# ----------------------------------------------------------------------------- window
def _swatch(btn, hexcol):
    btn.setStyleSheet(f"QToolButton {{ background: {hexcol}; border: 1px solid #777; border-radius: 3px; }}")


class LookDialog(QDialog):
    """View window: the look of one 3D view, changed live; templates."""

    def __init__(self, view, parent=None, title=""):
        super().__init__(parent or view.window())
        self.view = view
        self.setWindowTitle("View – " + (title or "appearance"))
        self.resize(470, 700)
        self.st = _st(getattr(view.window(), "st", None))
        self._busy = False
        outer = QVBoxLayout(self)
        trow = QHBoxLayout()
        self.tmpl = QComboBox()
        self._fill_templates()
        self.tmpl.activated.connect(self._use_template)
        b_save = QPushButton("Save as template…")
        b_save.clicked.connect(self._save)
        b_del = QPushButton("Delete")
        b_del.clicked.connect(self._delete)
        trow.addWidget(QLabel("Template"))
        trow.addWidget(self.tmpl, 1)
        trow.addWidget(b_save)
        trow.addWidget(b_del)
        outer.addLayout(trow)
        sa = QScrollArea()
        sa.setWidgetResizable(True)
        inner = QWidget()
        sa.setWidget(inner)
        outer.addWidget(sa, 1)
        v = QVBoxLayout(inner)

        g = QGroupBox("Model")
        f = QFormLayout(g)
        from .app import MolView
        self.style = QComboBox()
        self.style.addItems(MolView.STYLES)
        self.style.currentTextChanged.connect(lambda t: self._set("style", t))
        f.addRow("Style", self.style)
        self.atom_scale = self._slider(f, "Atom size", 0.4, 2.0, "atom_scale")
        self.bond_scale = self._slider(f, "Bond thickness", 0.3, 2.5, "bond_scale")
        brow = QHBoxLayout()
        self.bond_mode = QComboBox()
        self.bond_mode.addItem("colored like the atoms", "atoms")
        self.bond_mode.addItem("one color", "single")
        self.bond_mode.currentIndexChanged.connect(lambda _: self._set("bond_mode", self.bond_mode.currentData()))
        self.bond_col = QToolButton()
        self.bond_col.setFixedSize(36, 22)
        self.bond_col.clicked.connect(self._pick_bond_color)
        brow.addWidget(self.bond_mode, 1)
        brow.addWidget(self.bond_col)
        f.addRow("Bonds", brow)
        self.orders = QCheckBox("Show bond orders (double / triple bonds)")
        self.orders.setToolTip("Off: every bond is drawn as one stick – simple ball & stick")
        self.orders.toggled.connect(lambda on: self._set("orders", on))
        f.addRow(self.orders)
        self.label_scale = self._slider(f, "Label size", 0.6, 2.0, "label_scale")
        v.addWidget(g)

        g = QGroupBox("Surface of atoms and bonds")
        f = QFormLayout(g)
        self.spec = self._slider(f, "Shine (highlight)", 0.0, 1.2, "spec")
        self.shin = self._slider(f, "Highlight: broad ↔ sharp", 5.0, 200.0, "shin")
        self.amb = self._slider(f, "Shadows: deep ↔ soft", 0.08, 0.7, "amb")
        self.atom_alpha = self._slider(f, "Atom opacity", 0.1, 1.0, "atom_alpha")
        self.bond_alpha = self._slider(f, "Bond opacity", 0.1, 1.0, "bond_alpha")
        self.outline = QCheckBox("Black outlines (CYLview-like)")
        self.outline.toggled.connect(lambda on: self._set("outline", on))
        f.addRow(self.outline)
        v.addWidget(g)

        g = QGroupBox("Background")
        h = QHBoxLayout(g)
        self.bg = QToolButton()
        self.bg.setFixedSize(36, 22)
        self.bg.clicked.connect(self._pick_bg)
        b_bgdef = QPushButton("Program default")
        b_bgdef.clicked.connect(lambda: self._set("background", ""))
        h.addWidget(self.bg)
        h.addWidget(b_bgdef)
        h.addStretch()
        v.addWidget(g)

        g = QGroupBox("Element colors")
        self.colgrid = QGridLayout(g)
        self.colgrid.setSpacing(4)
        v.addWidget(g)
        b_reset_c = QPushButton("Standard element colors")
        b_reset_c.clicked.connect(lambda: self._set("colors", {}))
        v.addWidget(b_reset_c)
        v.addStretch()

        brow = QHBoxLayout()
        b_all = QPushButton("Apply to all views")
        b_all.setToolTip("Give every open 3D view (main window, StrainViz, TS search …) this look")
        b_all.clicked.connect(self._apply_all)
        b_def = QPushButton("Use for new views")
        b_def.setToolTip("Save as template (if needed) and make it the start look of every new 3D view")
        b_def.clicked.connect(self._make_default)
        b_reset = QPushButton("Reset")
        b_reset.clicked.connect(lambda: self._load(full()) or apply(self.view, full()))
        b_close = QPushButton("Close")
        b_close.clicked.connect(self.close)
        for b in (b_all, b_def, b_reset):
            brow.addWidget(b)
        brow.addStretch()
        brow.addWidget(b_close)
        outer.addLayout(brow)
        self._load(current(view))

    # ---- widgets
    def _slider(self, form, label, lo, hi, key):
        row = QHBoxLayout()
        sl = QSlider(Qt.Horizontal)
        sl.setRange(0, 200)
        sp = QDoubleSpinBox()
        sp.setRange(lo, hi)
        sp.setDecimals(2 if hi < 10 else 0)
        sp.setSingleStep((hi - lo) / 50)
        sp.setFixedWidth(72)
        sl.valueChanged.connect(lambda x: sp.setValue(lo + (hi - lo) * x / 200))
        sp.valueChanged.connect(lambda val: (sl.blockSignals(True), sl.setValue(int(round(200 * (val - lo) / (hi - lo)))),
                                             sl.blockSignals(False), self._set(key, float(val))))
        row.addWidget(sl, 1)
        row.addWidget(sp)
        form.addRow(label, row)
        return sp

    def _fill_templates(self):
        self.tmpl.blockSignals(True)
        self.tmpl.clear()
        self.tmpl.addItem("— choose —", None)
        dn = default_name(self.st)
        for name in templates(self.st):
            self.tmpl.addItem(name + ("  (default)" if name == dn else ""), name)
        self.tmpl.blockSignals(False)

    def _load(self, lk):
        self._busy = True
        try:
            self.style.setCurrentText(lk["style"])
            for k in ("atom_scale", "bond_scale", "label_scale", "spec", "shin", "amb", "atom_alpha", "bond_alpha"):
                getattr(self, k).setValue(float(lk[k]))
            self.bond_mode.setCurrentIndex(max(0, self.bond_mode.findData(lk["bond_mode"])))
            _swatch(self.bond_col, lk["bond_color"])
            self.outline.setChecked(bool(lk["outline"]))
            self.orders.setChecked(bool(lk["orders"]))
            bgc = lk["background"] or ("#1c1e24" if getattr(self.view, "dark", False) else "#f6f7f9")
            _swatch(self.bg, bgc)
            self._fill_colors(lk)
        finally:
            self._busy = False

    def _fill_colors(self, lk):
        from .app import color_of
        while self.colgrid.count():
            w = self.colgrid.takeAt(0).widget()
            if w is not None:
                w.deleteLater()
        present = []
        m = getattr(self.view, "mol", None)
        if m is not None:
            for a in m.GetAtoms():
                s = a.GetSymbol()
                if s != "*" and s not in present:
                    present.append(s)
        syms = present + [s for s in COMMON if s not in present]
        for k, s in enumerate(syms):
            b = QToolButton()
            b.setText(s)
            b.setFixedSize(44, 26)
            col = lk["colors"].get(s) or color_of(s).name()
            light = QColor(col).lightness() > 140
            b.setStyleSheet(f"QToolButton {{ background:{col}; color:{'black' if light else 'white'}; "
                            f"font-weight:{'bold' if s in present else 'normal'}; border:1px solid #777; "
                            "border-radius:3px; }")
            b.setToolTip(f"{s}: click to change" + ("  (in this molecule)" if s in present else ""))
            b.clicked.connect(lambda _=False, s=s: self._pick_elem(s))
            self.colgrid.addWidget(b, k // 6, k % 6)

    # ---- changes
    def _set(self, key, val):
        if self._busy:
            return
        lk = current(self.view)
        lk[key] = val
        apply(self.view, lk)
        if key in ("colors", "background", "bond_color"):
            self._load(lk)

    def _pick_elem(self, s):
        from .app import color_of
        lk = current(self.view)
        c = QColorDialog.getColor(QColor(lk["colors"].get(s) or color_of(s).name()), self, f"Color of {s}")
        if c.isValid():
            cols = dict(lk["colors"])
            cols[s] = c.name()
            self._set("colors", cols)

    def _pick_bond_color(self):
        lk = current(self.view)
        c = QColorDialog.getColor(QColor(lk["bond_color"]), self, "Bond color")
        if c.isValid():
            self._busy = True
            self.bond_mode.setCurrentIndex(self.bond_mode.findData("single"))
            self._busy = False
            lk["bond_mode"], lk["bond_color"] = "single", c.name()
            apply(self.view, lk)
            self._load(lk)

    def _pick_bg(self):
        lk = current(self.view)
        c = QColorDialog.getColor(QColor(lk["background"] or "#f6f7f9"), self, "Background")
        if c.isValid():
            self._set("background", c.name())

    # ---- templates
    def _use_template(self, i):
        name = self.tmpl.itemData(i)
        if not name:
            return
        lk = templates(self.st)[name]
        apply(self.view, lk)
        self._load(lk)

    def _save(self):
        name, ok = QInputDialog.getText(self, "Save look", "Template name:")
        name = name.strip()
        if not ok or not name:
            return
        if name in BUILTIN:
            return QMessageBox.information(self, "Templates", "That name belongs to a built-in template.")
        save_template(name, current(self.view), self.st)
        self._fill_templates()
        self.tmpl.setCurrentIndex(self.tmpl.findData(name))

    def _delete(self):
        name = self.tmpl.currentData()
        if not name or name in BUILTIN:
            return QMessageBox.information(self, "Templates", "Choose one of your own templates to delete.")
        delete_template(name, self.st)
        self._fill_templates()

    def _make_default(self):
        name = self.tmpl.currentData()
        cur = current(self.view)
        if not name or templates(self.st).get(name) != cur:
            name, ok = QInputDialog.getText(self, "Look for new views", "Save this look as template:",
                                            text="My look")
            name = name.strip()
            if not ok or not name:
                return
            if name not in BUILTIN:
                save_template(name, cur, self.st)
        self.st.setValue("looks/default", name)
        self._fill_templates()
        self.tmpl.setCurrentIndex(self.tmpl.findData(name))

    def _apply_all(self):
        for v in all_views():
            if v is not self.view:
                apply(v, current(self.view))


def open_dialog(view, title=""):
    d = getattr(view, "_look_dlg", None)
    if d is None or not d.isVisible():
        d = LookDialog(view, title=title)
        d.setAttribute(Qt.WA_DeleteOnClose)
        view._look_dlg = d
        d.destroyed.connect(lambda *_: setattr(view, "_look_dlg", None))
    d.show()
    d.raise_()
    return d
