"""Builder dock (GaussView-like): element / group / ring palettes, click-to-place, and tools for the selected
atoms – element, delete, hydrogens, bond order, bond / angle / dihedral (live), atom list, freeze, mirror,
NICS probes, HOMA."""
from __future__ import annotations

import math

import numpy as np
from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QAbstractItemView, QButtonGroup, QCheckBox, QComboBox, QDialog,
                               QDialogButtonBox, QDoubleSpinBox, QFormLayout, QGridLayout, QGroupBox,
                               QHBoxLayout, QHeaderView, QLabel, QMessageBox, QPushButton, QRadioButton,
                               QScrollArea, QSlider, QTableWidget, QTableWidgetItem, QToolButton, QVBoxLayout,
                               QWidget)
from rdkit import Chem

from . import builder as B

# --------------------------------------------------------------------------- periodic table
_ROWS = [
    "H . . . . . . . . . . . . . . . . He",
    "Li Be . . . . . . . . . . B C N O F Ne",
    "Na Mg . . . . . . . . . . Al Si P S Cl Ar",
    "K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr",
    "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe",
    "Cs Ba La Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn",
    "Fr Ra Ac Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og",
    ". . . Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu .",
    ". . . Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr .",
]


def _el_color(sym):
    from .app import color_of
    c = color_of(sym)
    return c if sym in ("C", "H", "N", "O", "F", "Cl", "Br", "I", "S", "P", "B", "Si") else QColor(225, 230, 240)


class PeriodicTable(QDialog):
    def __init__(self, parent=None, current="C"):
        super().__init__(parent)
        self.setWindowTitle("Choose an element")
        self.symbol = None
        g = QGridLayout(self)
        g.setSpacing(2)
        for r, row in enumerate(_ROWS):
            for c, sym in enumerate(row.split()):
                if sym == ".":
                    continue
                b = QToolButton()
                b.setText(sym)
                b.setFixedSize(34, 30)
                col = _el_color(sym)
                light = col.lightness() > 140
                b.setStyleSheet(f"QToolButton {{ background: {col.name()}; color: {'black' if light else 'white'};"
                                f" border: {'2px solid #ff8c00' if sym == current else '1px solid #888'};"
                                " border-radius: 3px; font-weight: bold; }")
                b.clicked.connect(lambda _=False, s=sym: self._pick(s))
                g.addWidget(b, r + (1 if r >= 7 else 0), c)
        g.setRowMinimumHeight(7, 8)

    def _pick(self, s):
        self.symbol = s
        self.accept()


# --------------------------------------------------------------------------- live bond / angle / dihedral
class GeometryDialog(QDialog):
    """GaussView's Modify bond / angle / dihedral: a slider and a number, the molecule follows live."""

    def __init__(self, main, atoms):
        super().__init__(main)
        self.main, self.atoms = main, list(atoms)
        n = len(atoms)
        self.kind = {2: "Bond length", 3: "Angle", 4: "Dihedral"}[n]
        self.unit = "Å" if n == 2 else "°"
        self.setWindowTitle(f"Modify {self.kind.lower()}")
        self.cid = main.view.conf_id
        self.orig = B.single_conf(main.mol, self.cid)
        self.p0 = B.positions(self.orig)
        self.cur = B.measure(self.p0, self.atoms)
        mol = main.mol
        nb = main.view.index_base
        lab = "–".join(f"{mol.GetAtomWithIdx(a).GetSymbol()}{a + nb}" for a in self.atoms)
        lay = QVBoxLayout(self)
        head = QLabel(f"<b>{self.kind}</b> {lab}   (now {self.cur:.3f} {self.unit})")
        lay.addWidget(head)
        lo, hi = {2: (0.5, 6.0), 3: (0.0, 180.0), 4: (-180.0, 180.0)}[n]
        self.spin = QDoubleSpinBox()
        self.spin.setRange(lo, hi)
        self.spin.setDecimals(3 if n == 2 else 1)
        self.spin.setSingleStep(0.01 if n == 2 else 1.0)
        self.spin.setSuffix(" " + self.unit)
        self.spin.setValue(self.cur)
        self.slider = QSlider(Qt.Horizontal)
        self.scale = 1000 if n == 2 else 10
        self.slider.setRange(int(lo * self.scale), int(hi * self.scale))
        self.slider.setValue(int(round(self.cur * self.scale)))
        row = QHBoxLayout()
        row.addWidget(self.slider, 1)
        row.addWidget(self.spin)
        lay.addLayout(row)
        quick = QHBoxLayout()
        presets = {2: [], 3: [109.47, 120.0, 180.0], 4: [0.0, 60.0, 90.0, 120.0, 180.0, -60.0]}[n]
        for v in presets:
            b = QPushButton(f"{v:g}°")
            b.setFixedWidth(56)
            b.clicked.connect(lambda _=False, v=v: self.spin.setValue(v))
            quick.addWidget(b)
        if n == 2:
            zz = [mol.GetAtomWithIdx(a).GetAtomicNum() for a in self.atoms]
            for name, order in (("single", 1.0), ("double", 2.0), ("triple", 3.0)):
                v = B.bond_length(zz[0], zz[1], order)
                b = QPushButton(f"typical {name} {v:.2f}")
                b.clicked.connect(lambda _=False, v=v: self.spin.setValue(v))
                quick.addWidget(b)
        quick.addStretch()
        lay.addLayout(quick)
        box = QGroupBox("Move")
        bl = QVBoxLayout(box)
        self.modes = QButtonGroup(self)
        last = main.st.value("builder/move", "last")
        for key, text in B.MOVE_MODES:
            r = QRadioButton(text)
            r.setProperty("key", key)
            r.setChecked(key == last)
            self.modes.addButton(r)
            bl.addWidget(r)
        lay.addWidget(box)
        self.note = QLabel("")
        self.note.setWordWrap(True)
        self.note.setStyleSheet("color:#b25d00")
        lay.addWidget(self.note)
        hint = QLabel("Frozen atoms never move. Ctrl+M afterwards relaxes the rest.")
        hint.setStyleSheet("color:#666")
        lay.addWidget(hint)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self.slider.valueChanged.connect(lambda v: self.spin.setValue(v / self.scale))
        self.spin.valueChanged.connect(self._changed)
        self.modes.buttonToggled.connect(lambda *_: self._changed(self.spin.value()))
        main.push_undo()
        self._pushed = True

    def mode(self):
        b = self.modes.checkedButton()
        return b.property("key") if b else "last"

    def _changed(self, v):
        self.slider.blockSignals(True)
        self.slider.setValue(int(round(v * self.scale)))
        self.slider.blockSignals(False)
        try:
            m, note = B.set_internal(self.orig, self.atoms, v, self.mode(), B.frozen(self.orig))
        except Exception as ex:  # noqa: BLE001
            self.note.setText(str(ex))
            return
        self.note.setText(note)
        self._put(B.positions(m))

    def _put(self, pos):
        conf = self.main.mol.GetConformer(self.cid)
        for i, xyz in enumerate(pos):
            conf.SetAtomPosition(i, [float(x) for x in xyz])
        self.main.view.update()
        self.main.view._emit_sel()

    def accept(self):
        self.main.st.setValue("builder/move", self.mode())
        self.main.on_edit(list(range(self.main.mol.GetNumAtoms())))
        super().accept()

    def reject(self):
        self._put(self.p0)
        if self._pushed and self.main.undo:
            self.main.undo.pop()
        super().reject()


# --------------------------------------------------------------------------- atom list
class AtomList(QDialog):
    """GaussView's Atom List Editor: element, x, y, z, frozen – edit in the table."""

    def __init__(self, main):
        super().__init__(main)
        self.main = main
        self.setWindowTitle("Atom list")
        self.resize(560, 600)
        lay = QVBoxLayout(self)
        self.tbl = QTableWidget(0, 6)
        self.tbl.setHorizontalHeaderLabels(["#", "Element", "x (Å)", "y (Å)", "z (Å)", "Frozen"])
        self.tbl.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.tbl.verticalHeader().setVisible(False)
        self.tbl.setSelectionBehavior(QAbstractItemView.SelectRows)
        lay.addWidget(self.tbl, 1)
        hint = QLabel("Type a new element or coordinate and press Enter. Selecting rows selects the atoms in the "
                      "3D view (and the other way round).")
        hint.setWordWrap(True)
        hint.setStyleSheet("color:#666")
        lay.addWidget(hint)
        bb = QDialogButtonBox(QDialogButtonBox.Close)
        bb.rejected.connect(self.close)
        lay.addWidget(bb)
        self._busy = False
        self.fill()
        self.tbl.itemChanged.connect(self._edited)
        self.tbl.itemSelectionChanged.connect(self._rows_selected)
        main.view.moleculeChanged.connect(self.fill)
        main.view.selectionChanged.connect(self._sel_from_view)

    def fill(self):
        if self._busy or not self.isVisible() and self.tbl.rowCount():
            return
        m = self.main.mol
        self._busy = True
        try:
            if m is None:
                self.tbl.setRowCount(0)
                return
            p = m.GetConformer(self.main.view.conf_id).GetPositions()
            fz = set(B.frozen(m))
            self.tbl.setRowCount(m.GetNumAtoms())
            for i, a in enumerate(m.GetAtoms()):
                it = QTableWidgetItem(str(i + self.main.view.index_base))
                it.setFlags(it.flags() & ~Qt.ItemIsEditable)
                self.tbl.setItem(i, 0, it)
                sym = "Bq" if a.GetAtomicNum() == 0 else a.GetSymbol()
                self.tbl.setItem(i, 1, QTableWidgetItem(sym))
                for k in range(3):
                    self.tbl.setItem(i, 2 + k, QTableWidgetItem(f"{p[i][k]:.5f}"))
                f = QTableWidgetItem()
                f.setFlags((f.flags() | Qt.ItemIsUserCheckable) & ~Qt.ItemIsEditable)
                f.setCheckState(Qt.Checked if i in fz else Qt.Unchecked)
                self.tbl.setItem(i, 5, f)
        finally:
            self._busy = False

    def refresh_coords(self):
        if self.isVisible():
            self.fill()

    def _edited(self, it):
        if self._busy:
            return
        r, c = it.row(), it.column()
        m = self.main.mol
        try:
            if c == 1:
                sym = it.text().strip().capitalize()
                if sym == m.GetAtomWithIdx(r).GetSymbol():
                    return
                new = B.change_element(B.single_conf(m, self.main.view.conf_id), [r], sym,
                                       self.main.builder_panel.cap.isChecked())
                self.main.builder_apply(new, f"Atom {r + self.main.view.index_base} is now {sym}.", [r])
            elif 2 <= c <= 4:
                v = float(it.text().replace(",", "."))
                conf = m.GetConformer(self.main.view.conf_id)
                q = list(conf.GetAtomPosition(r))
                q[c - 2] = v
                self.main.push_undo()
                conf.SetAtomPosition(r, q)
                self.main.view.update()
                self.main.on_edit([r])
            elif c == 5:
                on = it.checkState() == Qt.Checked
                self.main.set_frozen([r], on)
        except Exception as ex:  # noqa: BLE001
            QMessageBox.warning(self, "Atom list", str(ex))
            self.fill()

    def _rows_selected(self):
        if self._busy:
            return
        rows = sorted({i.row() for i in self.tbl.selectedIndexes()})
        self._busy = True
        try:
            self.main.view.sel = rows
            self.main.view._emit_sel()
        finally:
            self._busy = False

    def _sel_from_view(self, *_):
        if self._busy or not self.isVisible():
            return
        self._busy = True
        try:
            self.tbl.clearSelection()
            for a in self.main.view.sel:
                if a < self.tbl.rowCount():
                    self.tbl.selectRow(a) if len(self.main.view.sel) == 1 else None
            if self.main.view.sel:
                self.tbl.scrollToItem(self.tbl.item(self.main.view.sel[-1], 0))
        finally:
            self._busy = False


# --------------------------------------------------------------------------- NICS probes / HOMA
class NicsDialog(QDialog):
    def __init__(self, main, rings):
        super().__init__(main)
        self.setWindowTitle("NICS probes (ghost atoms)")
        lay = QVBoxLayout(self)
        lay.addWidget(QLabel(f"{len(rings)} ring(s): probes at the ring center and along its normal."))
        f = QFormLayout()
        self.kind = QComboBox()
        self.kind.addItems(["NICS(0) and NICS(1) on both faces", "NICS(1) only (both faces)", "NICS(0) only",
                            "NICS-scan: 0 to 3 Å in 0.25 Å steps (one face)", "NICS-scan: 0 to 3 Å (both faces)"])
        f.addRow("Points", self.kind)
        lay.addLayout(f)
        info = QLabel("Then: Gaussian or ORCA input ▸ NMR. Gaussian writes the probes as Bq, ORCA as H: with a "
                      "dummy basis. NICS = −(isotropic shielding at the probe); NICS(1)zz = −(zz component).")
        info.setWordWrap(True)
        info.setStyleSheet("color:#555")
        lay.addWidget(info)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)

    def heights(self):
        k = self.kind.currentIndex()
        scan = [round(0.25 * i, 2) for i in range(13)]
        return [((0.0, 1.0), True), ((1.0,), True), ((0.0,), False), (scan, False), (scan, True)][k]


def homa_report(main):
    m = main.mol
    sub = B.single_conf(m, main.view.conf_id)
    rows = []
    sel = [a for a in main.view.sel if sub.GetAtomWithIdx(a).GetAtomicNum() > 1]
    if len(sel) >= 5:
        o = B.ring_order(sub, sel)
        if o:
            rows.append(("selected path", o))
    for r in B.all_rings(sub):
        rows.append((f"{len(r)}-ring", r))
    if not rows:
        return QMessageBox.information(main, "HOMA", "No rings found.")
    lines = ["<table cellpadding=3><tr><th align=left>Ring</th><th align=left>Atoms</th><th>HOMA</th>"
             "<th>BLA (Å)</th></tr>"]
    for name, r in rows:
        h, bla = B.homa(sub, r)
        hs = "–" if h is None else f"{h:.3f}"
        bs = "–" if bla is None or (isinstance(bla, float) and math.isnan(bla)) else f"{bla:.3f}"
        atoms = " ".join(f"{sub.GetAtomWithIdx(a).GetSymbol()}{a + main.view.index_base}" for a in r)
        if len(atoms) > 60:
            atoms = atoms[:57] + "…"
        lines.append(f"<tr><td>{name}</td><td>{atoms}</td><td align=right>{hs}</td><td align=right>{bs}</td></tr>")
    lines.append("</table><p style='color:#555'>HOMA (Krygowski 1993): 1 = benzene-like, ≤ 0 = non-aromatic. "
                 "Select the atoms of a macrocyclic path (≥ 5, bonded in a cycle) to get its HOMA too.</p>")
    QMessageBox.information(main, "HOMA / bond-length alternation", "".join(lines))


# --------------------------------------------------------------------------- the dock
class BuilderPanel(QWidget):
    def __init__(self, main):
        super().__init__()
        self.main = main
        self.piece = main.st.value("builder/piece", "C")
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        sa = QScrollArea()
        sa.setWidgetResizable(True)
        inner = QWidget()
        sa.setWidget(inner)
        outer.addWidget(sa)
        v = QVBoxLayout(inner)
        v.setContentsMargins(6, 6, 6, 6)

        self.place = QPushButton("✚  Place on click  (B)")
        self.place.setCheckable(True)
        self.place.setToolTip("Click an H: replace it with the piece. Click an atom: change its element (element) "
                              "or attach the piece. Click a bond: single → double → triple. Click empty space: "
                              "a new piece. Drag still rotates.")
        self.place.setStyleSheet("QPushButton:checked { background: #2f6db5; color: white; font-weight: bold; }")
        self.place.toggled.connect(self._place_toggled)
        v.addWidget(self.place)

        g = QGroupBox("Element")
        gl = QGridLayout(g)
        gl.setSpacing(2)
        self.el_buttons = {}
        for k, sym in enumerate(B.QUICK_ELEMENTS):
            b = QToolButton()
            b.setText(sym)
            b.setFixedSize(36, 28)
            b.setCheckable(True)
            b.clicked.connect(lambda _=False, s=sym: self.set_piece(s))
            gl.addWidget(b, k // 6, k % 6)
            self.el_buttons[sym] = b
        more = QToolButton()
        more.setText("Periodic table…")
        more.clicked.connect(self.periodic)
        gl.addWidget(more, 2, 0, 1, 6)
        v.addWidget(g)

        g = QGroupBox("Group / ring")
        gl = QVBoxLayout(g)
        self.groups = QComboBox()
        self.groups.addItem("— functional group —", None)
        for name, _ in B.GROUPS:
            self.groups.addItem(name, name)
        self.rings = QComboBox()
        self.rings.addItem("— ring / molecule —", None)
        for name, _ in B.RINGS:
            self.rings.addItem(name, name)
        self.groups.activated.connect(lambda i: self.groups.itemData(i) and self.set_piece(self.groups.itemData(i)))
        self.rings.activated.connect(lambda i: self.rings.itemData(i) and self.set_piece(self.rings.itemData(i)))
        gl.addWidget(self.groups)
        gl.addWidget(self.rings)
        v.addWidget(g)
        self.cur = QLabel("")
        self.cur.setStyleSheet("font-weight:bold; color:#2f4f7a")
        v.addWidget(self.cur)

        g = QGroupBox("Selected atoms")
        gl = QGridLayout(g)
        gl.setSpacing(3)

        def b(text, fn, tip, r, c, span=1):
            w = QPushButton(text)
            w.setToolTip(tip)
            w.clicked.connect(fn)
            gl.addWidget(w, r, c, 1, span)
            return w
        b("Make element", self.make_element, "Turn the selected atoms into the chosen element", 0, 0)
        b("Attach piece", self.attach_sel, "Put the chosen element / group on the selected atom (replaces an H)", 0, 1)
        b("Delete", main.builder_delete, "Delete the selected atoms (Del)", 1, 0)
        b("Add hydrogens", main.builder_add_h, "Fill open valences with H (all atoms, or the selected)", 1, 1)
        row = QHBoxLayout()
        for text, order in (("—", 1), ("=", 2), ("≡", 3), ("arom.", 1.5), ("break", 0)):
            w = QToolButton()
            w.setText(text)
            w.setToolTip({1: "Single bond", 2: "Double bond", 3: "Triple bond", 1.5: "Aromatic bond",
                          0: "Break the bond"}[order] + " between the 2 selected atoms (H follow)")
            w.clicked.connect(lambda _=False, o=order: main.builder_bond(o))
            row.addWidget(w)
        rw = QWidget()
        rw.setLayout(row)
        row.setContentsMargins(0, 0, 0, 0)
        gl.addWidget(QLabel("Bond:"), 2, 0)
        gl.addWidget(rw, 2, 1)
        b("Bond / angle / dihedral…", main.builder_geometry,
          "2, 3 or 4 selected atoms: change the value live, choose which side moves (Ctrl+G)", 3, 0, 2)
        b("Atom list…", main.builder_atom_list, "Element, x, y, z and frozen for every atom – editable", 4, 0)
        b("Clean (minimize)", main.minimize, "Minimize with the method in the toolbar (Ctrl+M)", 4, 1)
        b("Freeze", lambda: main.set_frozen(main.view.sel, True),
          "Hold the selected atoms in Minimize and in Gaussian / ORCA optimizations", 5, 0)
        b("Unfreeze", lambda: main.set_frozen(main.view.sel or range(main.mol.GetNumAtoms() if main.mol else 0),
                                              False), "Release the selected (or all) atoms", 5, 1)
        b("Mirror image", main.builder_mirror, "Enantiomer: mirror through the screen plane", 6, 0)
        b("Invert through atom", main.builder_invert, "Point inversion through the selected atom (or the center)",
          6, 1)
        v.addWidget(g)

        g = QGroupBox("Aromaticity")
        gl = QGridLayout(g)
        w = QPushButton("NICS probes…")
        w.setToolTip("Ghost atoms at ring centers and above them (select ring atoms first, or all rings)")
        w.clicked.connect(main.builder_nics)
        gl.addWidget(w, 0, 0)
        w = QPushButton("Remove probes")
        w.clicked.connect(main.builder_remove_ghosts)
        gl.addWidget(w, 0, 1)
        w = QPushButton("HOMA / BLA")
        w.setToolTip("Harmonic oscillator model of aromaticity for every ring (and a selected macrocyclic path)")
        w.clicked.connect(lambda: main.need_mol() and homa_report(main))
        gl.addWidget(w, 1, 0, 1, 2)
        v.addWidget(g)

        self.cap = QCheckBox("Fill open valences with H")
        self.cap.setChecked(main.st.value("builder/cap", True, type=bool))
        self.cap.toggled.connect(lambda x: main.st.setValue("builder/cap", x))
        self.tidy = QCheckBox("Tidy new atoms (short force field)")
        self.tidy.setToolTip("After each change, relax only the new / changed atoms with MMFF94; the rest stays")
        self.tidy.setChecked(main.st.value("builder/tidy", True, type=bool))
        self.tidy.toggled.connect(lambda x: main.st.setValue("builder/tidy", x))
        v.addWidget(self.cap)
        v.addWidget(self.tidy)
        v.addStretch()
        self.set_piece(self.piece)

    def set_piece(self, piece):
        self.piece = piece
        self.main.st.setValue("builder/piece", piece)
        for s, bt in self.el_buttons.items():
            bt.setChecked(s == piece)
        if piece not in dict(B.GROUPS):
            self.groups.setCurrentIndex(0)
        if piece not in dict(B.RINGS):
            self.rings.setCurrentIndex(0)
        kind = "element" if B.is_element(piece) else "group" if piece in dict(B.GROUPS) else "ring / molecule"
        self.cur.setText(f"Piece: {piece}  ({kind})")
        self.main.view.build_piece = piece
        if not self.place.isChecked() and self.isVisible():
            self.place.setChecked(True)
        self.main.view.update()

    def periodic(self):
        d = PeriodicTable(self, self.piece)
        if d.exec() and d.symbol:
            self.set_piece(d.symbol)

    def _place_toggled(self, on):
        v = self.main.view
        if on and v.mode != "build":
            v.set_mode("build")
        elif not on and v.mode == "build":
            v.set_mode("rotate")

    def make_element(self):
        if not B.is_element(self.piece):
            return QMessageBox.information(self, "Builder", "Choose an element first (the buttons above).")
        self.main.builder_element(self.piece)

    def attach_sel(self):
        self.main.builder_attach(self.piece)


def cycle_order(mol, i, j):
    b = mol.GetBondBetweenAtoms(int(i), int(j))
    if b is None:
        return 1
    o = b.GetBondTypeAsDouble()
    return {1.0: 2, 1.5: 2, 2.0: 3, 3.0: 1}.get(o, 1)


def combine(mol, new):
    """Add a separate molecule (both with one conformer)."""
    m = Chem.CombineMols(mol, new)
    m = Chem.Mol(m)
    B._sanitize(m)
    return m, list(range(mol.GetNumAtoms(), m.GetNumAtoms()))


def model_point(view, pt):
    """Screen point → model coordinates at the depth of the view center."""
    W, H = view.width(), view.height()
    s = 0.52 * min(W, H) / view.extent * view.zoom
    cx, cy = W / 2 + view.pan.x(), H / 2 + view.pan.y()
    v = np.array([(pt.x() - cx) / s, -(pt.y() - cy) / s, 0.0])
    return view.center + view.R.T @ v
