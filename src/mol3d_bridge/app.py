#!/usr/bin/env python3
"""
Mol3D Bridge - a Chem3D-style companion for ChemDraw and ReShiki.

  Ctrl+V          paste a structure from ChemDraw / ReShiki -> 3D model (not minimized)
  Ctrl+M          minimize the current geometry again
  Ctrl+C          copy the current 3D view back as a 2D drawing (wedges from real depth)
  Ctrl+Shift+C    copy as a clean 2D drawing (stereo taken from the 3D model)
  Ctrl+D          copy for ChemDraw keeping 3D coordinates (rotatable in 3D, like Chem3D)
  Ctrl+Shift+D    copy for ReShiki keeping 3D coordinates (3D molfile -> ReShiki depth)
  Ctrl+E          ORCA input (preview, copy, save)

Rotate mode (R): left-drag rotate, Shift+drag spin, right/middle-drag (or Ctrl+drag) pan,
wheel zoom, click atoms to measure (2 = distance, 3 = angle, 4 = dihedral), Esc clears.

Edit-atoms mode (E) - adjust the starting geometry before minimizing:
  click atom / drag a box        select (Shift adds/toggles), double-click = whole molecule
  drag an atom                   move the selection in the screen plane (attached H follow)
  Alt+drag                       move toward / away from you (depth)
  Shift+drag a selected atom     rotate the selected group about its center
  arrow keys / PgUp PgDn         nudge 0.05 Å (Shift: 0.5 Å)
  right-drag                     rotate the view while editing
  Ctrl+Shift+S                   select substituent (atom that stays, then atom whose group moves)
  Ctrl+G                         set distance / angle / dihedral of 2-4 selected atoms
  Ctrl+M                         minimize from the edited geometry (optionally holding selection fixed)

Methods: MMFF94 / MMFF94s / UFF (built in) or GFN2-xTB / GFN-FF (needs the free xtb program;
Calculate ▸ xtb settings… downloads it). Optimizations are animated step by step with a live
energy curve (Settings ▸ animation length, default 5 s). Esc / Stop skips or stops.
"""
from __future__ import annotations

import math
import os
import random
import re
import sys
import threading
import time
import traceback

import numpy as np
from PySide6.QtCore import QPointF, QRectF, QSettings, QStandardPaths, Qt, QThread, QTimer, Signal
from PySide6.QtCore import QUrl
from PySide6.QtGui import (QTextCursor, QDesktopServices, QAction, QActionGroup, QBrush, QColor, QFont, QKeySequence,
                           QImage, QLinearGradient, QPainter, QPen, QPolygonF, QRadialGradient, QIcon, QPixmap)
from PySide6.QtWidgets import (QApplication, QComboBox, QMenu, QToolButton, QDialog, QDialogButtonBox,
                               QFileDialog, QFormLayout, QHBoxLayout, QInputDialog, QLabel,
                               QLineEdit, QMainWindow, QMessageBox, QPlainTextEdit,
                               QPushButton, QSpinBox, QToolBar, QVBoxLayout, QWidget,
                               QCheckBox, QDoubleSpinBox)
from rdkit import Chem

from . import APP_ID, APP_NAME, __version__
from . import clipboard as clip
from . import core

APP = APP_NAME
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "resources")


def app_base_dir():
    """Folder of the installed program (PyInstaller bundle) or of the package."""
    if getattr(sys, "frozen", False):
        return getattr(sys, "_MEIPASS", os.path.dirname(sys.executable))
    return os.path.dirname(os.path.abspath(__file__))


def set_fog(on):
    """Depth fog on/off for every 3D view (main window, cluster window, pictures) – remembered."""
    on = bool(on)
    MolView.fog_default = on
    app = QApplication.instance()
    for w in app.allWidgets() if app else []:
        if isinstance(w, MolView):
            w.depth_cue = on
            w.update()
        if hasattr(w, "a_fog") and w.a_fog.isChecked() != on:
            w.a_fog.blockSignals(True)
            w.a_fog.setChecked(on)
            w.a_fog.blockSignals(False)
        if hasattr(w, "st") and hasattr(w, "a_fog"):
            w.st.setValue("depth_cue", on)


def user_data_dir():
    d = QStandardPaths.writableLocation(QStandardPaths.AppDataLocation) or os.path.expanduser("~/.mol3d_bridge")
    os.makedirs(d, exist_ok=True)
    return d

CPK = {
    "*": (178, 120, 255),
    "H": (238, 238, 238), "C": (125, 125, 125), "N": (48, 80, 248), "O": (240, 20, 20),
    "F": (144, 224, 80), "Cl": (31, 200, 31), "Br": (166, 41, 41), "I": (148, 0, 148),
    "S": (230, 200, 40), "P": (255, 128, 0), "B": (255, 170, 170), "Si": (220, 180, 140),
    "Li": (204, 128, 255), "Na": (171, 92, 242), "K": (143, 64, 212), "Mg": (138, 220, 0),
    "Ca": (61, 255, 0), "Fe": (224, 102, 51), "Co": (240, 144, 160), "Ni": (80, 208, 80),
    "Cu": (200, 128, 51), "Zn": (125, 128, 176), "Ru": (36, 143, 143), "Rh": (10, 125, 140),
    "Pd": (0, 105, 133), "Ag": (192, 192, 192), "Ir": (23, 84, 135), "Pt": (208, 208, 224),
    "Au": (255, 209, 35), "Sn": (102, 128, 128), "Se": (255, 161, 0), "Ti": (191, 194, 199),
    "Mn": (156, 122, 199), "Cr": (138, 153, 199), "Al": (191, 166, 166),
}
PT = Chem.GetPeriodicTable()


def color_of(sym):
    return QColor(*CPK.get(sym, (255, 20, 147)))


def rot(axis, ang):
    c, s = math.cos(ang), math.sin(ang)
    if axis == "x":
        return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    if axis == "y":
        return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


# ======================================================================================
# 3D viewer (pure QPainter: no OpenGL needed, works everywhere incl. remote desktop)
# ======================================================================================
class MolView(QWidget):
    fog_default = True
    selectionChanged = Signal(str)
    editStarted = Signal()          # before atoms are moved (for undo)
    editFinished = Signal(list)     # atoms that were moved
    modeChanged = Signal(str)
    buildClicked = Signal(object)   # build mode: {"atom": i | None, "bond": (i, j) | None, "pos": QPointF}
    deletePressed = Signal()

    STYLES = ("Ball & Stick", "Sticks", "Wireframe", "Space filling")

    def __init__(self):
        super().__init__()
        self.setMinimumSize(500, 400)
        self.setFocusPolicy(Qt.StrongFocus)
        self.mol = None
        self.disp = None
        self.build_piece = "C"
        self.pick_style = "mixed"        # pick mode: "mixed" (click marks, drag turns), "rotate", "select"
        self.conf_id = 0
        self.R = np.eye(3)
        self.zoom = 1.0
        self.pan = QPointF(0, 0)
        self.style = "Ball & Stick"
        self.show_h = True
        self.labels = "hetero"  # none | hetero | all | index
        self.dark = False
        self.sel = []
        self._press = None
        self._last = None
        self._moved = False
        self._screen = None
        self.mode = "rotate"          # rotate | edit
        self.move_h = True            # attached H follow moved heavy atoms
        self.center = np.zeros(3)
        self.extent = 5.0
        self.hover = None
        self._drag = None             # None | rotate | pan | move | depth | turn | box
        self._box = None
        self._moving = []
        self.locked = False           # True while an optimization is animating (view-only)
        self.empty_text = None        # message shown while there is no molecule
        self.extra_bonds = []         # (i, j) drawn dashed, e.g. bonds that form/break at a TS
        self.hidden_bonds, self.added_bonds = set(), set()   # display-only bond edits (see hide_bonds)
        self.highlight = None         # QColor: frame drawn around the view (e.g. the active panel)
        self.bond_colors = None       # {(i, j): QColor} – e.g. StrainViz strain; atoms then drawn neutral
        self.trace = None             # energy curve of the running / last optimization
        self.index_base = MolView.numbering()   # 0 = ORCA (0, 1, 2 …), 1 = Gaussian / GaussView (1, 2, 3 …)
        self.atom_colors = {}         # {atom: QColor} overrides, e.g. fragment coverage / capping H
        self.outline = False          # black outlines (CYLview-like)
        self.depth_cue = MolView.fog_default   # far atoms fade into the background (View ▸ Depth fog)
        self.legend = None            # (lo, hi, title) color bar for pictures of strain views
        self.surfaces = []            # isosurfaces: dicts tris (T,3,3) Å, normals (T,3), color, alpha
        self.anim_fast = False        # draw quickly (animations)
        from . import look as _look
        self.look = _look.initial()   # appearance (View… window): colors, sizes, shine, opacity, background
        self.look_version = 0
        self.style = self.look["style"]
        self.outline = bool(self.look["outline"])
        self.look_title = ""
        self._look_btn = QToolButton(self)
        self._look_btn.setText("🎨 View")
        self._look_btn.setToolTip("Appearance of this view: element colors, bonds, sizes, shine, opacity, "
                                  "background; save and load templates")
        self._look_btn.setAutoRaise(True)
        self._look_btn.setCursor(Qt.ArrowCursor)
        self._look_btn.setStyleSheet("QToolButton { background: rgba(255,255,255,170); border: 1px solid #bbb; "
                                     "border-radius: 4px; padding: 1px 5px; font-size: 11px; }")
        self._look_btn.clicked.connect(lambda: self.open_look(self.look_title))
        self._lab_btn = QToolButton(self)                 # atom labels / numbers right on the view
        self._lab_btn.setText("# Labels")
        self._lab_btn.setToolTip("Labels and atom numbers – ORCA numbering (first atom 0) or Gaussian (first atom 1)")
        self._lab_btn.setAutoRaise(True)
        self._lab_btn.setCursor(Qt.ArrowCursor)
        self._lab_btn.setStyleSheet("QToolButton { background: rgba(255,255,255,170); border: 1px solid #bbb; "
                                    "border-radius: 4px; padding: 1px 16px 1px 5px; font-size: 11px; }")
        self._lab_btn.setPopupMode(QToolButton.InstantPopup)
        self._lab_menu = QMenu(self._lab_btn)
        self._lab_menu.aboutToShow.connect(lambda: self.fill_label_menu(self._lab_menu))
        self._lab_btn.setMenu(self._lab_menu)
        self.setMouseTracking(True)

    def resizeEvent(self, e):
        self._place_buttons()
        super().resizeEvent(e)

    def _place_buttons(self):
        b = self._look_btn
        b.adjustSize()
        b.move(self.width() - b.width() - 6, 6)
        lb = self._lab_btn
        if self.labels in ("index", "symindex"):
            lb.setText("# ORCA (from 0)" if self.index_base == 0 else "# Gaussian (from 1)")
        else:
            lb.setText("# Labels")
        lb.adjustSize()
        lb.setMinimumWidth(lb.fontMetrics().horizontalAdvance(lb.text()) + 48)
        lb.resize(lb.minimumWidth(), b.height())
        lb.move(b.x() - lb.width() - 4, 6)

    def show_look_button(self, on=True):
        self._look_btn.setVisible(on)
        self._lab_btn.setVisible(on)

    lookChanged = Signal()

    def elem_color(self, sym):
        c = self.look["colors"].get(sym)
        return QColor(c) if c else color_of(sym)

    def bond_color(self, a, sym):
        """Color of the half of a bond next to atom a."""
        if self.look["bond_mode"] == "single":
            return QColor(self.look["bond_color"])
        return self.atom_colors.get(a) or self.elem_color(sym)

    def set_orders(self, on):
        """Bond orders drawn (double / triple) or every bond one stick."""
        from . import look as _look
        lk = _look.current(self)
        lk["orders"] = bool(on)
        _look.apply(self, lk)

    def open_look(self, title=""):
        from . import look as _look
        return _look.open_dialog(self, title)

    # ---------------------------------------------------------------- model
    moleculeChanged = Signal()

    def set_molecule(self, mol, conf_id=0, keep_view=False):
        if mol is not self.mol:
            self.surfaces = []
        self.bond_colors = None
        self.legend = None
        self.mol = mol
        self.conf_id = conf_id
        n = mol.GetNumAtoms() if mol is not None else 0
        self.sel = [i for i in self.sel if i < n] if keep_view else []
        self.hover = None
        same = keep_view and mol is not None and getattr(self, "_edits_n", -1) == n
        if not same:                                # display-only bond edits belong to one molecule
            self.hidden_bonds, self.added_bonds = set(), set()
        self._edits_n = n
        self._rebuild_disp()
        if not keep_view:
            self.R = core.best_view_rotation(mol, conf_id) if mol is not None else np.eye(3)
            self.zoom, self.pan = 1.0, QPointF(0, 0)
            self.recenter()
        self.selectionChanged.emit(self.measurement())
        self.moleculeChanged.emit()
        self.update()

    # ---------------------------------------------------------------- display-only bonds
    def _rebuild_disp(self):
        """The molecule as drawn: kekulized, minus hidden bonds, plus extra (display) bonds."""
        self.disp = None
        self.disp_version = getattr(self, "disp_version", 0) + 1
        if self.mol is None:
            return
        d = Chem.RWMol(self.mol)
        try:
            Chem.Kekulize(d, clearAromaticFlags=True)
        except Exception:
            pass
        n = d.GetNumAtoms()
        for i, j in sorted(self.hidden_bonds):
            if i < n and j < n and d.GetBondBetweenAtoms(i, j) is not None:
                d.RemoveBond(i, j)
        for i, j in sorted(self.added_bonds):
            if i < n and j < n and d.GetBondBetweenAtoms(i, j) is None:
                d.AddBond(i, j, Chem.BondType.SINGLE)
        self.disp = d.GetMol() if hasattr(d, "GetMol") else d

    def drawn_bond(self, i, j):
        return self.disp is not None and self.disp.GetBondBetweenAtoms(int(i), int(j)) is not None

    def hide_bonds(self, atoms):
        """Hide the drawn bonds among `atoms` (2 atoms: that bond). Returns how many."""
        atoms = list(atoms)
        k = 0
        for x in range(len(atoms)):
            for y in range(x + 1, len(atoms)):
                b = (min(atoms[x], atoms[y]), max(atoms[x], atoms[y]))
                if self.drawn_bond(*b):
                    if b in self.added_bonds:
                        self.added_bonds.discard(b)
                    else:
                        self.hidden_bonds.add(b)
                    k += 1
        self._rebuild_disp()
        self.update()
        return k

    def add_bond(self, i, j):
        b = (min(i, j), max(i, j))
        if i == j or self.drawn_bond(*b):
            return False
        if b in self.hidden_bonds:
            self.hidden_bonds.discard(b)
        else:
            self.added_bonds.add(b)
        self._rebuild_disp()
        self.update()
        return True

    def reset_bonds(self):
        self.hidden_bonds, self.added_bonds = set(), set()
        self._rebuild_disp()
        self.update()

    def pick_bond(self, pt, tol=5.0):
        """The drawn bond under the mouse (segment between the two atom centers on screen)."""
        if self._screen is None or self.disp is None:
            return None
        sx, sy, z, s = self._screen
        best, bz = None, -1e9
        px, py = pt.x(), pt.y()
        tol = max(tol, 0.12 * s)
        for b in self.disp.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if not (self.visible(i) and self.visible(j)):
                continue
            ax, ay, bx, by = sx[i], sy[i], sx[j], sy[j]
            dx, dy = bx - ax, by - ay
            L2 = dx * dx + dy * dy
            if L2 < 1:
                continue
            t = ((px - ax) * dx + (py - ay) * dy) / L2
            if not 0.0 <= t <= 1.0:
                continue
            d2 = (ax + t * dx - px) ** 2 + (ay + t * dy - py) ** 2
            zz = z[i] + t * (z[j] - z[i])
            if d2 <= tol * tol and zz > bz:
                best, bz = (min(i, j), max(i, j)), zz
        return best

    def recenter(self):
        """Fix the rotation center / scale (kept constant while atoms are being moved)."""
        if self.mol is None:
            return
        pos = self.positions()
        heavy = [a.GetIdx() for a in self.mol.GetAtoms() if a.GetAtomicNum() > 1] or list(range(len(pos)))
        self.center = pos[heavy].mean(axis=0)
        self.extent = max(1.5, float(np.max(np.linalg.norm(pos - self.center, axis=1))) + 1.0)

    def set_mode(self, mode):
        self.mode = mode
        self._drag = None
        self.setCursor(Qt.ArrowCursor)
        self.modeChanged.emit(mode)
        self.update()

    def positions(self):
        return self.mol.GetConformer(self.conf_id).GetPositions()

    def visible(self, i):
        return self.show_h or self.mol.GetAtomWithIdx(i).GetAtomicNum() != 1 or i in self.sel

    def atom_radius(self, sym):
        if sym == "*":                    # ghost atom / NICS probe
            return 0.18
        k = float(self.look.get("atom_scale", 1.0))
        if self.style == "Space filling":
            return PT.GetRvdw(sym) * k
        if self.style == "Ball & Stick":
            return 0.22 * PT.GetRvdw(sym) * k
        if self.style == "Sticks":
            return 0.14 * float(self.look.get("bond_scale", 1.0))
        return 0.0

    # ---------------------------------------------------------------- paint
    def paintEvent(self, _):
        if getattr(self, "_lab_state", None) != (self.labels, self.index_base):   # set elsewhere (TS window …)
            self._lab_state = (self.labels, self.index_base)
            self._place_buttons()
        p = QPainter(self)
        self._paint(p, self.width(), self.height(), None)

    def _paint(self, p, W, H, ex):
        """Draw the view. ex = None on screen, or export options (picture without the on-screen extras):
        {"bg": QColor | None (transparent), "fog": bool, "outline": bool, "labels": bool}"""
        p.setRenderHint(QPainter.Antialiasing)
        p.setRenderHint(QPainter.SmoothPixmapTransform)
        bg = QColor(28, 30, 36) if self.dark else QColor(246, 247, 249)
        if self.look.get("background"):
            bg = QColor(self.look["background"])
        fg = QColor(230, 230, 230) if bg.lightness() < 128 else QColor(40, 40, 46)
        lk = self.look
        hi = max(100, int(100 + 55 * float(lk["spec"])))             # highlight brightness (shine)
        spec_a = min(0.95, 0.75 * float(lk["spec"]))                   # white specular spot
        spot = max(0.18, min(0.9, 0.55 * (60.0 / max(5.0, float(lk["shin"]))) ** 0.4))
        hpos = max(0.08, min(0.6, 0.35 * (60.0 / max(5.0, float(lk["shin"]))) ** 0.35))   # highlight size
        dk = max(105, int(100 + 420 * (0.62 - float(lk["amb"]))))      # shadow depth
        a_alpha, b_alpha = float(lk["atom_alpha"]), float(lk["bond_alpha"])
        if ex is not None:
            bg = ex["bg"] if ex.get("bg") is not None else QColor(255, 255, 255)
        else:
            p.fillRect(QRectF(0, 0, W, H), bg)
        fog = self.depth_cue if ex is None else ex.get("fog", False)
        outline = self.outline if ex is None else ex.get("outline", self.outline)
        if self.mol is None:
            if ex is not None:
                return
            p.setPen(fg)
            f = QFont(); f.setPointSize(12); p.setFont(f)
            if self.mode == "build":
                p.drawText(QRectF(0, 0, W, H), Qt.AlignCenter,
                           f"Builder: click anywhere to place {self.build_piece}.\n\n"
                           "Then click its H atoms to grow the molecule.")
                self._paint_highlight(p)
                return
            p.drawText(QRectF(0, 0, W, H), Qt.AlignCenter, self.empty_text or
                       "Copy a structure in ChemDraw or ReShiki,\nthen press Ctrl+V here.\n\n"
                       "You can also drop a .cdx / .cdxml / .mol / .sdf / .xyz file,\n"
                       "or type a SMILES in the toolbar.")
            self._paint_highlight(p)
            return

        pos = self.positions()
        v = (pos - self.center) @ self.R.T
        s = 0.52 * min(W, H) / self.extent * self.zoom
        cx, cy = W / 2 + self.pan.x(), H / 2 + self.pan.y()
        sx = cx + v[:, 0] * s
        sy = cy - v[:, 1] * s
        if ex is None:
            self._screen = (sx, sy, v[:, 2], s)
        zmin, zmax = float(v[:, 2].min()), float(v[:, 2].max())
        zr = max(zmax - zmin, 1e-3)

        def shade(col, z):
            if not fog:
                return col
            f = 0.55 * min(1.0, max(0.0, 1 - (z - zmin) / zr))  # far = fade towards background
            return QColor(int(col.red() + (bg.red() - col.red()) * f),
                          int(col.green() + (bg.green() - col.green()) * f),
                          int(col.blue() + (bg.blue() - col.blue()) * f))

        syms = [a.GetSymbol() for a in self.mol.GetAtoms()]
        syms_all = syms
        items = []
        gpu_done = self._paint_gpu(p, W, H, ex, bg, fog, outline)
        if gpu_done:
            pass
        elif self.style != "Space filling":
            for b in self.disp.GetBonds():
                i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                if not (self.visible(i) and self.visible(j)):
                    continue
                order = {Chem.BondType.DOUBLE: 2, Chem.BondType.TRIPLE: 3}.get(b.GetBondType(), 1)
                mx, my, mz = (sx[i] + sx[j]) / 2, (sy[i] + sy[j]) / 2, (v[i, 2] + v[j, 2]) / 2
                for a, o in ((i, j), (j, i)):
                    x0, y0 = sx[a], sy[a]
                    if self.style == "Ball & Stick":          # start where the bond leaves the sphere
                        d3 = v[o] - v[a]
                        L = float(np.linalg.norm(d3)) or 1.0
                        rdraw = self.atom_radius(syms_all[a])
                        if self.bond_colors is not None:       # strain view draws small atoms
                            rdraw = min(rdraw, 0.16)
                        ra = min(0.85 * rdraw, 0.45 * L)
                        x0, y0 = sx[a] + d3[0] / L * ra * s, sy[a] - d3[1] / L * ra * s
                    items.append(((v[a, 2] + mz) / 2 - 0.01, 0, (a, o, mx, my, order, x0, y0)))
        for a in range(len(syms)):
            if self.visible(a) and not gpu_done:
                items.append((v[a, 2], 1, a))
        surf = [] if gpu_done else self._surface_items(s, cx, cy, items)
        items.sort(key=lambda t: (t[0], t[1]))

        stick = (0.13 if self.style == "Ball & Stick" else 0.14) * s * float(lk["bond_scale"])
        for z, typ, data in items:
            if typ == 2:                           # isosurface triangle
                k, t = data
                poly, rgb, alpha, edge = surf[k]
                c = shade(QColor(*rgb[t]), z)
                c.setAlphaF(alpha)
                p.setBrush(c)
                if edge:                           # opaque: hairline in the same color hides seams
                    pen = QPen(c, 1.0)
                    pen.setCosmetic(True)
                    p.setPen(pen)
                else:
                    p.setPen(Qt.NoPen)
                p.drawPolygon(poly[t])
                continue
            if typ == 0:
                a, o, mx, my, order, bx0, by0 = data
                if self.bond_colors is not None:
                    bc = self.bond_colors.get((min(a, o), max(a, o)))
                    col = shade(bc if bc is not None else QColor(150, 150, 155), z)
                    order = 1                      # one tube per bond, like VMD's StrainViz view
                else:
                    col = shade(self.bond_color(a, syms[a]), z)
                col.setAlphaF(b_alpha)
                x0, y0 = (sx[a], sy[a]) if self.style == "Wireframe" else (bx0, by0)
                if self.style == "Wireframe":
                    p.setPen(QPen(col, max(1.5, 0.06 * s), Qt.SolidLine, Qt.RoundCap))
                    p.drawLine(QPointF(x0, y0), QPointF(mx, my))
                    continue
                dx, dy = mx - x0, my - y0
                ln = math.hypot(dx, dy) or 1.0
                px, py = -dy / ln, dx / ln
                if px + py > 0:                    # light from the upper left on both bond halves
                    px, py = -px, -py
                if not self.look.get("orders", True) or (ex is not None and not ex.get("orders", True)):
                    order = 1
                if order == 1:
                    offs, w = [0.0], stick * 2
                else:
                    gap = 0.11 * s
                    offs = [-gap / 2, gap / 2] if order == 2 else [-gap, 0, gap]
                    w = stick * (1.0 if order == 2 else 0.8)
                for off in offs:
                    a0 = QPointF(x0 + px * off, y0 + py * off)
                    a1 = QPointF(mx + px * off, my + py * off)
                    if outline:                    # CYLview-like black edge
                        p.setPen(QPen(QColor(15, 15, 15), w + 0.05 * s, Qt.SolidLine, Qt.FlatCap))
                        p.drawLine(a0, a1)
                    # shaded cylinder: gradient across the bond, same on both halves (no seam)
                    hw = w / 2
                    e0 = QPointF(px * hw, py * hw)
                    g = QLinearGradient(a0 + e0, a0 - e0)
                    g.setColorAt(0.0, col.darker(135))
                    g.setColorAt(0.28, col.lighter(max(100, int(100 + 0.8 * (hi - 100)))))
                    g.setColorAt(0.55, col)
                    g.setColorAt(1.0, col.darker(dk))
                    p.setPen(Qt.NoPen)
                    p.setBrush(QBrush(g))
                    ov = QPointF(dx / ln, dy / ln) * (0.02 * s)     # overlap the other half: no seam
                    p.drawPolygon(QPolygonF([a0 + e0, a1 + ov + e0, a1 + ov - e0, a0 - e0]))
            else:
                a = data
                r = self.atom_radius(syms[a]) * s
                if self.style == "Wireframe":
                    if self.mol.GetAtomWithIdx(a).GetDegree() == 0:
                        r = 0.15 * s
                    else:
                        continue
                if self.style == "Sticks":
                    r = stick
                if self.bond_colors is not None:           # strain view: small neutral atoms
                    r = min(r, 0.16 * s)
                    col = shade(QColor(245, 245, 245) if syms[a] == "H" else QColor(185, 188, 195), z)
                else:
                    col = shade(self.atom_colors.get(a) or self.elem_color(syms[a]), z)
                col.setAlphaF(a_alpha)
                g = QRadialGradient(QPointF(sx[a] - 0.35 * r, sy[a] - 0.35 * r), 1.35 * r)
                g.setColorAt(0.0, col.lighter(hi))
                g.setColorAt(hpos, col)
                g.setColorAt(1.0, col.darker(dk))
                p.setBrush(QBrush(g))
                if outline:
                    p.setPen(QPen(QColor(15, 15, 15), 0.035 * s))
                else:
                    p.setPen(QPen(col.darker(250), 0.6) if self.style != "Sticks" else Qt.NoPen)
                p.drawEllipse(QPointF(sx[a], sy[a]), r, r)
                if spec_a > 0.01 and r > 2.5:        # specular spot: strength = shine, size = broad/sharp
                    hc = QPointF(sx[a] - 0.38 * r, sy[a] - 0.40 * r)
                    hg = QRadialGradient(hc, spot * r)
                    hg.setColorAt(0.0, QColor(255, 255, 255, int(255 * spec_a * a_alpha)))
                    hg.setColorAt(1.0, QColor(255, 255, 255, 0))
                    p.setPen(Qt.NoPen)
                    p.setBrush(QBrush(hg))
                    p.drawEllipse(hc, spot * r, spot * r)

        if not gpu_done:
            self._paint_translucent(p, s, cx, cy, shade)

        # bonds being formed / broken (dashed)
        if self.extra_bonds:
            p.setPen(QPen(QColor(230, 130, 0, 220), max(1.5, 0.05 * s), Qt.DashLine, Qt.RoundCap))
            for i, j in self.extra_bonds:
                if i < len(syms) and j < len(syms) and self.visible(i) and self.visible(j):
                    p.drawLine(QPointF(sx[i], sy[i]), QPointF(sx[j], sy[j]))

        # labels on top
        if self.labels != "none" and (ex is None or ex.get("labels", True)):
            f = QFont(); f.setPointSizeF(max(7.5, min(13.0, 0.28 * s)) * float(lk["label_scale"])); f.setBold(True)
            p.setFont(f)
            for a, sym in enumerate(syms):
                if not self.visible(a):
                    continue
                atom = self.mol.GetAtomWithIdx(a)
                if self.labels == "index":
                    txt = str(a + self.index_base)
                elif self.labels == "symindex":
                    txt = ("Bq" if sym == "*" else sym) + str(a + self.index_base)
                elif sym == "*":
                    continue                        # NICS probes: the purple dot is enough
                elif self.labels == "all" or sym not in ("C", "H"):
                    txt = sym
                    ch = atom.GetFormalCharge()
                    if ch:
                        txt += (str(abs(ch)) if abs(ch) > 1 else "") + ("+" if ch > 0 else "−")
                else:
                    continue
                rect = QRectF(sx[a] - 30, sy[a] - 12, 60, 24)
                p.setPen(QColor(0, 0, 0, 160) if not self.dark else QColor(0, 0, 0, 200))
                p.drawText(rect.translated(1, 1), Qt.AlignCenter, txt)
                p.setPen(QColor(255, 255, 255))
                p.drawText(rect, Qt.AlignCenter, txt)

        if ex is not None:                         # a picture: no on-screen extras
            return
        # frozen atoms: a blue dashed ring
        fz = [a.GetIdx() for a in self.mol.GetAtoms() if a.HasProp("frozen") and a.GetIntProp("frozen")]
        if fz:
            p.setBrush(Qt.NoBrush)
            p.setPen(QPen(QColor(40, 110, 230), 1.8, Qt.DashLine))
            for a in fz:
                if a < len(syms) and self.visible(a):
                    r = max(self.atom_radius(syms[a]) * s, 0.2 * s) + 6
                    p.drawEllipse(QPointF(sx[a], sy[a]), r, r)
        # hover
        if self.hover is not None and self.hover < len(syms) and self.visible(self.hover):
            a = self.hover
            r = max(self.atom_radius(syms[a]) * s, 0.2 * s) + 3
            p.setBrush(Qt.NoBrush)
            p.setPen(QPen(QColor(0, 160, 255, 200), 2))
            p.drawEllipse(QPointF(sx[a], sy[a]), r, r)

        # selection + measurement
        if self.sel:
            p.setBrush(QColor(255, 190, 0, 70))
            numbered = len(self.sel) <= 4
            for k, a in enumerate(self.sel):
                r = max(self.atom_radius(syms[a]) * s, 0.2 * s) + 4
                p.setPen(QPen(QColor(255, 170, 0), 2.2))
                p.drawEllipse(QPointF(sx[a], sy[a]), r, r)
                if numbered:
                    p.setPen(QColor(255, 140, 0))
                    p.drawText(QPointF(sx[a] + r, sy[a] - r), str(k + 1))
            if numbered:
                p.setPen(QPen(QColor(255, 150, 0), 1.5, Qt.DashLine))
                for a, b in zip(self.sel, self.sel[1:]):
                    p.drawLine(QPointF(sx[a], sy[a]), QPointF(sx[b], sy[b]))
            m = self.measurement()
            f = QFont(); f.setPointSize(11); f.setBold(True); p.setFont(f)
            p.setPen(fg)
            p.drawText(QRectF(12, 10, W - 24, 24), Qt.AlignLeft,
                       m or f"{len(self.sel)} atoms selected")

        if self._box is not None:
            p.setPen(QPen(QColor(0, 140, 255), 1, Qt.DashLine))
            p.setBrush(QColor(0, 140, 255, 35))
            p.drawRect(self._box.normalized())

        if self.trace and self.trace.get("energies"):
            self._paint_trace(p, fg, bg)

        # mode badge + hint
        f = QFont(); f.setPointSize(8); p.setFont(f)
        if self.mode == "build":
            badge = QRectF(W - 168, 10, 156, 22)
            p.setPen(Qt.NoPen); p.setBrush(QColor(47, 109, 181))
            p.drawRoundedRect(badge, 6, 6)
            p.setPen(QColor(255, 255, 255))
            fb = QFont(); fb.setPointSize(9); fb.setBold(True); p.setFont(fb)
            p.drawText(badge, Qt.AlignCenter, f"BUILD: {self.build_piece}  (B)")
            p.setFont(f)
            hint = ("click H: replace   click atom: element / attach   click bond: order   "
                    "click empty: new piece   drag: rotate   Del: delete selected")
        elif self.mode == "edit":
            badge = QRectF(W - 128, 10, 116, 22)
            p.setPen(Qt.NoPen); p.setBrush(QColor(255, 150, 0))
            p.drawRoundedRect(badge, 6, 6)
            p.setPen(QColor(255, 255, 255))
            fb = QFont(); fb.setPointSize(9); fb.setBold(True); p.setFont(fb)
            p.drawText(badge, Qt.AlignCenter, "EDIT ATOMS (E)")
            p.setFont(f)
            hint = ("click/box: select (Shift adds)   drag atom: move   Alt-drag: depth   "
                    "Shift-drag: rotate selection   right-drag: rotate view   dbl-click: molecule")
        else:
            hint = (f"{self.style}  ·  drag: rotate   Shift-drag: spin   right-drag: pan   wheel: zoom   "
                    "click atoms: measure   E: edit atoms")
        p.setPen(QColor(150, 150, 150))
        p.drawText(QRectF(10, H - 22, W - 20, 18), Qt.AlignLeft, hint)
        self._paint_highlight(p)

    use_gpu = True                    # class default; the main window's setting switches it

    def _paint_gpu(self, p, W, H, ex, bg, fog, outline):
        """Atoms, bonds and surfaces with the OpenGL renderer; False if it is off or unavailable."""
        if not MolView.use_gpu or (ex is not None and ex.get("vector")):
            return False
        if min(float(self.look["atom_alpha"]), float(self.look["bond_alpha"])) < 0.999:
            return False                  # see-through atoms/bonds: drawn back to front by QPainter
        from . import gpu
        ren = gpu.Renderer.get()
        if ren is None:
            return False
        bgt = (bg.redF(), bg.greenF(), bg.blueF())
        try:
            if ex is None:
                dpr = self.devicePixelRatioF()
                fast = self._drag in ("rotate", "pan", "turn") or self.anim_fast
                img = ren.render(self, W, H, int(W * dpr), int(H * dpr), bg=bgt, fog=fog, outline=outline,
                                 quality="draft" if fast else "normal")
                if img is None:
                    return False
                img.setDevicePixelRatio(dpr)
                p.drawImage(QRectF(0, 0, W, H), img)
            else:
                box = ex.get("box") or QRectF(0, 0, W, H)
                t = p.transform()
                k = max(1e-6, math.hypot(t.m11(), t.m12()))
                ow, oh = box.width() * k, box.height() * k
                ss = 2 if ow * oh < 5e6 else 1            # supersampling for small pictures
                ss = min(ss, ren.max_size / max(ow, oh, 1))
                img = ren.render(self, W, H, int(ow * ss), int(oh * ss),
                                 sub=(box.x(), box.y(), box.width(), box.height()), bg=bgt, fog=fog,
                                 outline=outline, quality="high", transparent_bg=ex.get("bg") is None)
                if img is None:
                    return False
                p.save()
                p.setRenderHint(QPainter.SmoothPixmapTransform)
                p.drawImage(box, img)
                p.restore()
        except Exception as ex_:  # noqa: BLE001
            print("GPU drawing failed, using the classic drawing:", ex_)
            MolView.use_gpu = False
            return False
        return True

    def _surface_tris(self, sf):
        """Full mesh, or the lighter one while the view is being dragged."""
        if self._drag in ("rotate", "pan", "turn") and sf.get("lo") is not None:
            return sf["lo"]
        return sf["tris"], sf["normals"]

    def _shade_surface(self, sf, s, cx, cy):
        T, N = self._surface_tris(sf)
        if not len(T):
            return None
        L = np.array([-0.35, 0.45, 0.82])
        L /= np.linalg.norm(L)
        H = L + np.array([0, 0, 1.0])
        H /= np.linalg.norm(H)
        v = (T - self.center) @ self.R.T                          # (T, 3, 3)
        n = N @ self.R.T                                          # (T, 3, 3) vertex normals
        ndl = np.abs(n @ L).mean(axis=1)                          # two-sided, averaged over the corners
        spec = (np.abs(n @ H) ** 18).mean(axis=1)
        vc = sf.get("vcolors")
        if vc is not None and len(vc) == len(T):
            base = np.asarray(vc, float).mean(axis=1)              # per triangle (NCI: sign(λ2)ρ colors)
            col = base * (0.30 + 0.70 * ndl)[:, None] + 255 * 0.22 * spec[:, None]
        else:
            base = np.array(sf["color"], float)
            col = base[None, :] * (0.30 + 0.70 * ndl)[:, None] + 255 * 0.22 * spec[:, None]
        rgb = np.clip(col, 0, 255).astype(int)
        xs = cx + v[:, :, 0] * s
        ys = cy - v[:, :, 1] * s
        polys = [QPolygonF([QPointF(xs[t, 0], ys[t, 0]), QPointF(xs[t, 1], ys[t, 1]),
                            QPointF(xs[t, 2], ys[t, 2])]) for t in range(len(T))]
        return polys, [tuple(c) for c in rgb], v[:, :, 2].mean(axis=1)

    def _surface_items(self, s, cx, cy, items):
        """Opaque isosurfaces join the depth-sorted items; translucent ones are drawn as a layer later."""
        out = []
        for k, sf in enumerate(self.surfaces):
            if sf.get("alpha", 1.0) < 0.999:
                out.append(None)
                continue
            r = self._shade_surface(sf, s, cx, cy)
            if r is None:
                out.append(None)
                continue
            polys, rgb, zc = r
            items.extend((float(zc[t]), 2, (k, t)) for t in range(len(polys)))
            out.append((polys, rgb, 1.0, True))
        return out

    def _paint_translucent(self, p, s, cx, cy, shade):
        """Translucent surfaces: drawn opaque into a layer, then laid over the scene – no seams."""
        trans = [sf for sf in self.surfaces if sf.get("alpha", 1.0) < 0.999]
        if not trans:
            return
        dev = p.device()
        dw, dh = dev.width(), dev.height()
        if dw <= 0 or dh <= 0:
            return
        dpr = dev.devicePixelRatioF() if hasattr(dev, "devicePixelRatioF") else 1.0
        layer = QImage(int(dw * dpr), int(dh * dpr), QImage.Format_ARGB32_Premultiplied)
        layer.setDevicePixelRatio(dpr)
        layer.fill(Qt.transparent)
        for sf in trans:
            r = self._shade_surface(sf, s, cx, cy)
            if r is None:
                continue
            polys, rgb, zc = r
            q = QPainter(layer)
            q.setRenderHint(QPainter.Antialiasing)
            q.setTransform(p.transform())
            q.setCompositionMode(QPainter.CompositionMode_Source)
            for t in np.argsort(zc):
                c = shade(QColor(*rgb[t]), float(zc[t]))
                pen = QPen(c, 1.0)
                pen.setCosmetic(True)
                q.setPen(pen)
                q.setBrush(c)
                q.drawPolygon(polys[t])
            q.end()
            p.save()
            p.resetTransform()
            p.setOpacity(float(sf["alpha"]))
            p.drawImage(0, 0, layer)
            p.restore()
            layer.fill(Qt.transparent)

    def _paint_highlight(self, p):
        if self.highlight is not None:
            p.setBrush(Qt.NoBrush)
            p.setPen(QPen(self.highlight, 3))
            p.drawRect(QRectF(1.5, 1.5, self.width() - 3, self.height() - 3))

    def _paint_trace(self, p, fg, bg):
        """Energy-vs-step curve (log ΔE) with the current position of the animation."""
        tr = self.trace
        E = np.asarray(tr["energies"], float)
        if len(E) < 2:
            return
        W, H = 300, 130
        box = QRectF(self.width() - W - 12, self.height() - H - 34, W, H)
        p.setPen(QPen(QColor(150, 150, 150, 120), 1))
        p.setBrush(QColor(bg.red(), bg.green(), bg.blue(), 225))
        p.drawRoundedRect(box, 8, 8)
        plot = box.adjusted(38, 26, -10, -18)
        emin = float(np.nanmin(E))
        y = np.log10(1.0 + np.clip(E - emin, 0, None))
        ymax = max(float(np.nanmax(y)), 1e-6)
        n = len(E)
        stride = max(1, n // 400)
        idx = float(tr.get("idx", 0.0))

        def pt(i):
            return QPointF(plot.left() + plot.width() * i / (n - 1),
                           plot.bottom() - plot.height() * y[i] / ymax)
        pts = [pt(i) for i in range(0, n, stride)] + [pt(n - 1)]
        cur = int(min(n - 1, idx))
        p.setPen(QPen(QColor(140, 140, 150, 110), 1.4))
        for a, b in zip(pts, pts[1:]):
            p.drawLine(a, b)
        p.setPen(QPen(QColor(0, 150, 255), 2.2))
        done_pts = [pt(i) for i in range(0, cur + 1, stride)] + [pt(cur)]
        for a, b in zip(done_pts, done_pts[1:]):
            p.drawLine(a, b)
        c = pt(cur)
        p.setBrush(QColor(255, 120, 0)); p.setPen(Qt.NoPen)
        p.drawEllipse(c, 4.5, 4.5)
        f = QFont(); f.setPointSize(8); p.setFont(f)
        p.setPen(fg)
        e = tr.get("e", E[cur])
        method = tr.get("method", "")
        p.drawText(QRectF(box.left() + 10, box.top() + 4, W - 20, 18), Qt.AlignLeft,
                   f"{method}   step {cur}/{n - 1 if tr.get('done') else '…'}")
        p.drawText(QRectF(box.left() + 10, box.top() + 4, W - 20, 18), Qt.AlignRight,
                   core.format_energy(e, method))
        p.setPen(QColor(140, 140, 140))
        p.drawText(QRectF(box.left() + 4, plot.top() - 2, 34, 14), Qt.AlignLeft, f"{E[0] - emin:.0f}")
        p.drawText(QRectF(box.left() + 4, plot.bottom() - 10, 34, 14), Qt.AlignLeft, "0")
        p.drawText(QRectF(plot.left(), plot.bottom() + 1, plot.width(), 14), Qt.AlignCenter,
                   "ΔE to lowest (kcal/mol, log scale)  vs  step")

    # ---------------------------------------------------------------- measuring
    def measurement(self):
        if self.mol is None or not 2 <= len(self.sel) <= 4:
            return ""
        pos = self.positions()
        P = [pos[i] for i in self.sel]
        lab = "–".join(f"{self.mol.GetAtomWithIdx(i).GetSymbol().replace('*', 'Bq')}{i + self.index_base}"
                       for i in self.sel)
        if len(P) == 2:
            return f"{lab}   distance = {np.linalg.norm(P[0] - P[1]):.4f} Å"
        if len(P) == 3:
            a, b = P[0] - P[1], P[2] - P[1]
            ang = math.degrees(math.acos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1, 1)))
            return f"{lab}   angle = {ang:.2f}°"
        b0, b1, b2 = P[0] - P[1], P[2] - P[1], P[3] - P[2]
        b1n = b1 / np.linalg.norm(b1)
        vv = b0 - (b0 @ b1n) * b1n
        ww = b2 - (b2 @ b1n) * b1n
        x = vv @ ww
        y = np.cross(b1n, vv) @ ww
        return f"{lab}   dihedral = {math.degrees(math.atan2(y, x)):.2f}°"

    def pick(self, pt):
        if self._screen is None or self.mol is None:
            return None
        sx, sy, z, s = self._screen
        best = None
        for a in range(len(sx)):
            if not self.visible(a):
                continue
            r = max(self.atom_radius(self.mol.GetAtomWithIdx(a).GetSymbol()) * s, 0.2 * s, 6)
            if (sx[a] - pt.x()) ** 2 + (sy[a] - pt.y()) ** 2 <= r * r:
                if best is None or z[a] > z[best]:
                    best = a
        return best

    # ---------------------------------------------------------------- editing helpers
    def _to_model(self, dv):
        """Screen-frame vector (x right, y up, z to viewer, in Å) -> model frame."""
        return self.R.T @ np.asarray(dv, float)

    def moving_set(self, atoms):
        atoms = set(atoms)
        if self.move_h:
            atoms |= core.attached_hydrogens(self.mol, [a for a in atoms
                                                         if self.mol.GetAtomWithIdx(a).GetAtomicNum() > 1])
        return sorted(atoms)

    def translate_atoms(self, atoms, dv_view):
        conf = self.mol.GetConformer(self.conf_id)
        d = self._to_model(dv_view)
        for i in atoms:
            q = conf.GetAtomPosition(i)
            conf.SetAtomPosition(i, (q.x + d[0], q.y + d[1], q.z + d[2]))

    def rotate_atoms(self, atoms, rot_view):
        conf = self.mol.GetConformer(self.conf_id)
        pos = conf.GetPositions()
        pivot_atoms = [a for a in self.sel if a in atoms] or atoms
        c = pos[pivot_atoms].mean(axis=0)
        M = self.R.T @ rot_view @ self.R
        for i in atoms:
            conf.SetAtomPosition(i, (c + M @ (pos[i] - c)).tolist())

    def select_fragment(self, a):
        for frag in Chem.GetMolFrags(self.mol):
            if a in frag:
                return list(frag)
        return [a]

    def _emit_sel(self):
        self.selectionChanged.emit(self.measurement())
        self.update()

    # ---------------------------------------------------------------- input
    def mousePressEvent(self, e):
        self.setFocus()
        self._press = self._last = e.position()
        self._moved = False
        btn, mods = e.button(), e.modifiers()
        hit = self.pick(e.position())
        if self.locked:  # optimization running: only look around
            self._drag = "pan" if btn != Qt.LeftButton or mods & Qt.ControlModifier else "rotate"
            return
        if btn == Qt.MiddleButton or (btn == Qt.LeftButton and mods & Qt.ControlModifier):
            self._drag = "pan"
        elif self.mode == "edit" and btn == Qt.RightButton:
            self._drag = "rotate"
        elif self.mode == "pick" and self.pick_style == "select" and btn == Qt.RightButton:
            self._drag = "rotate"                # select mode: right-drag still turns the molecule
        elif btn == Qt.RightButton:
            self._drag = "pan"
        elif self.mode == "pick" and btn == Qt.LeftButton and self.mol is not None and (
                mods & Qt.ShiftModifier or (self.pick_style == "select" and hit is None)):
            self._drag = "box"
            self._box_add = True
            self._box = QRectF(e.position(), e.position())
        elif self.mode == "edit" and btn == Qt.LeftButton and self.mol is not None:
            if hit is None:
                self._drag = "box"
                self._box_add = bool(mods & Qt.ShiftModifier)
                self._box = QRectF(e.position(), e.position())
            else:
                if hit not in self.sel and not mods & Qt.ShiftModifier:
                    self._pending = ("replace", hit)
                else:
                    self._pending = ("toggle", hit) if mods & Qt.ShiftModifier else None
                self._hit = hit
                if mods & Qt.AltModifier:
                    self._drag = "depth"
                elif mods & Qt.ShiftModifier and hit in self.sel:
                    self._drag = "turn"
                else:
                    self._drag = "move"
        else:
            self._drag = "rotate"

    def _begin_edit(self):
        if getattr(self, "_pending", None) and self._pending[0] == "replace":
            self.sel = [self._pending[1]]
        elif self._hit not in self.sel:
            self.sel = self.sel + [self._hit]
        self._pending = None
        self._moving = self.moving_set(self.sel)
        self.editStarted.emit()

    def mouseMoveEvent(self, e):
        if self._last is None:  # hover only
            if self.mol is not None:
                h = self.pick(e.position()) if self.mode in ("edit", "build") else None
                if h != self.hover:
                    self.hover = h
                    self.setCursor(Qt.CrossCursor if self.mode == "build" else
                                   Qt.OpenHandCursor if h is not None else Qt.ArrowCursor)
                    self.update()
            return
        d = e.position() - self._last
        self._last = e.position()
        first_move = False
        if not self._moved and (e.position() - self._press).manhattanLength() > 3:
            self._moved = True
            first_move = True
        if not self._moved:
            return
        s = self._screen[3] if self._screen else 50.0
        mods = e.modifiers()
        if self._drag == "pan":
            self.pan += d
        elif self._drag == "rotate":
            if mods & Qt.ShiftModifier and self.mode != "edit":
                self.R = rot("z", -d.x() * 0.01) @ self.R
            else:
                self.R = rot("x", d.y() * 0.01) @ rot("y", d.x() * 0.01) @ self.R
        elif self._drag == "box":
            self._box = QRectF(self._press, e.position())
        elif self._drag in ("move", "depth", "turn"):
            if first_move:
                self._begin_edit()
                self.setCursor(Qt.ClosedHandCursor)
            if self._drag == "move":
                self.translate_atoms(self._moving, (d.x() / s, -d.y() / s, 0.0))
            elif self._drag == "depth":
                self.translate_atoms(self._moving, (0.0, 0.0, -d.y() / s))
            else:
                self.rotate_atoms(self._moving, rot("x", d.y() * 0.01) @ rot("y", d.x() * 0.01))
            self.selectionChanged.emit(self.measurement())
        self.update()

    LABELS = (("none", "No labels"), ("hetero", "Heteroatoms"), ("all", "All elements"),
              ("index", "Atom numbers"), ("symindex", "Element + number  (C1, O2 …)"))

    @staticmethod
    def numbering():
        """Saved numbering: 0 = ORCA (from 0), 1 = Gaussian (from 1)."""
        try:
            return 1 if int(QSettings("Mol3DBridge", "Mol3DBridge").value("view/index_base", 0)) == 1 else 0
        except (TypeError, ValueError):
            return 0

    def set_numbering(self, base, remember=True):
        self.index_base = int(base)
        if remember:
            QSettings("Mol3DBridge", "Mol3DBridge").setValue("view/index_base", int(base))
        self.labels_changed()

    def set_label_mode(self, k):
        self.labels = k
        self.labels_changed()

    def labels_changed(self):
        self._place_buttons()
        self.update()
        sig = getattr(self, "lookChanged", None)
        if sig is not None:
            sig.emit()

    def fill_label_menu(self, m):
        """Labels + numbering (ORCA from 0 / Gaussian from 1) – the same menu everywhere."""
        m.clear()
        g = QActionGroup(m)
        for key, name in MolView.LABELS:
            a = m.addAction(name)
            a.setCheckable(True)
            a.setChecked(self.labels == key)
            a.triggered.connect(lambda _=False, k=key: self.set_label_mode(k))
            g.addAction(a)
        m.addSeparator()
        g2 = QActionGroup(m)
        for base, name in ((0, "Numbering as ORCA  (first atom = 0)"), (1, "Numbering as Gaussian  (first atom = 1)")):
            a = m.addAction(name)
            a.setCheckable(True)
            a.setChecked(self.index_base == base)
            a.triggered.connect(lambda _=False, b=base: (self.set_numbering(b),
                                                         self.labels in ("index", "symindex") or
                                                         self.set_label_mode("symindex")))
            g2.addAction(a)
        return m

    def picture_menu(self, global_pos):
        if self.mol is None:
            return
        from PySide6.QtWidgets import QMenu
        from . import picture
        st = getattr(self.window(), "st", None)
        m = QMenu(self)
        if getattr(self, "_menu_bond", None) is not None and not self.sel:
            self.sel = list(self._menu_bond)
            self._emit_sel()
        sel = [a for a in self.sel if a < self.mol.GetNumAtoms()]
        lab = lambda a: f"{self.mol.GetAtomWithIdx(a).GetSymbol()}{a + self.index_base}"  # noqa: E731
        if len(sel) == 2 and self.drawn_bond(*sel):
            m.addAction(f"Hide bond {lab(sel[0])}–{lab(sel[1])}  (display only)", lambda: self.hide_bonds(sel))
        elif len(sel) == 2:
            m.addAction(f"Draw a bond {lab(sel[0])}–{lab(sel[1])}  (display only)", lambda: self.add_bond(*sel))
        elif len(sel) > 2:
            m.addAction(f"Hide the bonds among the {len(sel)} selected atoms", lambda: self.hide_bonds(sel))
        if self.hidden_bonds or self.added_bonds:
            m.addAction(f"Show bonds as calculated  ({len(self.hidden_bonds)} hidden, "
                        f"{len(self.added_bonds)} drawn)", self.reset_bonds)
        if not m.isEmpty():
            m.addSeparator()
        m.addAction("Save picture…  (PNG / TIFF / SVG / PDF)",
                    lambda: picture.picture_dialog(self.window(), self, st))
        m.addAction("Copy picture (high resolution)", lambda: picture.copy(
            self, picture._options(self, True, self.outline, False, False, True)))
        m.addSeparator()
        m.addAction("View / appearance…  (colors, sizes, shine, opacity, templates)", lambda: self.open_look())
        self.fill_label_menu(m.addMenu("Labels and atom numbers (ORCA / Gaussian)"))
        o = m.addAction("Show bond orders (off: all single sticks)")
        o.setCheckable(True)
        o.setChecked(bool(self.look.get("orders", True)))
        o.toggled.connect(lambda v: self.set_orders(v))
        a = m.addAction("Black outlines (CYLview-like)")
        a.setCheckable(True)
        a.setChecked(self.outline)
        a.toggled.connect(lambda v: (setattr(self, "outline", v), self.update()))
        b = m.addAction("Depth fog (far atoms fade)")
        b.setCheckable(True)
        b.setChecked(self.depth_cue)
        b.toggled.connect(lambda v: set_fog(v))
        m.exec(global_pos)

    def mouseReleaseEvent(self, e):
        if e.button() == Qt.RightButton and not self._moved and self.mol is not None:
            self._drag, self._last = None, None
            a = self.pick(e.position())
            self._menu_bond = self.pick_bond(e.position()) if a is None else None
            if self._menu_bond is not None:
                self.sel = list(self._menu_bond)
                self._emit_sel()
            elif a is not None and a not in self.sel:
                self.sel = (self.sel + [a])[-4:]
                self._emit_sel()
            return self.picture_menu(e.globalPosition().toPoint())
        drag, self._drag = self._drag, None
        if drag == "box":
            if self._moved and self._screen is not None:
                r = self._box.normalized()
                sx, sy, _, _ = self._screen
                inside = [a for a in range(len(sx)) if self.visible(a) and r.contains(QPointF(sx[a], sy[a]))]
                self.sel = (self.sel + [a for a in inside if a not in self.sel]) if self._box_add else inside
            elif not self._box_add:
                self.sel = []
            self._box = None
        elif drag in ("move", "depth", "turn"):
            if self._moved:
                self.setCursor(Qt.OpenHandCursor)
                self.editFinished.emit(list(self._moving))
            else:  # plain click on an atom in edit mode
                kind, a = (self._pending or ("noop", self._hit))
                if kind == "replace":
                    self.sel = [a]
                elif kind == "toggle":
                    self.sel = [x for x in self.sel if x != a] if a in self.sel else self.sel + [a]
                else:  # click on an already selected atom without Shift -> select only it
                    self.sel = [a]
            self._pending = None
        elif not self._moved and e.button() == Qt.LeftButton and self.mode == "build":
            a = self.pick(e.position()) if self.mol is not None else None
            bond = self.pick_bond(e.position()) if (a is None and self.mol is not None) else None
            self._last = None
            self.buildClicked.emit({"atom": a, "bond": bond, "pos": e.position()})
            return
        elif not self._moved and e.button() == Qt.LeftButton and self.mode == "pick":
            a = self.pick(e.position())          # pick mode: clicks toggle atoms, no limit
            if getattr(self, "_dbl", False):     # the release that ends a double-click
                self._dbl = False
            elif self.pick_style == "rotate":    # rotate-only: clicks never change the marks
                pass
            elif a is not None:
                self.sel = [x for x in self.sel if x != a] if a in self.sel else self.sel + [a]
        elif not self._moved and e.button() == Qt.LeftButton and self.mode == "rotate":
            a = self.pick(e.position())
            bond = self.pick_bond(e.position()) if a is None else None
            if bond is not None:                  # a click on a bond selects its two atoms
                self.sel = list(bond)
            elif a is None:
                self.sel = []
            elif a in self.sel:
                self.sel.remove(a)
            else:
                self.sel = (self.sel + [a])[-4:]
        self._last = None
        self._emit_sel()

    def mouseDoubleClickEvent(self, e):
        if self.mode == "pick" and self.mol is not None and self.pick_style != "rotate":
            a = self.pick(e.position())
            if a is not None:                    # the smallest ring through the atom (+ its H)
                self._dbl = True
                try:
                    self.mol.GetRingInfo().NumRings()
                except Exception:  # noqa: BLE001 – ring info not computed yet
                    Chem.FastFindRings(self.mol)
                rings = [r for r in self.mol.GetRingInfo().AtomRings() if a in r]
                grp = set(min(rings, key=len)) if rings else {a}
                grp |= {n.GetIdx() for i in grp for n in self.mol.GetAtomWithIdx(i).GetNeighbors()
                        if n.GetAtomicNum() == 1}
                self.sel = self.sel + [i for i in sorted(grp) if i not in self.sel]
                self._emit_sel()
            return
        if self.mode == "edit" and self.mol is not None:
            a = self.pick(e.position())
            if a is not None:
                self.sel = self.select_fragment(a)
                self._emit_sel()

    def wheelEvent(self, e):
        self.zoom *= 1.1 ** (e.angleDelta().y() / 120)
        self.zoom = min(max(self.zoom, 0.1), 30)
        self.update()

    def keyPressEvent(self, e):
        k, a = e.key(), math.radians(5)
        mods = e.modifiers()
        if k == Qt.Key_E and not mods:
            return self.set_mode("rotate" if self.mode == "edit" else "edit")
        if k == Qt.Key_R and not mods:
            return self.set_mode("rotate")
        if k == Qt.Key_B and not mods:
            return self.set_mode("rotate" if self.mode == "build" else "build")
        if k in (Qt.Key_Delete, Qt.Key_Backspace) and self.mode in ("edit", "build") and self.sel:
            return self.deletePressed.emit()
        nudge = {Qt.Key_Left: (-1, 0, 0), Qt.Key_Right: (1, 0, 0),
                 Qt.Key_Up: (0, 1, 0), Qt.Key_Down: (0, -1, 0),
                 Qt.Key_PageUp: (0, 0, 1), Qt.Key_PageDown: (0, 0, -1)}
        if self.mode == "edit" and self.sel and k in nudge and self.mol is not None and not self.locked:
            step = 0.5 if mods & Qt.ShiftModifier else 0.05
            atoms = self.moving_set(self.sel)
            self.editStarted.emit()
            self.translate_atoms(atoms, [c * step for c in nudge[k]])
            self.editFinished.emit(atoms)
            return self._emit_sel()
        if k == Qt.Key_Left:
            self.R = rot("y", -a) @ self.R
        elif k == Qt.Key_Right:
            self.R = rot("y", a) @ self.R
        elif k == Qt.Key_Up:
            self.R = rot("x", -a) @ self.R
        elif k == Qt.Key_Down:
            self.R = rot("x", a) @ self.R
        elif k in (Qt.Key_Plus, Qt.Key_Equal):
            self.zoom *= 1.1
        elif k == Qt.Key_Minus:
            self.zoom /= 1.1
        elif k == Qt.Key_Escape:
            self.sel = []
            self.selectionChanged.emit("")
        else:
            return super().keyPressEvent(e)
        self.update()


# ======================================================================================
# background worker so the UI never freezes during embedding / conformer search
# ======================================================================================
class Worker(QThread):
    done = Signal(object)
    failed = Signal(str)

    def __init__(self, fn, *a, **kw):
        super().__init__()
        self.fn, self.a, self.kw = fn, a, kw

    def run(self):
        try:
            self.done.emit(self.fn(*self.a, **self.kw))
        except Exception as ex:  # noqa: BLE001
            traceback.print_exc()
            self.failed.emit(str(ex))


class StreamWorker(QThread):
    """Runs fn(progress, cancel) in the background; progress() items arrive as `frame` signals."""
    frame = Signal(object)
    done = Signal(object)
    failed = Signal(str)

    def __init__(self, fn):
        super().__init__()
        self.fn = fn
        self.cancel = threading.Event()

    def run(self):
        try:
            self.done.emit(self.fn(self.frame.emit, self.cancel))
        except core.Cancelled:
            self.failed.emit("")
        except Exception as ex:  # noqa: BLE001
            traceback.print_exc()
            self.failed.emit(str(ex) or type(ex).__name__)


# ======================================================================================
# xtb settings dialog
# ======================================================================================
class XtbDialog(QDialog):
    def __init__(self, main):
        super().__init__(main)
        self.main, self.st = main, main.st
        self.setWindowTitle("xtb settings (GFN2-xTB / GFN-FF)")
        self.resize(620, 330)
        cur = main.xtb_settings()
        self.path = QLineEdit(cur.path or self.st.value("xtb/path", ""))
        self.path.setPlaceholderText("not found – download it or browse to xtb / xtb.exe")
        browse = QPushButton("Browse…"); browse.clicked.connect(self.browse)
        self.dl = QPushButton(f"Download xtb {core.XTB_VERSION}")
        self.dl.clicked.connect(self.download)
        self.dl_file = QPushButton("Use downloaded file…")
        self.dl_file.setToolTip("Install xtb from the release file you downloaded in your web browser "
                                "(if the download here is blocked by your network)")
        self.dl_file.clicked.connect(self.from_file)
        if sys.platform == "darwin":
            self.dl.setEnabled(False)
            self.dl.setToolTip("No official macOS binary: conda install -c conda-forge xtb")
        self.state = QLabel("")
        self.state.setWordWrap(True)
        self.threads = QSpinBox(); self.threads.setRange(1, max(1, os.cpu_count() or 1))
        self.threads.setValue(cur.threads)
        self.solvent = QComboBox(); self.solvent.addItems(core.ALPB_SOLVENTS)
        self.solvent.setCurrentText(cur.solvent)
        self.level = QComboBox(); self.level.addItems(["crude", "sloppy", "loose", "normal", "tight", "vtight"])
        self.level.setCurrentText(cur.level)
        self.charge = QSpinBox(); self.charge.setRange(-21, 20); self.charge.setSpecialValueText("auto")
        self.charge.setValue(-21 if cur.charge is None else cur.charge)
        self.uhf = QSpinBox(); self.uhf.setRange(0, 21); self.uhf.setSpecialValueText("auto")
        self.uhf.setValue(0 if cur.uhf is None else cur.uhf + 1)
        self.uhf.setToolTip("Multiplicity 2S+1 (1 singlet, 2 doublet, 3 triplet …); xtb gets --uhf = multiplicity − 1")

        form = QFormLayout()
        row = QHBoxLayout(); row.addWidget(self.path, 1); row.addWidget(browse); row.addWidget(self.dl)
        row.addWidget(self.dl_file)
        form.addRow("xtb program", row)
        form.addRow("", self.state)
        form.addRow("CPU threads", self.threads)
        form.addRow("Implicit solvent (ALPB)", self.solvent)
        form.addRow("Convergence (--opt)", self.level)
        form.addRow("Charge", self.charge)
        form.addRow("Multiplicity", self.uhf)
        self.spinpol = QCheckBox("Spin-polarized GFN2-xTB (spGFN2: --spinpol --tblite) for open-shell states")
        self.spinpol.setChecked(cur.spinpol)
        self.spinpol.setToolTip("Plain GFN2-xTB treats open shells restricted, so a triplet always comes out above the "
                                "singlet. spGFN2-xTB (Neugebauer et al., J. Comput. Chem. 2023, 44, 2120) adds spin "
                                "polarization for multiplicity > 1 – better singlet–triplet gaps and spin states. "
                                "Singlets are unchanged (no broken symmetry).")
        form.addRow("", self.spinpol)
        note = QLabel("GFN2-xTB (Grimme) is a fast semi-empirical method: a few seconds for typical "
                      "organic molecules (< 100 atoms) on a normal PC. GFN-FF is xtb's force field, "
                      "faster still. 'auto' takes charge / spin from the structure. Please cite: "
                      "Bannwarth, Ehlert, Grimme, JCTC 2019, 15, 1652.")
        note.setWordWrap(True); note.setStyleSheet("color: gray")
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self.save); bb.rejected.connect(self.reject)
        lay = QVBoxLayout(self)
        lay.addLayout(form); lay.addWidget(note); lay.addStretch(); lay.addWidget(bb)
        self.path.textChanged.connect(self.check)
        self.check()

    def check(self):
        p = self.path.text().strip()
        if p and os.path.isfile(p):
            self.state.setText("✓ xtb found")
            self.state.setStyleSheet("color: #2a8a2a")
        else:
            self.state.setText("xtb not found. Windows/Linux: click Download (official GitHub release, "
                               "checksum-verified). macOS: conda install -c conda-forge xtb, then Browse.")
            self.state.setStyleSheet("color: #b05000")

    def browse(self):
        p, _ = QFileDialog.getOpenFileName(self, "Locate xtb executable", os.path.expanduser("~"))
        if p:
            self.path.setText(p)

    def from_file(self):
        name = core.xtb_archive_name() or "xtb archive"
        p, _ = QFileDialog.getOpenFileName(
            self, f"Downloaded xtb release ({name})", os.path.join(os.path.expanduser("~"), "Downloads"),
            "xtb release (*.zip *.tar.xz);;All files (*)")
        if p:
            self.download(archive=p)

    def download(self, _checked=False, archive=""):
        self.dl.setEnabled(False)
        dest = self.main.xtb_dir()
        w = StreamWorker(lambda progress, cancel: core.download_xtb(dest, progress, archive=archive))
        w.setParent(self)
        w.frame.connect(lambda m: self.state.setText(str(m)))
        w.done.connect(lambda exe: (self.path.setText(exe), self.dl.setEnabled(True)))
        w.failed.connect(lambda e: (self.state.setText(
            "Download failed: " + e.splitlines()[0] + "\nDownload " + core.XTB_URLS.get(
                "win" if sys.platform.startswith("win") else "linux", "") +
            " in your browser, then click “Use downloaded file…”."), self.dl.setEnabled(True)))
        self._w = w
        w.start()

    def save(self):
        self.st.setValue("xtb/path", self.path.text().strip())
        self.st.setValue("xtb/threads", self.threads.value())
        self.st.setValue("xtb/solvent", self.solvent.currentText())
        self.st.setValue("xtb/level", self.level.currentText())
        self.st.setValue("xtb/charge", "auto" if self.charge.value() == -21 else self.charge.value())
        self.st.setValue("xtb/uhf", "auto" if self.uhf.value() == 0 else self.uhf.value() - 1)
        self.st.setValue("xtb/spinpol", self.spinpol.isChecked())
        if hasattr(self.main, "_sync_xtb_spin"):
            self.main._sync_xtb_spin()
        self.accept()


# ======================================================================================
# Relaxed scan with xtb
# ======================================================================================
class ScanDialog(QDialog):
    """Relaxed scan of the bond / angle / dihedral of the 2–4 selected atoms with GFN2-xTB or GFN-FF."""

    def __init__(self, main, atoms):
        super().__init__(main)
        self.main, self.st, self.atoms = main, main.st, list(atoms)
        self.setWindowTitle("Relaxed scan with xtb")
        self.kind = core.SCAN_KINDS[len(self.atoms)]
        pos = main.mol.GetConformer(main.view.conf_id).GetPositions()
        from .qcout import measure
        self.now = measure(pos, {"distance": "bond"}.get(self.kind, self.kind), self.atoms)
        nb = main.view.index_base
        name = "–".join(f"{main.mol.GetAtomWithIdx(a).GetSymbol()}{a + nb}" for a in self.atoms)
        unit = "Å" if self.kind == "distance" else "°"
        lay = QVBoxLayout(self)
        head = QLabel(f"<b>{self.kind.capitalize()} {name}</b> – now {self.now:.3f} {unit}"
                      f"<br><span style='color:gray'>Atom numbers as shown "
                      f"({'Gaussian, from 1' if nb == 1 else 'ORCA, from 0'}). Every point is optimized with "
                      f"this {self.kind} held at its value; all other atoms relax.</span>")
        head.setWordWrap(True)
        lay.addWidget(head)
        form = QFormLayout()

        def dspin(lo, hi, val, dec, step):
            w = QDoubleSpinBox()
            w.setRange(lo, hi)
            w.setDecimals(dec)
            w.setSingleStep(step)
            w.setValue(val)
            w.setSuffix(f" {unit}")
            w.valueChanged.connect(self._info)
            return w

        if self.kind == "distance":
            self.start = dspin(0.5, 20.0, self.now, 3, 0.05)
            self.end = dspin(0.5, 20.0, self.now + 1.0, 3, 0.05)
            n = 21
        elif self.kind == "angle":
            self.start = dspin(1.0, 179.0, self.now, 2, 5.0)
            self.end = dspin(1.0, 179.0, min(179.0, self.now + 30.0), 2, 5.0)
            n = 16
        else:
            self.start = dspin(-720.0, 720.0, round(self.now, 2), 2, 10.0)
            self.end = dspin(-720.0, 720.0, round(self.now, 2) + 360.0, 2, 10.0)
            n = 37
        self.points = QSpinBox()
        self.points.setRange(2, 500)
        self.points.setValue(n)
        self.points.valueChanged.connect(self._info)
        form.addRow("From", self.start)
        form.addRow("To", self.end)
        form.addRow("Points", self.points)
        self.step = QLabel()
        form.addRow("Step", self.step)
        self.method = QComboBox()
        self.method.addItems(["GFN2-xTB", "GFN-FF"])
        self.method.setCurrentText(self.st.value("scan/method", "GFN2-xTB"))
        form.addRow("Method", self.method)
        self.force = QDoubleSpinBox()
        self.force.setRange(0.05, 10.0)
        self.force.setDecimals(2)
        self.force.setValue(float(self.st.value("scan/force", 1.0)))
        self.force.setSuffix(" Eh/bohr² (rad²)")
        self.force.setToolTip("Force constant of the harmonic restraint that holds the scanned coordinate. "
                              "Larger = closer to the target value. The energies are without the restraint.")
        form.addRow("Restraint", self.force)
        xs = main.xtb_settings()
        ch, mu = core.default_charge_mult(main.mol)
        self.charge = QSpinBox(); self.charge.setRange(-20, 20)
        self.charge.setValue(ch if xs.charge is None else xs.charge)
        self.mult = QSpinBox(); self.mult.setRange(1, 21)
        self.mult.setValue(mu if xs.uhf is None else xs.uhf + 1)
        self.mult.setToolTip("2S+1: 1 singlet, 2 doublet, 3 triplet … (xtb --uhf = multiplicity − 1)")
        form.addRow("Charge", self.charge)
        form.addRow("Multiplicity", self.mult)
        self.cond = QLabel(f"solvent {xs.solvent}, {xs.threads} threads, optimization level {xs.level} – "
                           "change in Calculate ▸ xtb settings…" + (
                               "<br>Spin-polarized GFN2 (spGFN2) is not used for scans: xtb ignores the scan "
                               "restraint with --tblite, so the scan runs with plain GFN2-xTB." if xs.spinpol else ""))
        self.cond.setWordWrap(True)
        self.cond.setStyleSheet("color: gray")
        form.addRow("", self.cond)
        lay.addLayout(form)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.button(QDialogButtonBox.Ok).setText("Run scan")
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self._info()

    def _info(self, *_):
        n = self.points.value()
        d = (self.end.value() - self.start.value()) / max(1, n - 1)
        unit = "Å" if self.kind == "distance" else "°"
        self.step.setText(f"{d:+.3f} {unit} per point" + ("  (the direction of rotation follows the sign)"
                                                       if self.kind == "dihedral" else ""))

    def values(self):
        self.st.setValue("scan/method", self.method.currentText())
        self.st.setValue("scan/force", self.force.value())
        return (self.method.currentText(), self.start.value(), self.end.value(), self.points.value(),
                self.force.value(), self.charge.value(), self.mult.value())


# ======================================================================================
# Gaussian dialog
# ======================================================================================
from .input_dialog import GaussianInputDialog as GaussianDialog  # noqa: E402
from .input_dialog import OrcaInputDialog as OrcaDialog  # noqa: E402


# ======================================================================================
# main window
# ======================================================================================
class Main(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"{APP} {__version__}")
        self.resize(1180, 780)
        self.setAcceptDrops(True)
        self.st = QSettings("Mol3DBridge", "Mol3DBridge")
        self.view = MolView()
        self.setCentralWidget(self.view)
        self.mol = None          # 3D model with H
        self.source = None       # what was pasted / opened (the drawing)
        self.energies = []       # per conformer, kcal/mol
        self.emeth = []          # per conformer, method that produced the energy
        self.undo = []
        self.anim = None         # running optimization animation
        self.timer = QTimer(self)
        self.timer.setInterval(33)
        self.timer.timeout.connect(self._tick)
        self.seed = 0xF00D
        self.worker = None
        self._build_ui()
        self.view.selectionChanged.connect(lambda m: self.statusBar().showMessage(m) if m else None)
        self.view.editStarted.connect(self.push_undo)
        self.view.editFinished.connect(self.on_edit)
        self.view.modeChanged.connect(self._mode_changed)
        self.statusBar().showMessage(
            "Ready.  RDKit ChemDraw (CDX) support: " + ("yes" if core.HAS_CDX else "no – MOL/SMILES only"))

    # ------------------------------------------------------------------ UI
    def act(self, text, slot, shortcut=None, menu=None, tip=None, checkable=False, checked=False):
        a = QAction(text, self)
        if shortcut:
            a.setShortcut(QKeySequence(shortcut))
        if tip:
            a.setStatusTip(tip); a.setToolTip(tip)
        if checkable:
            a.setCheckable(True); a.setChecked(checked)
            a.toggled.connect(slot)
        else:
            a.triggered.connect(slot)
        if menu is not None:
            menu.addAction(a)
        return a

    def _build_ui(self):
        mb = self.menuBar()
        fm = mb.addMenu("&File")
        self.act("&Open…", self.open_file, QKeySequence.Open, fm)
        self.act("Open &StrainViz result…", self.open_strain, "Ctrl+Shift+O", fm,
                 "Color bonds by strain from a StrainViz run (export zip from the cluster UI, or its output folder)")
        self.act("Save 3D &As…  (xyz / mol / sdf / pdb)", self.save_3d, QKeySequence.Save, fm)
        self.act("Save &picture…  (publication quality)", self.save_picture, "Ctrl+Shift+P", fm,
                 "PNG / TIFF at any size and DPI, or vector SVG / PDF – cropped to the molecule")
        fm.addSeparator()
        self.act("&Quit", self.close, QKeySequence.Quit, fm)

        em = mb.addMenu("&Edit")
        self.a_paste = self.act("&Paste structure (ChemDraw / ReShiki)", self.paste, QKeySequence.Paste, em)
        em.addSeparator()
        self.a_copy = self.act("&Copy as 2D drawing (current view)", lambda: self.copy_2d("view"),
                               QKeySequence.Copy, em,
                               "Projection of the current orientation; wedges from real depth")
        self.act("Copy as &clean 2D drawing", lambda: self.copy_2d("clean"), "Ctrl+Shift+C", em)
        self.a_copy3d_cd = self.act("Copy 3D structure for Chem&Draw (rotatable in 3D)",
                                    lambda: self.copy_3d("chemdraw"), "Ctrl+D", em,
                                    "Like Chem3D: CDX with 3D atom positions, so ChemDraw can rotate it in 3D")
        self.a_copy3d_rs = self.act("Copy 3D structure for Re&Shiki (keeps depth)",
                                    lambda: self.copy_3d("reshiki"), "Ctrl+Shift+D", em,
                                    "3D molfile: current view as the drawing, z kept as ReShiki depth")
        self.act("Copy &3D molfile", self.copy_3d_mol, "Ctrl+Alt+C", em)
        self.act("Copy &XYZ", lambda: self.mol and clip.write_text(core.xyz_block(self.mol, self.view.conf_id)),
                 None, em)
        self.act("Copy ORCA &input (last settings)", self.copy_orca_quick, "Ctrl+Shift+E", em)
        self.act("Copy &image of 3D view", self.copy_image, "Ctrl+Shift+I", em)
        em.addSeparator()
        self.act("&Undo", self.do_undo, QKeySequence.Undo, em)
        em.addSeparator()
        mg = QActionGroup(self)
        self.a_rot = self.act("&Rotate / measure mode", lambda: self.view.set_mode("rotate"), "R", em,
                              checkable=False)
        self.a_edit = self.act("&Edit atoms mode (select & move)", lambda: self.view.set_mode("edit"), "E", em)
        for a in (self.a_rot, self.a_edit):
            a.setCheckable(True); mg.addAction(a)
        self.a_rot.setChecked(True)
        self.act("Select &all atoms", self.select_all, QKeySequence.SelectAll, em)
        self.act("Select &none", self.select_none, None, em)
        self.act("Select &molecule (of selected atoms)", self.select_molecule, None, em)
        self.act("Select &substituent (2 bonded atoms: side of the 2nd)", self.select_substituent,
                 "Ctrl+Shift+S", em, "Select atom 1 (stays) then atom 2 (moves): selects the group on atom 2")
        self.act("Set &distance / angle / dihedral…", self.builder_geometry, "Ctrl+G", em,
                 "Select 2, 3 or 4 atoms in order; change the value live and choose which side moves")
        em.addSeparator()
        self.a_moveh = self.act("Move attached hydrogens with atoms", self._moveh, None, em,
                                checkable=True, checked=self.st.value("moveh", True, type=bool))
        self.view.move_h = self.a_moveh.isChecked()
        self.a_fix = self.act("Hold selected atoms fixed when minimizing", lambda v: self.st.setValue("fix", v),
                              None, em, checkable=True, checked=self.st.value("fix", False, type=bool))
        self.a_relax = self.act("Relax the rest after each move (moved atoms held)",
                                lambda v: self.st.setValue("relax", v), None, em, checkable=True,
                                checked=self.st.value("relax", False, type=bool))
        em.addSeparator()
        self.a_builder = self.act("&Builder (elements, groups, bonds, geometry)", self.toggle_builder, "Ctrl+Shift+U",
                                  em, "GaussView-style builder: change elements, add groups and rings, bond orders, "
                                  "bond / angle / dihedral, atom list, freeze, NICS probes", checkable=True)
        self.act("&Delete selected atoms", self.builder_delete, None, em)
        self.act("Atom &list…", self.builder_atom_list, "Ctrl+Shift+L", em)
        em.addSeparator()
        bm = em.addMenu("&Bonds (display only)")
        self.act("&Hide the selected bond(s)", lambda: self._bond_edit("hide"), "Ctrl+Shift+X", bm,
                 "Click a bond (or select its two atoms); with more atoms selected, all bonds among them")
        self.act("&Draw a bond between the 2 selected atoms", lambda: self._bond_edit("add"), "Ctrl+Shift+B", bm,
                 "Only for the picture – coordinates, calculations and files are not changed")
        self.act("&Show bonds as calculated", lambda: self._bond_edit("reset"), None, bm)
        em.addSeparator()
        self.act("Show what is on the clipboard", lambda: QMessageBox.information(
            self, APP, "Readable clipboard formats:\n\n" + clip.available_summary()), None, em)

        cm = mb.addMenu("&Calculate")
        self.a_min = self.act("&Minimize from current geometry (incl. your edits)", self.minimize, "Ctrl+M", cm,
                              "Minimization (selected method) starting from the structure as it is now")
        self.a_sp = self.act("&Single point energy (current geometry)", self.single_point, "Ctrl+Shift+M", cm,
                             "Energy of the geometry on screen with the selected method – nothing moves. "
                             "GFN2-xTB / GFN-FF use the toolbar charge and multiplicity.")
        self.a_stop = self.act("&Stop / skip animation", self.stop_anim, "Esc", cm)
        self.a_stop.setEnabled(False)
        self.a_opt = self.act("Re&build 3D from the drawing (not minimized)", self.preoptimize, "Ctrl+B", cm,
                              "Discard 3D edits: build the pasted drawing in 3D again (no minimization)")
        self.act("&New random 3D start (not minimized)", self.reembed, "Ctrl+R", cm)
        self.a_conf = self.act("&Conformer search…", self.conformer_search, "Ctrl+K", cm)
        self.a_tsw = self.act("&Transition-state search (pysisyphus)…", self.open_ts, "Ctrl+T", cm,
                              "Reactant + product → growing string → TS → IRC → minima")
        self.act("Relaxed &scan with xtb (selected bond / angle / dihedral)…", self.xtb_scan, None, cm,
                 "Select 2, 3 or 4 atoms: every point is optimized with GFN2-xTB or GFN-FF while the "
                 "bond, angle or dihedral is held – the scan opens with its energy plot")
        self.act("TS &optimization of this structure (GFN2-xTB)…", self.ts_from_here, None, cm,
                 "Use the structure on screen (e.g. the top of a scan) as TS guess: TS optimization, Hessian "
                 "and IRC with pysisyphus + xtb on this PC")
        self.act("&EDDB on this PC (runEDDB)…", self.open_eddb, None, cm,
                 "Electron density of delocalized bonds from the open .fchk / .molden / ORCA .json, or from the "
                 "structure on screen (runEDDB's built-in GFN2-xTB)")
        self.act("&Host–guest binding (dock, counterpoise ΔE)…", self.open_hostguest, None, cm,
                 "Dock a guest into a host with ORCA DOCKER and compute counterpoise-corrected binding energies")
        self.act("&NCI analysis (non-covalent interactions)…", self.open_nci, None, cm,
                 "Reduced density gradient and sign(λ2)ρ from a .fchk / .molden – H-bonds blue, van der Waals green, "
                 "steric repulsion red (as NCIPLOT / Multiwfn)")
        self.act("&Diradical character (y0, unpaired electrons)…", self.open_diradical, None, cm,
                 "Yamaguchi y0/y1 and Head-Gordon N_U from natural-orbital occupations (.fchk, .molden, ORCA, "
                 "Gaussian)")
        cm.addSeparator()
        self.act("&Gaussian input…", self.gaussian, "Ctrl+Shift+G", cm)
        self.act("&ORCA input…", self.orca, "Ctrl+E", cm)
        cm.addSeparator()
        self.a_refine = self.act("Refine all conformers with xtb", self.refine_all, None, cm,
                                 "Re-optimize every conformer with GFN2-xTB / GFN-FF and re-rank")
        cm.addSeparator()
        ffm = cm.addMenu("&Method")
        self.ffgroup = QActionGroup(self)
        cur = self.st.value("ff", "MMFF94")
        if cur not in core.METHODS:
            cur = "MMFF94"
        for ff in core.METHODS:
            a = QAction(ff, self, checkable=True)
            a.setChecked(ff == cur)
            self.ffgroup.addAction(a); ffm.addAction(a)
            if ff == core.FORCE_FIELDS[-1]:
                ffm.addSeparator()
        self.ffgroup.triggered.connect(lambda a: self.ffcombo.setCurrentText(a.text()))
        self.act("&xtb settings…", self.xtb_dialog, None, cm)

        km = mb.addMenu("Cl&uster")
        self.a_cl_term = self.act("&Terminal…", lambda: self.open_remote(tab="terminal"), "Ctrl+Shift+T", km,
                                  "SSH terminal on the cluster (one Duo push for everything)")
        self.a_cl_files = self.act("&Files (upload / download)…", lambda: self.open_remote(tab="files"),
                                   "Ctrl+Shift+F", km, "Two-pane file transfer, drag and drop with Explorer")
        self.a_cl_jobs = self.act("&Jobs: submit and follow Gaussian / ORCA…", lambda: self.open_remote(tab="jobs"),
                                  "Ctrl+Shift+J", km, "Submit inputs, watch progress, open results")
        km.addSeparator()
        self.a_cl_gin = self.act("New &Gaussian input → submit…", self.gaussian, None, km)
        self.a_cl_oin = self.act("New &ORCA input → submit…", self.orca, None, km)
        km.addSeparator()
        self.a_cl_sv = self.act("&StrainViz (Gaussian or ORCA)…", self.open_cluster, "Ctrl+Shift+V", km,
                                "Optimize, make fragments, submit StrainViz, follow the jobs, see the strain colors")
        self.act("Send this structure to StrainViz…", lambda: self.open_cluster(True), None, km,
                 "Start a StrainViz study with the structure shown here")
        km.addSeparator()
        self.a_defaults = self.act("&Calculation defaults (cores, memory, time, methods)…", self.open_defaults,
                                   "Ctrl+Alt+D", km, "One window for every default: Gaussian / ORCA inputs, cluster "
                                   "jobs, StrainViz, xtb – save, export and import")

        vm = mb.addMenu("&View")
        self.a_look = self.act("&Appearance… (colors, sizes, shine, opacity, templates)",
                               lambda: self.view.open_look("main window"), "Ctrl+Shift+A", vm,
                               "Chemcraft-like: color of every element, bond color, atom and bond size, how shiny "
                               "and how transparent, background – save looks as templates")
        self.act("&Structure list (geometries and energies)", self.open_structure_list, "Ctrl+L", vm,
                 "Scratch list: add the structure on screen with its energy, compare ΔE, copy to Excel")
        vm.addSeparator()
        sg = QActionGroup(self)
        self._style_actions = {}
        for s_ in MolView.STYLES:
            a = QAction(s_, self, checkable=True)
            a.setChecked(s_ == self.view.style)
            a.triggered.connect(lambda _=False, s_=s_: self.set_style(s_))
            sg.addAction(a); vm.addAction(a)
            self._style_actions[s_] = a
        self.view.lookChanged.connect(self._look_changed)
        vm.addSeparator()
        self.a_orders = self.act("Show bond &orders (off: all single sticks)", lambda v: self.view.set_orders(v),
                                 None, vm, "Double and triple bonds drawn as two / three sticks, or every bond as "
                                 "one stick (simple ball & stick)", checkable=True,
                                 checked=bool(self.view.look.get("orders", True)))
        MolView.use_gpu = self.st.value("gpu", True, type=bool) and not os.environ.get("MOL3D_NO_GPU")
        self.act("High-quality &graphics (OpenGL)", self._toggle_gpu, None, vm,
                 "Glossy atoms, smooth orbitals and real transparency drawn by the graphics card. Switch off "
                 "on a computer where the 3D view looks wrong.", checkable=True, checked=MolView.use_gpu)
        a_out = self.act("Black &outlines (CYLview-like)", lambda v: self._set_view_opt("outline", v), None, vm,
                         checkable=True, checked=self.st.value("outline", False, type=bool))
        a_fog = self.act("Depth &fog (far atoms fade)", set_fog, "F", vm,
                         "Off: every atom is drawn with full color, no matter how far back", checkable=True,
                         checked=self.st.value("depth_cue", True, type=bool))
        self.a_fog = a_fog
        MolView.fog_default = a_fog.isChecked()
        self.view.outline = a_out.isChecked()
        self.view.depth_cue = a_fog.isChecked()
        vm.addSeparator()
        self.act("Show &hydrogens", self.toggle_h, "Ctrl+H", vm, checkable=True, checked=True)
        lm = vm.addMenu("&Labels and atom numbers")
        lm.aboutToShow.connect(lambda: self.view.fill_label_menu(lm))
        self.view.fill_label_menu(lm)
        self.act("Atom &numbers on / off", self.toggle_numbers, "Ctrl+Shift+N", vm,
                 "Show the atom numbers (ORCA or Gaussian numbering – choose under Labels)")
        vm.addSeparator()
        self.act("&Best 2D orientation", self.best_view, "Ctrl+0", vm,
                 "Lay the molecule flat in the screen plane (good before copying back)")
        self.act("&Reset zoom / pan", self.reset_zoom, None, vm)
        self.act("&Dark background", self.toggle_dark, None, vm, checkable=True, checked=False)

        sm = mb.addMenu("&Settings")
        sm.addAction(self.a_defaults)
        self.act("Forget remembered cluster &passwords…", self.forget_passwords, None, sm,
                 "Remove every password / key passphrase saved with 'Remember password' at the cluster login")
        sm.addSeparator()
        self.a_auto = self.act("Minimize automatically after pasting", lambda v: self.st.setValue("auto_min", v),
                               None, sm, checkable=True, checked=self.st.value("auto_min", False, type=bool))
        self.a_keeph = self.act("Keep hydrogens in copied 2D drawing", lambda v: self.st.setValue("keeph", v),
                                None, sm, checkable=True, checked=self.st.value("keeph", False, type=bool))
        self.a_cdx = self.act("Put ChemDraw CDX on the clipboard when copying", lambda v: self.st.setValue("cdx", v),
                              None, sm, checkable=True,
                              checked=self.st.value("cdx", True, type=bool) and core.HAS_CDX)
        self.a_cdx.setEnabled(core.HAS_CDX)
        self.a_textmol = self.act("Plain-text copy = molfile (instead of SMILES)",
                                  lambda v: self.st.setValue("textmol", v), None, sm, checkable=True,
                                  checked=self.st.value("textmol", False, type=bool))

        sm.addSeparator()
        self.a_anim = self.act("Animate optimizations (watch it fall into the minimum)",
                               lambda v: self.st.setValue("anim", v), None, sm, checkable=True,
                               checked=self.st.value("anim", True, type=bool))
        self.act("Animation length…", self.set_anim_len, None, sm)
        self.act("Force-field step size…", self.set_step, None, sm)

        sm.addSeparator()
        self.act("ChemDraw bond length for copies…", self.set_cd_bond, None, sm,
                 "Match your ChemDraw document style (ACS 1996 = 14.4 pt, ChemDraw default = 30 pt)")
        self.a_cdx3d = self.act("ChemDraw 3D copy: include the 3D coordinates (ChemDraw can rotate it in 3D)",
                                lambda v: self.st.setValue("cdx3d_v3", v), None, sm, checkable=True,
                                checked=self.st.value("cdx3d_v3", True, type=bool))
        self.a_zflip = self.act("ChemDraw 3D copy: invert depth (only if ChemDraw shows the mirror image after a 3D rotation)",
                                lambda v: self.st.setValue("zflip", v), None, sm, checkable=True,
                                checked=self.st.value("zflip", False, type=bool))

        hm = mb.addMenu("&Help")
        self.act("&How to use", self.help, QKeySequence.HelpContents, hm)
        self.act("Cluster &login history…", self.login_history, None, hm,
                 "Every login and logout of Mol3D Bridge with time – to compare with Duo requests on your phone")
        from . import guide as G
        gm = hm.addMenu("&Calculation guide (what, example, setup, references)")
        for key, g in G.GUIDE.items():
            gm.addAction(g["title"], lambda k=key: G.show(self, k))
        self.act("Open &log / data folder", lambda: QDesktopServices.openUrl(
            QUrl.fromLocalFile(user_data_dir())), None, hm)
        hm.addSeparator()
        self.act(f"&About {APP}", self.about, None, hm)

        tb = QToolBar("Main")
        tb.setMovable(False)
        tb.setToolButtonStyle(Qt.ToolButtonTextOnly)
        self.addToolBar(tb)
        tb.addAction(self.a_paste); self.a_paste.setIconText("Paste ▸ 3D")
        tb.addSeparator()
        tb.addAction(self.a_rot); self.a_rot.setIconText("⟳ Rotate")
        tb.addAction(self.a_edit); self.a_edit.setIconText("✥ Edit atoms")
        tb.addAction(self.a_builder); self.a_builder.setIconText("✚ Builder")
        tb.addSeparator()
        tb.addAction(self.a_min); self.a_min.setIconText("Minimize")
        tb.addAction(self.a_sp); self.a_sp.setIconText("Single point")
        tb.addAction(self.a_stop); self.a_stop.setIconText("■ Stop")
        tb.addAction(self.a_opt); self.a_opt.setIconText("Rebuild")
        tb.addAction(self.a_conf); self.a_conf.setIconText("Conformers…")
        tb.addSeparator()
        tb.addWidget(QLabel(" Method "))
        self.ffcombo = QComboBox(); self.ffcombo.addItems(core.METHODS)
        self.ffcombo.setCurrentText(cur)
        self.ffcombo.currentTextChanged.connect(self._ff_changed)
        tb.addWidget(self.ffcombo)
        # charge / multiplicity for GFN2-xTB and GFN-FF (shown when an xtb method is chosen)
        self.xtb_charge = QSpinBox(); self.xtb_charge.setRange(-21, 20); self.xtb_charge.setSpecialValueText("auto")
        self.xtb_charge.setToolTip("Charge for xtb ('auto': from the structure)")
        self.xtb_mult = QSpinBox(); self.xtb_mult.setRange(0, 21); self.xtb_mult.setSpecialValueText("auto")
        self.xtb_mult.setToolTip("Multiplicity 2S+1 for xtb – 1 singlet, 2 doublet, 3 triplet … "
                                 "('auto': from the structure's radicals)")
        self.xtb_spin_actions = [tb.addWidget(QLabel(" Charge ")), tb.addWidget(self.xtb_charge),
                                 tb.addWidget(QLabel(" Mult. ")), tb.addWidget(self.xtb_mult)]
        self.xtb_charge.valueChanged.connect(self._xtb_spin_edited)
        self.xtb_mult.valueChanged.connect(self._xtb_spin_edited)
        self._sync_xtb_spin()
        tb.addWidget(QLabel("  Conformer "))
        self.confcombo = QComboBox(); self.confcombo.setMinimumWidth(200)
        self.confcombo.currentIndexChanged.connect(self.pick_conf)
        tb.addWidget(self.confcombo)
        tb.addSeparator()
        tb.addAction(self.a_copy); self.a_copy.setIconText("Copy ▸ 2D")
        b3 = QToolButton()
        b3.setText("Copy ▸ 3D")
        b3.setToolTip("Copy keeping the 3D coordinates (Ctrl+D ChemDraw, Ctrl+Shift+D ReShiki)")
        m3 = QMenu(b3)
        m3.addAction(self.a_copy3d_cd)
        m3.addAction(self.a_copy3d_rs)
        b3.setMenu(m3)
        b3.setPopupMode(QToolButton.InstantPopup)
        tb.addWidget(b3)
        tb.addAction(self.a_fog); self.a_fog.setIconText("Fog")
        tb.addAction(self.a_look); self.a_look.setIconText("🎨 View")
        self.b_labels = QToolButton()
        self.b_labels.setPopupMode(QToolButton.InstantPopup)
        self.b_labels.setToolTip("Labels and atom numbers – ORCA numbering (first atom 0) or Gaussian (first atom 1)")
        self._lab_menu = QMenu(self.b_labels)
        self._lab_menu.aboutToShow.connect(lambda: self.view.fill_label_menu(self._lab_menu))
        self.b_labels.setMenu(self._lab_menu)
        self._label_button_text()
        self.view.lookChanged.connect(self._label_button_text)
        tb.addWidget(self.b_labels)
        tb.addSeparator()
        self.smiles = QLineEdit(); self.smiles.setPlaceholderText("SMILES / InChI  ↵")
        self.smiles.setMaximumWidth(260)
        self.smiles.returnPressed.connect(self.from_smiles)
        tb.addWidget(self.smiles)

        self._build_calc_bar()
        self._build_builder()

        self.info = QLabel("")
        self.statusBar().addPermanentWidget(self.info)

    def _build_calc_bar(self):
        """Second toolbar row: everything for quantum-chemistry calculations and the cluster, in one place."""
        self.addToolBarBreak()
        cb = QToolBar("Calculations && cluster")
        cb.setObjectName("calcbar")
        cb.setMovable(False)
        cb.setToolButtonStyle(Qt.ToolButtonTextOnly)
        cb.setStyleSheet(
            "QToolBar#calcbar { background: #eef3fb; border-top: 1px solid #c9d6ea; spacing: 4px; padding: 2px; }"
            "QToolBar#calcbar QToolButton { border: 1px solid #9fb6d8; border-radius: 4px; background: white;"
            " padding: 3px 9px; margin: 1px; }"
            "QToolBar#calcbar QToolButton:hover { background: #dbe7f8; }"
            "QToolBar#calcbar QToolButton[accent=\"true\"] { background: #2f6db5; color: white;"
            " border-color: #245a96; font-weight: bold; }"
            "QToolBar#calcbar QToolButton[accent=\"true\"]:hover { background: #245a96; }"
            "QToolBar#calcbar QLabel { color: #2f4f7a; font-weight: bold; padding: 0 4px; }")
        self.addToolBar(cb)
        self.calcbar = cb

        def btn(text, tip, slot=None, menu=None, accent=False):
            b = QToolButton()
            b.setText(text)
            b.setToolTip(tip)
            if accent:
                b.setProperty("accent", True)
            if menu is not None:
                b.setMenu(menu)
                b.setPopupMode(QToolButton.MenuButtonPopup if slot else QToolButton.InstantPopup)
            if slot:
                b.clicked.connect(slot)
            cb.addWidget(b)
            return b

        cb.addWidget(QLabel("Calculations:"))
        btn("Gaussian input…", "Make a Gaussian input (opt, freq, TS, IRC, scan, TDDFT, NMR…) – save or submit",
            self.gaussian)
        btn("ORCA input…", "Make an ORCA input (incl. EPR with ORCA 5) – save or submit", self.orca)
        btn("EDDB…", "Electron density of delocalized bonds, computed on this PC (runEDDB)", self.open_eddb)
        btn("TS search…", "Transition-state search on this PC: reactant + product → growing string → TS → IRC "
            "(Ctrl+T)", self.open_ts)
        btn("Structure list", "Scratch list of geometries and energies – add the structure on screen, compare "
            "ΔE, recompute all rows with xtb, copy to Excel (Ctrl+L)", self.open_structure_list)
        am = QMenu(self)
        am.addAction("Host–guest binding (dock, counterpoise ΔE)…", self.open_hostguest)
        am.addAction("Diradical character (y0, unpaired electrons)…", self.open_diradical)
        am.addAction("NCI analysis (non-covalent interactions)…", self.open_nci)
        am.addSeparator()
        am.addAction("NICS probes…", self.builder_nics)
        am.addAction("HOMA / BLA", self.homa)
        btn("Analyses ▾", "Host–guest binding energies, diradical character, NICS probes, HOMA", menu=am)
        cb.addSeparator()
        cb.addWidget(QLabel("Cluster:"))
        m = QMenu(self)
        m.addAction(self.a_cl_term)
        m.addAction(self.a_cl_files)
        m.addAction(self.a_cl_jobs)
        self.b_cluster = btn("Cluster login", "Log in to the cluster: terminal, file transfer and jobs "
                             "(click = files and jobs; arrow = choose)", lambda: self.open_remote(tab="files"),
                             menu=m, accent=True)
        btn("Terminal", "SSH terminal (Ctrl+Shift+T)", lambda: self.open_remote(tab="terminal"))
        btn("Files", "Upload / download, drag and drop (Ctrl+Shift+F)", lambda: self.open_remote(tab="files"))
        btn("Jobs", "Submitted Gaussian / ORCA jobs (Ctrl+Shift+J)", lambda: self.open_remote(tab="jobs"))
        cb.addSeparator()
        sm = QMenu(self)
        sm.addAction(self.a_cl_sv)
        sm.addAction("Send this structure to StrainViz…", lambda: self.open_cluster(True))
        btn("StrainViz…", "Strain analysis on the cluster with Gaussian or ORCA (Ctrl+Shift+V)",
            self.open_cluster, menu=sm)
        cb.addSeparator()
        btn("Defaults…", "Cores, memory, time, modules and methods every calculation starts from (Ctrl+Alt+D)",
            self.open_defaults)

    # ------------------------------------------------------------------ helpers
    def ff(self):
        """Selected method (MMFF94 / MMFF94s / UFF / GFN2-xTB / GFN-FF)."""
        return self.ffcombo.currentText()

    def search_ff(self):
        """Force field used for embedding-based conformer search."""
        return self.ff() if not core.is_xtb(self.ff()) else "MMFF94"

    def _ensure_e(self):
        n = self.mol.GetNumConformers() if self.mol is not None else 0
        self.energies = (list(self.energies) + [float("nan")] * n)[:n]
        self.emeth = (list(self.emeth) + [""] * n)[:n]

    def set_energy(self, cid, e, method):
        self._ensure_e()
        self.energies[cid], self.emeth[cid] = e, method

    def _sync_xtb_spin(self):
        """Toolbar charge / multiplicity ← xtb settings; visible only for GFN2-xTB / GFN-FF."""
        if not hasattr(self, "xtb_mult"):
            return
        ch, uhf = self.st.value("xtb/charge", "auto"), self.st.value("xtb/uhf", "auto")
        for w, v in ((self.xtb_charge, -21 if ch in ("auto", None, "") else int(ch)),
                     (self.xtb_mult, 0 if uhf in ("auto", None, "") else int(uhf) + 1)):
            w.blockSignals(True)
            w.setValue(v)
            w.blockSignals(False)
        on = core.is_xtb(self.ffcombo.currentText()) if hasattr(self, "ffcombo") else False
        for a in self.xtb_spin_actions:
            a.setVisible(on)

    def _xtb_spin_edited(self, *_):
        c, m = self.xtb_charge.value(), self.xtb_mult.value()
        self.st.setValue("xtb/charge", "auto" if c == -21 else c)
        self.st.setValue("xtb/uhf", "auto" if m == 0 else m - 1)
        if self.mol is not None and m:
            ne = sum(a.GetAtomicNum() for a in self.mol.GetAtoms()) - (
                core.default_charge_mult(self.mol)[0] if c == -21 else c)
            if (ne + m - 1) % 2:
                self.statusBar().showMessage(f"Multiplicity {m} does not fit {ne} electrons "
                                             f"(even electrons → odd multiplicity).", 8000)

    def _ff_changed(self, t):
        self.st.setValue("ff", t)
        self._sync_xtb_spin()
        for a in self.ffgroup.actions():
            a.setChecked(a.text() == t)

    def busy(self, on, msg=""):
        for a in (self.a_paste, self.a_opt, self.a_min, self.a_sp, self.a_conf, self.a_refine):
            a.setEnabled(not on)
        if on:
            QApplication.setOverrideCursor(Qt.WaitCursor)
            self.statusBar().showMessage(msg)
        else:
            QApplication.restoreOverrideCursor()

    def run(self, fn, done, msg, *a, **kw):
        if self.worker and self.worker.isRunning():
            return
        self.busy(True, msg)
        self.worker = Worker(fn, *a, **kw)
        self.worker.setParent(self)
        self.worker.done.connect(lambda r: (self.busy(False), done(r)))
        self.worker.failed.connect(lambda e: (self.busy(False), self.error(e)))
        self.worker.start()

    def closeEvent(self, e):
        if self.anim and self.anim.get("cancel"):
            self.anim["cancel"].set()
        if self.worker is not None and self.worker.isRunning():
            if getattr(self.worker, "cancel", None):
                self.worker.cancel.set()
            self.worker.wait(5000)
        super().closeEvent(e)

    def error(self, msg):
        self.statusBar().showMessage("Error: " + msg)
        QMessageBox.warning(self, APP, msg)

    def push_undo(self):
        if self.mol is not None:
            self.undo.append((Chem.Mol(self.mol), list(self.energies), list(self.emeth), self.view.conf_id,
                              None if self.source is None else Chem.Mol(self.source)))
            self.undo = self.undo[-30:]

    def do_undo(self):
        if not self.undo or self.anim:
            return
        item = self.undo.pop()
        self.mol, self.energies, self.emeth, cid = item[:4]
        if len(item) > 4:
            self.source = item[4]
        self.view.trace = None
        self.show_model(keep_view=True, conf=cid)
        self.statusBar().showMessage("Undone.")

    def need_mol(self):
        if self.mol is None:
            self.statusBar().showMessage("No structure yet – paste one from ChemDraw / ReShiki (Ctrl+V).")
            return False
        return True

    def show_model(self, keep_view=False, conf=0):
        self.confcombo.blockSignals(True)
        self.confcombo.clear()
        self._ensure_e()
        n = self.mol.GetNumConformers()
        for i in range(n):
            e, m = self.energies[i], self.emeth[i]
            if math.isnan(e) or not m:
                self.confcombo.addItem(f"#{i + 1}")
                continue
            same = [x for x, mm in zip(self.energies, self.emeth) if mm == m and not math.isnan(x)]
            de = e - min(same)
            self.confcombo.addItem(f"#{i + 1}  {m}  ΔE = {de:.2f} kcal/mol")
        self.confcombo.setCurrentIndex(min(conf, n - 1))
        self.confcombo.blockSignals(False)
        self.view.set_molecule(self.mol, min(conf, n - 1), keep_view=keep_view)
        self.update_info()

    def update_info(self):
        if self.mol is None:
            self.info.setText("")
            return
        f, mw = core.formula_and_mass(self.mol)
        cid = self.view.conf_id
        self._ensure_e()
        e, m = self.energies[cid], self.emeth[cid]
        es = f"   {m}: {core.format_energy(e, m)}" if m and not math.isnan(e) else ""
        self.info.setText(f"{f}   MW {mw:.2f}   {self.mol.GetNumAtoms()} atoms{es}")

    def pick_conf(self, i):
        if self.mol is not None and i >= 0:
            self.view.conf_id = i
            self.view.sel = []
            self.view.recenter()
            self.view.update()
            self.update_info()

    # ------------------------------------------------------------------ input
    def accept_structure(self, mol, origin, keep_coords=False):
        """keep_coords: the file holds real Cartesian coordinates (xyz, inputs, wavefunctions …) – use them even
        when the molecule is flat (a flat drawing is otherwise rebuilt in 3D)."""
        if mol is None or mol.GetNumAtoms() == 0:
            self.error(f"Could not read a structure from {origin}.")
            return
        if self.anim is not None or (self.worker and self.worker.isRunning()):
            self.statusBar().showMessage("Busy – wait for the current calculation (or press Esc) and paste again.")
            return
        mol = Chem.Mol(mol)
        fixed = ""
        try:
            Chem.SanitizeMol(mol)
        except Exception as ex:  # noqa: BLE001
            mol, note = core.repair(mol)                 # no error box: repair or show as it is
            fixed = f"Unusual structure ({str(ex).splitlines()[0][:80]}) – {note}."
            import logging
            logging.getLogger("mol3d_bridge").info("%s: %s", origin, fixed)
        if core.normalize_scale(mol):
            pass  # coordinates were in other units (points, 1/65536 pt, ...)
        self.push_undo()
        self.source = Chem.Mol(mol)
        if (keep_coords and mol.GetNumConformers() and mol.GetNumAtoms() > 1) or core.is_3d(mol):
            # already 3D (Chem3D / ReShiki 3D / xyz / sdf): keep the coordinates as they are
            m = Chem.AddHs(mol, addCoords=True)
            self.mol, self.energies, self.emeth = m, [], []
            self.view.trace = None
            self.show_model()
            self.statusBar().showMessage(f"Loaded 3D structure from {origin}. " +
                                         (fixed + " " if fixed else "") + "Ctrl+M to minimize.", 30000 if fixed else 0)
            return
        self.run(core.build_3d, lambda r: self._embedded(r, origin),
                 "Building 3D model (this can take a few seconds for strained rings)…", mol, None, 1, self.seed)

    def _embedded(self, r: core.BuildResult, origin=""):
        """3D embedding done -> show it, then (optionally) the animated pre-optimization."""
        self.mol, self.energies, self.emeth = r.mol, [], []
        self.view.trace = None
        self.show_model()
        self.view.R = np.eye(3)   # the model was aligned to the drawing: show it the same way
        self.view.update()
        msg = f"3D model from {origin}, not minimized." if origin else "New 3D start, not minimized."
        msg += "  Press Ctrl+M (Minimize) when ready."
        if r.messages:
            msg += "  " + "  ".join(r.messages)
        self.statusBar().showMessage(msg)
        if self.a_auto.isChecked():
            self.minimize(push=False)

    def _built(self, r: core.BuildResult, origin="", keep_view=False):
        self.mol = r.mol
        self.energies, self.emeth = list(r.energies), [r.forcefield] * len(r.energies)
        self.view.trace = None
        self.show_model(keep_view=keep_view)
        e = r.energies[0] if r.energies else float("nan")
        msg = f"3D model from {origin}: " if origin else ""
        msg += f"{r.forcefield} E = {e:.3f} kcal/mol" if r.forcefield else "embedded (no FF)"
        if r.mol.GetNumConformers() > 1:
            msg += f"   ·   {r.mol.GetNumConformers()} conformers"
        if r.messages:
            msg += "   ·   " + "  ".join(r.messages)
        self.statusBar().showMessage(msg)

    def paste(self):
        items = clip.read_items()
        if not items:
            self.error("The clipboard has no structure.\n\nIn ChemDraw/ReShiki select the structure "
                       "and Copy (Ctrl+C), then paste here.")
            return
        errors, parsed = [], []
        for kind, data, src in items:
            try:
                m = core.parse_clipboard_item(kind, data)
            except Exception as ex:  # noqa: BLE001
                errors.append(f"{src}: {ex}")
                continue
            if m is not None and m.GetNumAtoms():
                parsed.append((kind, m))
            else:
                errors.append(f"{src}: not a structure")
        if parsed:
            # real 3D coordinates (e.g. a 3D molfile next to the CDX) win over a 2D drawing
            kind, m = next(((k, x) for k, x in parsed if core.is_3d(x)), parsed[0])
            self.accept_structure(m, f"clipboard ({kind})")
            return
        self.error("Could not read the clipboard:\n" + "\n".join(errors) +
                   "\n\nTip: in ChemDraw use Edit ▸ Copy As ▸ MOL Text or SMILES.")

    def from_smiles(self):
        t = self.smiles.text().strip()
        if not t:
            return
        m = core.parse_text(t)
        if m is None:
            self.error("Could not parse that SMILES/InChI.")
            return
        self.accept_structure(m, "SMILES")

    def open_file(self):
        last = self.st.value("lastdir", os.path.expanduser("~"))
        path, _ = QFileDialog.getOpenFileName(
            self, "Open structure", last,
            "Structures and results (*.cdx *.cdxml *.mol *.sdf *.mol2 *.xyz *.pdb *.smi *.txt *.out *.log *.cube *.cub "
            "*.fchk *.fch *.gjf *.com *.inp *.molden *.molf *.input *.json *.wfn *.wfx *.hess *.zip);;Calculation files (*.out *.log *.gjf *.com *.inp *.fchk *.fch "
            "*.molden *.molf *.cube *.cub *.xyz coord);;All files (*)")
        if path:
            self.load_path(path)

    def load_path(self, path):
        self.last_opened = path
        self.st.setValue("lastdir", os.path.dirname(path))
        low = path.lower()
        if low.endswith("_strainviz.zip") or os.path.basename(low) in ("total_force.txt", "bond_total.txt") or \
                (low.endswith(".zip") and _zip_has_strain(path)):
            from .strain_panel import open_strain
            return open_strain(self, path)
        if low.endswith(".json"):
            return self.open_orca_json(path)
        if low.endswith((".cube", ".cub", ".fchk", ".fch")):
            from .surface_panel import open_volume
            return open_volume(self, path)
        from . import readers
        kind = readers.kind_of(path)
        if kind == "molden":
            from .surface_panel import open_volume
            return open_volume(self, path)
        if kind in ("gaussian_input", "orca_input", "turbomole") or (kind == "xyz" and self._multi_xyz(path)):
            return self.open_calc_file(path, kind)
        if low.endswith((".out", ".log", ".txt", ".orca")) or not os.path.splitext(low)[1]:
            from . import qcout
            if qcout.sniff(path):
                from .calc_panel import open_output
                return open_output(self, path)
        try:
            m = core.load_file(path)
        except Exception as ex:  # noqa: BLE001
            self.error(str(ex))
            return
        self.accept_structure(m, os.path.basename(path),
                              keep_coords=low.endswith((".xyz", ".pdb", ".mol2", ".wfn", ".wfx", ".hess")))
        if low.endswith(".xyz") and self.mol is not None:
            self._energy_from_xyz(path)

    def _energy_from_xyz(self, path):
        """Single-frame .xyz with an energy in the comment line (xtb, pysisyphus, ORCA, Mol3D Bridge …)."""
        try:
            from . import readers
            s = readers.read_xyz(path)
            with open(path, encoding="utf-8", errors="replace") as fh:
                fh.readline()
                com = fh.readline()
        except Exception:  # noqa: BLE001
            return
        e = s.energies[0] if s.energies else None
        if e is None or self.mol.GetNumAtoms() != len(s.symbols):
            return
        low = com.lower()
        meth = ("GFN-FF" if "gfnff" in low or "gfn-ff" in low else "GFN2-xTB") if ("xtb" in low or "gfn" in low) \
            else "energy from file (Eh)"
        d = os.path.dirname(os.path.abspath(path))
        if meth.startswith("energy") and os.path.isfile(os.path.join(d, "ts.yaml")):
            meth = "GFN2-xTB"                                  # pysisyphus + xtb run of Mol3D Bridge
        self.energies = [e * core.KCAL_PER_EH] * self.mol.GetNumConformers()
        self.emeth = [meth] * self.mol.GetNumConformers()
        self.show_model(keep_view=True, conf=0)
        self.statusBar().showMessage(f"Loaded {os.path.basename(path)} – E = {e:.8f} Eh ({meth}) from the "
                                     "comment line.", 15000)

    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    def dropEvent(self, e):
        files = [u.toLocalFile() for u in e.mimeData().urls() if u.isLocalFile()]
        if not files:
            return
        e.acceptProposedAction()
        self.load_path(files[0])
        if len(files) > 1:
            self.statusBar().showMessage(f"{len(files)} files dropped – opened {os.path.basename(files[0])}. "
                                         "Drop the others one at a time.", 8000)

    # ------------------------------------------------------------------ calculations
    def preoptimize(self):
        if self.source is None:
            return self.need_mol()
        self.push_undo()
        self.run(core.build_3d, self._embedded, "Embedding…", self.source, None, 1, self.seed, force_embed=True)

    def reembed(self):
        if self.source is None:
            return self.need_mol()
        self.push_undo()
        self.seed = random.randint(1, 2**31 - 1)
        self.run(core.build_3d, self._embedded, "Re-embedding…", self.source, None, 1, self.seed,
                 force_embed=True)

    def minimize(self, _checked=False, fixed_override=None, push=True, animate=None):
        """Minimize from the current geometry with the selected method, step by step."""
        if not self.need_mol() or self.anim is not None:
            return
        if self.worker and self.worker.isRunning():
            return
        method = self.ff()
        cid = self.view.conf_id
        mol = Chem.Mol(self.mol)
        if any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
            return self.error("The structure contains NICS probes (ghost atoms). Remove them first "
                              "(Builder ▸ Remove probes), minimize, then add them again.")
        fixed = list(self.view.sel) if (self.a_fix.isChecked() and fixed_override is None) else fixed_override
        fz = core.frozen_atoms(mol)
        if fz:
            fixed = sorted(set(fixed or []) | set(fz))
        animate = self.a_anim.isChecked() if animate is None else animate
        if core.is_xtb(method):
            st = self.xtb_settings()
            if not st.path:
                if QMessageBox.question(
                        self, APP, f"{method} needs the xtb program, which was not found.\n\n"
                        "Set it up now? (download ~60 MB on Windows/Linux, or choose an installed xtb)"
                        ) == QMessageBox.Yes:
                    self.xtb_dialog()
                return

            def fn(progress, cancel):
                return core.xtb_optimize(mol, cid, method, st, fixed, progress, cancel)
        else:
            step = float(self.st.value("step", 0.02))

            def fn(progress, cancel):
                return core.ff_trajectory(mol, cid, method, fixed, max_step=step, cancel=cancel)
        if push:
            self.push_undo()
        self.anim = dict(frames=[], idx=0.0, done=False, result=None, cid=cid, method=method,
                         t0=time.monotonic(), animate=animate, fixed=fixed,
                         T=float(self.st.value("animlen", 5.0)))
        self.view.locked = True
        self.view.trace = dict(energies=[], idx=0.0, method=method, done=False)
        self.busy(True, f"Optimizing with {method}…")
        QApplication.restoreOverrideCursor()  # keep the normal cursor: the user can rotate meanwhile
        self.a_stop.setEnabled(True)
        w = StreamWorker(fn)
        w.setParent(self)
        self.anim["cancel"] = w.cancel
        w.frame.connect(self._frame)
        w.done.connect(self._opt_done)
        w.failed.connect(self._opt_failed)
        self.worker = w
        w.start()
        if animate:
            self.timer.start()

    def _frame(self, fr):
        if self.anim is not None and isinstance(fr, tuple):
            self.anim["frames"].append(fr)
            self.view.trace["energies"].append(fr[1])

    def _opt_done(self, r: core.OptResult):
        if self.anim is None:
            return
        self.anim.update(frames=r.frames, done=True, result=r)
        self.view.trace["energies"] = [f[1] for f in r.frames]
        self.view.trace["done"] = True
        if not self.anim["animate"] or r.cancelled:
            self._finish_anim()

    def _opt_failed(self, msg):
        self.timer.stop()
        a, self.anim = self.anim, None
        self.view.locked = False
        self.view.trace = None
        self.busy(False)
        self.a_stop.setEnabled(False)
        if self.undo and a is not None:
            self.mol, self.energies, self.emeth, cid = self.undo.pop()
            self.show_model(keep_view=True, conf=cid)
        if "Cancelled" in msg or not msg:
            self.statusBar().showMessage("Stopped.")
        else:
            self.error(msg)

    def _show_frame_at(self, idx):
        fr = self.anim["frames"]
        i0 = int(math.floor(idx))
        i1 = min(i0 + 1, len(fr) - 1)
        t = idx - i0
        pos = fr[i0][0] * (1 - t) + fr[i1][0] * t
        core.apply_positions(self.mol, self.anim["cid"], pos)
        self.view.trace["idx"] = idx
        e = fr[i0][1] * (1 - t) + fr[i1][1] * t
        self.view.trace["e"] = e
        self.view.update()

    def _tick(self):
        """Advance the animation by wall-clock time, so it lasts ~T seconds on any PC."""
        a = self.anim
        if a is None:
            self.timer.stop()
            return
        n = len(a["frames"])
        if n == 0:
            return
        now = time.monotonic()
        if a["done"]:
            if "t_done" not in a:
                a["t_done"], a["idx_done"] = now, a["idx"]
                fr = a["frames"]
                rmsd = float(np.sqrt(((fr[-1][0] - fr[0][0]) ** 2).sum(axis=1).mean()))
                T = a["T"] if rmsd > 0.05 else min(a["T"], 1.0)  # nothing much to show
                a["t_end"] = max(a["t0"] + T, now + 0.4)
            span = max(a["t_end"] - a["t_done"], 1e-3)
            u = min(1.0, (now - a["t_done"]) / span)
            a["idx"] = a["idx_done"] + (n - 1 - a["idx_done"]) * u
            self._show_frame_at(min(a["idx"], n - 1.0))
            if u >= 1.0:
                self._finish_anim()
        else:  # still computing (xtb): follow the incoming steps smoothly
            target = n - 1.0
            a["idx"] = min(target, a["idx"] + max(0.2, (target - a["idx"]) * 0.12))
            self._show_frame_at(a["idx"])

    def stop_anim(self):
        a = self.anim
        if a is None:
            return
        if not a["done"] or a.get("result") is None:
            a["cancel"].set()           # worker returns what it has
            self.statusBar().showMessage("Stopping…")
        else:
            self._finish_anim()         # skip the rest of the animation

    def _finish_anim(self):
        self.timer.stop()
        a, self.anim = self.anim, None
        r: core.OptResult = a["result"]
        self.view.locked = False
        self.busy(False)
        self.a_stop.setEnabled(False)
        cid = a["cid"]
        core.apply_positions(self.mol, cid, r.final)
        self.set_energy(cid, r.energy, r.method)
        if self.view.trace is not None:
            self.view.trace.update(idx=len(r.frames) - 1.0, e=r.energy, done=True)
        self.show_model(keep_view=True, conf=cid)
        warn = core.stereo_changes(self.source, self.mol, cid)
        steps = len(r.frames) - 1
        msg = (f"{r.method}: E = {core.format_energy(r.energy, r.method)}  ·  {steps} steps  " +
               " ".join(r.messages) + (f"   ⚠ {warn}" if warn else ""))
        self.statusBar().showMessage(msg)

    def cd_bond(self) -> float:
        return float(self.st.value("cdbond", 14.4))

    def set_cd_bond(self):
        items = ["14.4 pt – ACS Document 1996", "30 pt – ChemDraw New Document", "Custom…"]
        cur = self.cd_bond()
        idx = 0 if abs(cur - 14.4) < 1e-6 else 1 if abs(cur - 30) < 1e-6 else 2
        it, ok = QInputDialog.getItem(self, "ChemDraw bond length",
                                      "Bond length of copied drawings (use your ChemDraw document "
                                      "style so ChemDraw doesn't ask about settings):", items, idx, False)
        if not ok:
            return
        if it.startswith("14.4"):
            v = 14.4
        elif it.startswith("30"):
            v = 30.0
        else:
            v, ok = QInputDialog.getDouble(self, "ChemDraw bond length", "Bond length (pt):", cur, 2.0, 200.0, 2)
            if not ok:
                return
        self.st.setValue("cdbond", v)
        self.statusBar().showMessage(f"ChemDraw copies now use a {v:g} pt bond length.")

    def set_anim_len(self):
        v, ok = QInputDialog.getDouble(self, "Animation length",
                                       "Seconds an optimization animation should take (3–8 recommended):",
                                       float(self.st.value("animlen", 5.0)), 1.0, 20.0, 1)
        if ok:
            self.st.setValue("animlen", v)

    def set_step(self):
        v, ok = QInputDialog.getDouble(self, "Force-field step size",
                                       "Largest move of any atom per optimization step (Å).\n"
                                       "Smaller = more, smoother steps (the result is the same):",
                                       float(self.st.value("step", 0.02)), 0.002, 0.2, 3)
        if ok:
            self.st.setValue("step", v)

    # ------------------------------------------------------------------ xtb
    def xtb_dir(self):
        return os.path.join(user_data_dir(), "xtb")

    def xtb_settings(self) -> core.XtbSettings:
        path = core.find_xtb(self.st.value("xtb/path", ""),
                             [self.xtb_dir(), os.path.join(app_base_dir(), "xtb")]) or ""
        ch = self.st.value("xtb/charge", "auto")
        uhf = self.st.value("xtb/uhf", "auto")
        return core.XtbSettings(
            path=path, solvent=self.st.value("xtb/solvent", "none"),
            level=self.st.value("xtb/level", "normal"),
            threads=int(self.st.value("xtb/threads", min(4, os.cpu_count() or 1))),
            charge=None if ch in ("auto", None, "") else int(ch),
            uhf=None if uhf in ("auto", None, "") else int(uhf),
            spinpol=self.st.value("xtb/spinpol", False, type=bool))

    def xtb_dialog(self):
        XtbDialog(self).exec()

    def single_point(self):
        """Energy of the current geometry with the toolbar method (force field, GFN2-xTB or GFN-FF)."""
        if not self.need_mol() or self.anim is not None or (self.worker and self.worker.isRunning()):
            return
        method, cid = self.ff(), self.view.conf_id
        mol = Chem.Mol(self.mol)
        if self.view.positions() is not None:
            core.apply_positions(mol, cid, self.view.positions())

        def store(e_kcal, ch=None, mu=None):
            n = self.mol.GetNumConformers()
            if len(self.energies) != n:
                self.energies, self.emeth = [float("nan")] * n, [""] * n
            self.energies[cid], self.emeth[cid] = e_kcal, method
            self.ext_spin = (self.mol, ch, mu) if ch is not None else None
            self.show_model(keep_view=True, conf=cid)
            extra = f" (charge {ch}, multiplicity {mu})" if ch is not None else ""
            self.statusBar().showMessage(f"Single point {method}{extra}: E = {core.format_energy(e_kcal, method)}",
                                         30000)

        if not core.is_xtb(method):
            e = core.single_point(mol, cid, method)
            if math.isnan(e):
                return self.error(f"{method} has no parameters for this structure.")
            return store(e)
        st = self.xtb_settings()
        if not st.path:
            return self.xtb_dialog()
        ch0, mu0 = core.default_charge_mult(mol)
        ch = ch0 if st.charge is None else st.charge
        mu = mu0 if st.uhf is None else st.uhf + 1

        def fn(progress, cancel):
            return core.xtb_energy(mol, cid, method, st)

        w = StreamWorker(fn)
        w.setParent(self)
        w.done.connect(lambda e: (self.busy(False), store(e * core.KCAL_PER_EH, ch, mu)))
        w.failed.connect(lambda e: (self.busy(False), e and self.error(e)))
        self.worker = w
        self.busy(True, f"Single point with {method}…")
        w.start()

    def xtb_scan(self):
        if not self.need_mol():
            return
        sel = list(self.view.sel)
        if not 2 <= len(sel) <= 4:
            return self.error("Select the atoms to scan first: 2 atoms for a bond, 3 for an angle, 4 for a "
                              "dihedral (click, Shift+click). Then Calculate ▸ Relaxed scan with xtb.")
        st = self.xtb_settings()
        if not st.path:
            return self.xtb_dialog()
        d = ScanDialog(self, sel)
        if d.exec() != QDialog.Accepted:
            return
        method, start, end, points, force, charge, mult = d.values()
        import dataclasses
        st = dataclasses.replace(st, charge=charge, uhf=mult - 1)
        mol = Chem.Mol(self.mol)
        cid = self.view.conf_id
        stamp = time.strftime("%Y%m%d-%H%M%S")
        wd = os.path.join(user_data_dir(), "xtb_scans", f"{stamp}_{core.formula_and_mass(mol)[0]}")

        def fn(progress, cancel):
            return core.xtb_scan(mol, cid, method, st, sel, start, end, points, wd, force=force,
                                 progress=progress, cancel=cancel)

        from . import qcout
        live = qcout.QCResult(os.path.join(wd, "xtb.out"), "xtb", version="running…",
                              method=f"{method} relaxed scan", symbols=[a.GetSymbol() for a in mol.GetAtoms()],
                              charge=charge, mult=mult,
                              scan={"kind": {2: "bond", 3: "angle", 4: "dihedral"}[len(sel)], "atoms": list(sel)})

        def step(p):
            if not isinstance(p, tuple):
                return
            k, n, e, pos = p
            self.statusBar().showMessage(f"Relaxed scan ({method}): point {k} / {n} done, E = {e:.6f} Eh")
            live.frames.append(qcout.Frame(np.asarray(pos), e, None, None, converged=True))
            live.version = f"running – {k} / {n} points"
            from .calc_panel import CalcPanel, mol_for
            panel = getattr(self, "calc_panel", None)
            if panel is None:
                panel = self.calc_panel = CalcPanel(self)
                self.addDockWidget(Qt.RightDockWidgetArea, panel)
            try:
                m = mol_for(live)
            except Exception:  # noqa: BLE001
                return
            if k == 1:
                self.load_external_3d(m, f"relaxed scan ({method}, running)")
            panel.set_result(live, m)

        def done(out):
            self.busy(False)
            self.a_stop.setEnabled(False)
            self.anim = None
            from .calc_panel import open_output
            open_output(self, out, keep_frame=True)
            self.statusBar().showMessage(f"Relaxed scan finished – files in {wd}", 30000)

        w = StreamWorker(fn)
        w.setParent(self)
        w.frame.connect(step)
        w.done.connect(done)
        w.failed.connect(lambda e: (self.busy(False), self.a_stop.setEnabled(False), setattr(self, "anim", None),
                                    self.statusBar().showMessage("Scan stopped.") if not e else self.error(e)))
        self.worker = w
        self.anim = dict(done=False, cancel=w.cancel, frames=[])  # lets Stop / Esc cancel the scan
        self.busy(True, f"Relaxed scan with {method}: {points} points…")
        self.a_stop.setEnabled(True)
        w.start()

    def open_structure_list(self, add=False):
        from .structure_list import StructureList
        if getattr(self, "structure_list", None) is None:
            self.structure_list = StructureList(self)
            self.addDockWidget(Qt.RightDockWidgetArea, self.structure_list)
            p = getattr(self, "calc_panel", None)
            if p is not None and p.isVisible():
                self.tabifyDockWidget(p, self.structure_list)
        self.structure_list.show()
        self.structure_list.raise_()
        if add:
            self.structure_list.add_current()

    def ts_from_here(self):
        if not self.need_mol():
            return
        from .ts_window import single_conf
        self.open_ts()
        self.ts_win.optimize_guess(single_conf(self.mol, self.view.conf_id))

    def refine_all(self):
        if not self.need_mol():
            return
        method = self.ff() if core.is_xtb(self.ff()) else "GFN2-xTB"
        st = self.xtb_settings()
        if not st.path:
            return self.xtb_dialog()
        self.push_undo()
        mol = Chem.Mol(self.mol)

        def fn(progress, cancel):
            n = mol.GetNumConformers()
            ens, msgs = [], []
            for k, c in enumerate(list(mol.GetConformers())):
                if cancel.is_set():
                    raise core.Cancelled()
                progress(f"{method}: conformer {k + 1}/{n}…")
                r = core.xtb_optimize(mol, c.GetId(), method, st, cancel=cancel)
                core.apply_positions(mol, c.GetId(), r.final)
                ens.append(r.energy)
                if not r.converged:
                    msgs.append(f"#{k + 1} not converged")
            order = sorted(range(n), key=lambda i: ens[i])
            confs = [Chem.Conformer(mol.GetConformer(list(mol.GetConformers())[i].GetId())) for i in order]
            mol.RemoveAllConformers()
            for i, c in enumerate(confs):
                c.SetId(i)
                mol.AddConformer(c, assignId=False)
            return mol, [ens[i] for i in order], msgs

        def done(res):
            self.timer.stop()
            self.busy(False)
            self.a_stop.setEnabled(False)
            self.anim = None
            m, ens, msgs = res
            self.mol, self.energies, self.emeth = m, ens, [method] * len(ens)
            self.view.trace = None
            self.show_model(keep_view=True, conf=0)
            self.statusBar().showMessage(f"Refined {len(ens)} conformers with {method}; sorted by energy. "
                                         + " ".join(msgs))

        w = StreamWorker(fn)
        w.setParent(self)
        w.frame.connect(lambda m: isinstance(m, str) and self.statusBar().showMessage(m))
        w.done.connect(done)
        w.failed.connect(lambda e: (self.busy(False), self.a_stop.setEnabled(False),
                                    setattr(self, "anim", None),
                                    self.statusBar().showMessage("Stopped.") if "Cancelled" in e or not e
                                    else self.error(e)))
        self.worker = w
        self.anim = dict(done=False, cancel=w.cancel, frames=[])  # lets Stop cancel the batch
        self.busy(True, f"Refining conformers with {method}…")
        self.a_stop.setEnabled(True)
        w.start()

    # ------------------------------------------------------------------ 3D editing
    def _mode_changed(self, mode):
        (self.a_edit if mode == "edit" else self.a_rot).setChecked(True)
        bp = getattr(self, "builder_panel", None)
        if bp is not None:
            bp.place.blockSignals(True)
            bp.place.setChecked(mode == "build")
            bp.place.blockSignals(False)
            if mode == "build" and not self.builder_dock.isVisible():
                self.builder_dock.show()
            if mode == "build":
                self.statusBar().showMessage("Build: click an H to replace it with the piece, an atom to change "
                                             "its element, a bond to change its order, empty space for a new piece.")
        if mode == "edit":
            self.statusBar().showMessage(
                "Edit atoms: click / box-select atoms, drag to move (Alt = depth, Shift = rotate group), "
                "right-drag rotates the view. Ctrl+M minimizes from the edited geometry.")

    def _moveh(self, v):
        self.st.setValue("moveh", v)
        self.view.move_h = v

    def on_edit(self, moved):
        cid = self.view.conf_id
        self.view.trace = None
        ff = self.ff() if not core.is_xtb(self.ff()) else "MMFF94"
        try:
            e = core.single_point(self.mol, cid, ff)
        except Exception:  # noqa: BLE001
            e = float("nan")
        self.set_energy(cid, e, ff if not math.isnan(e) else "")
        self.update_info()
        warn = core.stereo_changes(self.source, self.mol, cid)
        if self.a_relax.isChecked():
            self.minimize(fixed_override=list(moved), push=False, animate=False)
            return
        self.statusBar().showMessage(
            f"Moved {len(moved)} atom(s)" + (f"  ·  E = {e:.2f} kcal/mol (not minimized)" if not math.isnan(e) else "")
            + "  ·  Ctrl+M: minimize from here" + (f"   ⚠ {warn}" if warn else ""))

    def select_all(self):
        if self.need_mol():
            self.view.sel = list(range(self.mol.GetNumAtoms()))
            self.view._emit_sel()

    def select_none(self):
        self.view.sel = []
        self.view._emit_sel()

    def select_molecule(self):
        if self.need_mol() and self.view.sel:
            out = []
            for a in self.view.sel:
                out += [x for x in self.view.select_fragment(a) if x not in out]
            self.view.sel = out
            self.view._emit_sel()

    def select_substituent(self):
        if not self.need_mol():
            return
        if len(self.view.sel) != 2:
            return self.error("Select exactly two bonded atoms: first the atom that stays, "
                              "then the atom whose group should be selected.")
        a, b = self.view.sel
        side = core.side_of_bond(self.mol, a, b)
        if not side:
            return self.error("Those atoms are not bonded, or the bond is in a ring.")
        self.view.sel = side
        self.view._emit_sel()
        self.statusBar().showMessage(f"Selected {len(side)} atoms - drag them (edit mode) or Shift-drag to rotate.")

    # ------------------------------------------------------------------ builder (GaussView-like)
    def _build_builder(self):
        from PySide6.QtWidgets import QDockWidget
        from .builder_panel import BuilderPanel
        self.builder_panel = BuilderPanel(self)
        d = QDockWidget("Builder", self)
        d.setObjectName("builder_dock")
        d.setWidget(self.builder_panel)
        d.setAllowedAreas(Qt.LeftDockWidgetArea | Qt.RightDockWidgetArea)
        self.addDockWidget(Qt.LeftDockWidgetArea, d)
        d.setMinimumWidth(250)
        d.hide()
        d.visibilityChanged.connect(lambda v: self.a_builder.setChecked(v))
        self.builder_dock = d
        self.view.buildClicked.connect(self._build_click)
        self.view.deletePressed.connect(self.builder_delete)
        self.view.build_piece = self.builder_panel.piece

    def toggle_builder(self, on=None):
        on = (not self.builder_dock.isVisible()) if on is None else bool(on)
        self.builder_dock.setVisible(on)
        if on and self.view.mode != "build":
            self.builder_panel.place.setChecked(True)
        elif not on and self.view.mode == "build":
            self.view.set_mode("rotate")

    def _sub(self):
        """The conformer being edited as a one-conformer molecule."""
        from . import builder as B
        return B.single_conf(self.mol, self.view.conf_id)

    def builder_apply(self, newmol, msg="", select=None, tidy=None, keep_view=True):
        """Show a structure made by the builder (topology changed): undo point, new source, energies reset."""
        from . import builder as B
        if tidy and self.builder_panel.tidy.isChecked():
            try:
                newmol = B.tidy(newmol, tidy)
            except Exception:  # noqa: BLE001
                pass
        if self.mol is not None:
            self.push_undo()
        else:
            keep_view = False
        self.mol = newmol
        src = core.without_ghosts(newmol)
        self.source = Chem.Mol(src)
        self.energies, self.emeth = [], []
        self.view.trace = None
        self.calc_meta = None
        self.show_model(keep_view=keep_view, conf=0)
        if select is not None:
            self.view.sel = [a for a in select if a < newmol.GetNumAtoms()]
            self.view._emit_sel()
        self.statusBar().showMessage(msg or "Changed.  Ctrl+Z undoes, Ctrl+M minimizes.", 8000)

    def _builder_error(self, ex):
        self.statusBar().showMessage(f"Builder: {ex}", 8000)
        QApplication.beep()

    def _build_click(self, ev):
        from . import builder as B
        from .builder_panel import combine, cycle_order, model_point
        piece = self.builder_panel.piece
        try:
            if self.mol is None:
                m, new = B.new_molecule(piece)
                return self.builder_apply(m, f"New {piece}. Click H atoms to grow it.", [], keep_view=False)
            sub = self._sub()
            a, bond = ev.get("atom"), ev.get("bond")
            if bond is not None:
                i, j = bond
                o = cycle_order(sub, i, j)
                m = B.set_bond(sub, i, j, o)
                return self.builder_apply(m, f"Bond {i + 1}–{j + 1}: {['', 'single', 'double', 'triple'][o]}.",
                                          tidy=None)
            if a is None:
                at = model_point(self.view, ev["pos"])
                part, _ = B.new_molecule(piece, at)
                m, new = combine(sub, part)
                return self.builder_apply(m, f"Placed {piece}.", [])
            atom = sub.GetAtomWithIdx(a)
            if B.is_element(piece) and atom.GetAtomicNum() > 1 and atom.GetSymbol() != piece:
                m = B.change_element(sub, [a], piece, self.builder_panel.cap.isChecked())
                moved = [a] + [n.GetIdx() for n in m.GetAtomWithIdx(a).GetNeighbors() if n.GetAtomicNum() == 1]
                return self.builder_apply(m, f"Atom {a + 1} is now {piece}.", [], tidy=moved)
            m, new = B.attach(sub, a, piece)
            self.builder_apply(m, f"Added {piece}.", [], tidy=new)
        except Exception as ex:  # noqa: BLE001
            traceback.print_exc()
            self._builder_error(ex)

    def _need_sel(self, n=None, lo=1):
        sel = list(self.view.sel)
        if self.mol is None or len(sel) < lo or (n is not None and len(sel) != n):
            want = f"{n}" if n else f"at least {lo}"
            self.statusBar().showMessage(f"Select {want} atom(s) first (click; Shift adds).", 6000)
            return None
        return sel

    def builder_element(self, sym):
        from . import builder as B
        sel = self._need_sel()
        if sel is None:
            return
        try:
            m = B.change_element(self._sub(), sel, sym, self.builder_panel.cap.isChecked())
            self.builder_apply(m, f"{len(sel)} atom(s) → {sym}.", sel, tidy=sel)
        except Exception as ex:  # noqa: BLE001
            self._builder_error(ex)

    def builder_attach(self, piece):
        from . import builder as B
        sel = self._need_sel(1)
        if sel is None:
            return
        try:
            m, new = B.attach(self._sub(), sel[0], piece)
            self.builder_apply(m, f"Added {piece}.", new, tidy=new)
        except Exception as ex:  # noqa: BLE001
            self._builder_error(ex)

    def builder_delete(self):
        from . import builder as B
        sel = self._need_sel()
        if sel is None:
            return
        try:
            if len(sel) == self.mol.GetNumAtoms():
                self.push_undo()
                self.mol, self.source = None, None
                self.view.set_molecule(None)
                return self.update_info()
            m = B.delete_atoms(self._sub(), sel, True, self.builder_panel.cap.isChecked())
            self.builder_apply(m, f"Deleted {len(sel)} atom(s).", [])
        except Exception as ex:  # noqa: BLE001
            self._builder_error(ex)

    def builder_add_h(self):
        from . import builder as B
        if not self.need_mol():
            return
        sub = self._sub()
        sel = [a for a in self.view.sel if sub.GetAtomWithIdx(a).GetAtomicNum() > 1]
        m = B.fix_hydrogens(sub, sel, remove_extra=False) if sel else B.add_hydrogens(sub)
        n = m.GetNumAtoms() - sub.GetNumAtoms()
        self.builder_apply(m, f"{n} hydrogen(s) added." if n else "No open valences.", [],
                           tidy=list(range(sub.GetNumAtoms(), m.GetNumAtoms())))

    def builder_bond(self, order):
        from . import builder as B
        sel = self._need_sel(2)
        if sel is None:
            return
        try:
            m = B.set_bond(self._sub(), sel[0], sel[1], order)
            name = {0: "broken", 1: "single", 1.5: "aromatic", 2: "double", 3: "triple"}[order]
            self.builder_apply(m, f"Bond {sel[0] + 1}–{sel[1] + 1}: {name}.", sel[:2])
        except Exception as ex:  # noqa: BLE001
            self._builder_error(ex)

    def builder_geometry(self):
        from .builder_panel import GeometryDialog
        if not self.need_mol():
            return
        sel = list(self.view.sel)
        if not 2 <= len(sel) <= 4:
            return self.error("Select 2 (bond), 3 (angle) or 4 (dihedral) atoms in order, then try again.")
        if self.anim is not None:
            return
        d = GeometryDialog(self, sel)
        d.setAttribute(Qt.WA_DeleteOnClose)
        d.show()

    def builder_atom_list(self):
        from .builder_panel import AtomList
        if getattr(self, "atom_list", None) is None:
            self.atom_list = AtomList(self)
        self.atom_list.show()
        self.atom_list.fill()
        self.atom_list.raise_()

    def set_frozen(self, atoms, on=True):
        from . import builder as B
        if not self.need_mol():
            return
        atoms = list(atoms)
        if not atoms:
            return self.statusBar().showMessage("Select the atoms to freeze first.", 6000)
        self.push_undo()
        for a in atoms:
            self.mol.GetAtomWithIdx(int(a)).SetIntProp("frozen", int(bool(on)))
        n = len(B.frozen(self.mol))
        self.view.update()
        self.statusBar().showMessage(f"{n} frozen atom(s) – held in Minimize, written as Gaussian freeze codes "
                                     "(-1) and ORCA %geom Constraints.", 8000)
        if getattr(self, "atom_list", None) is not None and self.atom_list.isVisible():
            self.atom_list.fill()

    def builder_mirror(self):
        from . import builder as B
        if not self.need_mol():
            return
        n = self.view.R.T @ np.array([0.0, 0.0, 1.0])     # the screen plane
        self.builder_apply(B.mirror(self._sub(), n), "Mirror image (the other enantiomer).", list(self.view.sel))

    def builder_invert(self):
        from . import builder as B
        if not self.need_mol():
            return
        c = self.view.sel[0] if len(self.view.sel) == 1 else None
        self.builder_apply(B.invert(self._sub(), c), "Inverted through " +
                           (f"atom {c + 1}." if c is not None else "the center."), list(self.view.sel))

    def builder_nics(self):
        from . import builder as B
        from .builder_panel import NicsDialog
        if not self.need_mol():
            return
        sub = self._sub()
        sel = [a for a in self.view.sel if sub.GetAtomWithIdx(a).GetAtomicNum() > 1]
        rings = []
        if len(sel) >= 3:
            o = B.ring_order(sub, sel)
            rings = [o] if o else [r for r in B.all_rings(sub) if set(r) <= set(sel)]
        if not rings:
            rings = B.all_rings(sub)
        if not rings:
            return self.error("No ring found. Select the atoms of a ring (or a macrocyclic path) first.")
        d = NicsDialog(self, rings)
        if not d.exec():
            return
        heights, both = d.heights()
        pts = []
        p = B.positions(sub)
        for k, r in enumerate(rings):
            for xyz, lab in B.nics_points(p, r, heights, both):
                pts.append((xyz, f"ring {k + 1} {lab}"))
        m, new = B.add_ghosts(sub, pts)
        self.builder_apply(m, f"{len(new)} NICS probe(s) added – now make an NMR input (Gaussian: Bq, ORCA: H: "
                              "ghost atoms).", new)

    def builder_remove_ghosts(self):
        from . import builder as B
        if self.need_mol():
            sub = self._sub()
            if not any(a.GetAtomicNum() == 0 for a in sub.GetAtoms()):
                return self.statusBar().showMessage("No NICS probes in this structure.", 5000)
            self.builder_apply(B.remove_ghosts(sub), "NICS probes removed.", [])

    def set_internal(self):
        if not self.need_mol():
            return
        sel = list(self.view.sel)
        if not 2 <= len(sel) <= 4:
            return self.error("Select 2 (distance), 3 (angle) or 4 (dihedral) atoms in order.\n"
                              "The part of the molecule on the side of the last atom is moved.")
        from rdkit.Chem import rdMolTransforms as T
        conf = self.mol.GetConformer(self.view.conf_id)
        if len(sel) == 2:
            cur, name, lo, hi, unit = T.GetBondLength(conf, *sel), "Distance", 0.5, 20.0, "Å"
        elif len(sel) == 3:
            cur, name, lo, hi, unit = T.GetAngleDeg(conf, *sel), "Angle", 1.0, 180.0, "°"
        else:
            cur, name, lo, hi, unit = T.GetDihedralDeg(conf, *sel), "Dihedral", -180.0, 180.0, "°"
        val, ok = QInputDialog.getDouble(self, f"Set {name.lower()}", f"{name} ({unit}):", cur, lo, hi, 2)
        if not ok:
            return
        self.push_undo()
        try:
            core.set_internal(self.mol, self.view.conf_id, sel, val)
        except Exception as ex:  # noqa: BLE001
            self.undo.pop()
            return self.error(f"Could not set {name.lower()}: {ex}\n"
                              "(For angles both bonds must exist; ring bonds can't be rotated.)")
        self.view.update()
        self.on_edit(sel)
        self.view._emit_sel()

    def conformer_search(self):
        if self.source is None:
            return self.need_mol()
        n, ok = QInputDialog.getInt(self, "Conformer search",
                                    "Number of ETKDG starting geometries\n(each is minimized; "
                                    "duplicates within 0.25 Å RMSD are pruned):", 30, 2, 2000)
        if not ok:
            return
        self.push_undo()
        def done(r):
            self._built(r)
            if core.is_xtb(self.ff()) and r.mol.GetNumConformers() > 1:
                if QMessageBox.question(self, APP, f"Conformer search used {r.forcefield}.\n"
                                        f"Refine all {r.mol.GetNumConformers()} conformers with "
                                        f"{self.ff()} and re-rank?") == QMessageBox.Yes:
                    self.refine_all()
        self.run(core.build_3d, done, f"Conformer search ({n} starts, {self.search_ff()})…",
                 self.source, self.search_ff(), n, self.seed, force_embed=True)

    # ------------------------------------------------------------------ output
    def copy_2d(self, mode):
        if not self.need_mol():
            return
        try:
            d = core.drawing_from_3d(self.mol, self.view.conf_id, self.view.R, mode,
                                     keep_h=self.a_keeph.isChecked(), cdx_bond_pt=self.cd_bond())
        except Exception as ex:  # noqa: BLE001
            traceback.print_exc()
            return self.error(str(ex))
        text = d.molblock if self.a_textmol.isChecked() else d.smiles
        where = clip.write_items(cdx=d.cdx if self.a_cdx.isChecked() else None,
                                 molfile=d.molblock, smiles=d.smiles, text=text)
        fmts = ("CDX + " if (d.cdx and self.a_cdx.isChecked()) else "") + "MOL + SMILES"
        msg = f"Copied {'current view' if mode == 'view' else 'clean 2D'} drawing to the {where} ({fmts})." \
              " Paste in ChemDraw / ReShiki."
        if d.warnings:
            msg += "   ⚠ " + " ".join(d.warnings)
        self.statusBar().showMessage(msg)

    def copy_3d(self, target):
        """Copy the current view as a drawing that keeps the 3D coordinates."""
        if not self.need_mol():
            return
        try:
            d = core.drawing_3d_from_view(self.mol, self.view.conf_id, self.view.R,
                                          keep_h=self.a_keeph.isChecked(),
                                          z_sign=-1.0 if self.a_zflip.isChecked() else 1.0,
                                          cdx_bond_pt=self.cd_bond())
        except Exception as ex:  # noqa: BLE001
            traceback.print_exc()
            return self.error(str(ex))
        text = d.molblock3d if self.a_textmol.isChecked() else d.smiles
        if target == "chemdraw" and self.a_cdx3d.isChecked() and d.cdx3d:
            clip.write_items(cdx=d.cdx3d, molfile=d.molblock3d_wedged, smiles=d.smiles, text=text)
            msg = ("Copied 3D structure for ChemDraw (CDX with 3D positions, like Chem3D). Paste in "
                   "ChemDraw - 3D rotation there keeps the geometry.")
        elif target == "chemdraw":
            # ChemDraw re-orients pasted 3D molfiles by itself. It reads its own CDX data first, so the
            # CDX of exactly this view (with wedges) fixes the orientation; the 3D molfile stays on the
            # clipboard for other programs.
            clip.write_items(cdx=d.cdx2d, molfile=d.molblock3d_wedged, smiles=d.smiles, text=text)
            msg = ("Copied for ChemDraw in exactly the current view (with wedges); a 3D molfile is "
                   "included for other programs.")
        else:
            # no CDX on purpose: ReShiki prefers CDX but keeps depth only from a 3D molfile
            clip.write_items(cdx=None, molfile=d.molblock3d, smiles=d.smiles, text=text)
            msg = ("Copied 3D structure for ReShiki (3D molfile, depth kept). Paste in ReShiki; its 3D "
                   "tool starts from this geometry.")
        if d.warnings:
            msg += "   ⚠ " + " ".join(d.warnings)
        self.statusBar().showMessage(msg)

    def copy_3d_mol(self):
        if not self.need_mol():
            return
        mb = core.molblock_3d(self.mol, self.view.conf_id)
        clip.write_items(molfile=mb, text=mb)
        self.statusBar().showMessage("Copied 3D molfile (with H).")

    def copy_image(self):
        if self.mol is not None:
            QApplication.clipboard().setImage(self.view.grab().toImage())
            self.statusBar().showMessage("Copied picture of the 3D view.")

    def orca(self):
        if not self.need_mol():
            return
        OrcaDialog(self, self.mol, self.view.conf_id, self.st,
                   core.formula_and_mass(self.mol)[0]).exec()

    def open_ts(self):
        from .ts_window import TSWindow
        if getattr(self, "ts_win", None) is None:
            self.ts_win = TSWindow(self)
        self.ts_win.show()
        self.ts_win.raise_()
        self.ts_win.activateWindow()

    def _toggle_gpu(self, on):
        MolView.use_gpu = bool(on)
        self.st.setValue("gpu", bool(on))
        for w in QApplication.topLevelWidgets():
            for v in w.findChildren(MolView):
                v.update()
        if on:
            from . import gpu
            if gpu.Renderer.get() is None:
                self.statusBar().showMessage("OpenGL is not available on this computer – using the standard "
                                             f"drawing ({getattr(gpu.Renderer, 'error', '')}).", 15000)

    def _bond_edit(self, what):
        v = self.view
        if v.mol is None:
            return
        if what == "reset":
            return v.reset_bonds()
        sel = list(v.sel)
        if what == "hide":
            if len(sel) < 2 or not v.hide_bonds(sel):
                self.statusBar().showMessage("Click a bond first (or select the two atoms it joins).", 6000)
        elif len(sel) != 2:
            self.statusBar().showMessage("Select exactly two atoms (click them) to draw a bond between them.", 6000)
        elif not v.add_bond(*sel):
            self.statusBar().showMessage("These two atoms are already bonded.", 4000)

    def _set_view_opt(self, name, on):
        setattr(self.view, name, bool(on))
        self.st.setValue(name, bool(on))
        self.view.update()

    def _multi_xyz(self, path):
        try:
            with open(path, encoding="utf-8", errors="replace") as fh:
                n = int(fh.readline().split()[0])
                for _ in range(n + 1):
                    fh.readline()
                rest = fh.readline().strip()
            return bool(rest) and rest.split()[0].isdigit()
        except Exception:  # noqa: BLE001
            return False

    def open_calc_file(self, path, kind):
        """Gaussian / ORCA inputs, Turbomole coord, multi-frame xyz (trajectories, conformers)."""
        from . import readers, qcout
        from .calc_panel import open_result
        try:
            from . import busy
            st, _ = busy.run(self, path, lambda p: readers.read(path))
            xyz = st.xyz()
            m = core.mol_from_xyz(xyz, charge=st.charge)
            if m is None:
                raise ValueError("The atoms could not be read.")
        except Exception as ex:  # noqa: BLE001
            return self.error(f"Could not read {os.path.basename(path)}:\n{ex}")
        self.calc_meta = {"route": st.method, "charge": st.charge, "mult": st.mult, "source": path,
                          "program": st.program}
        if len(st.frames) > 1:                    # trajectory / conformer ensemble → step viewer
            r = qcout.QCResult(path, "XYZ", version=f"{len(st.frames)} frames", symbols=st.symbols,
                               charge=st.charge, mult=st.mult, normal=True, method=st.title)
            r.frames = [qcout.Frame(np.asarray(f), e) for f, e in zip(st.frames, st.energies)]
            return open_result(self, r, m)
        self.accept_structure(m, os.path.basename(path), keep_coords=True)
        info = " · ".join(x for x in (st.program, st.method[:80], f"charge {st.charge}, mult. {st.mult}",
                                      "; ".join(st.notes)) if x)
        self.statusBar().showMessage(f"{os.path.basename(path)}: {info}", 20000)

    def save_picture(self):
        if not self.need_mol():
            return
        from . import picture
        picture.picture_dialog(self, self.view, self.st, getattr(self, "name_hint", "molecule"))

    def open_eddb(self):
        from .eddb import open_eddb
        return open_eddb(self)

    def homa(self):
        from .builder_panel import homa_report
        if self.need_mol():
            homa_report(self)

    def open_nci(self):
        from .nci import open_nci
        return open_nci(self)

    def open_hostguest(self):
        from .hostguest import open_hostguest
        return open_hostguest(self)

    def open_diradical(self, path=None):
        from .diradical import open_diradical
        if not isinstance(path, str):
            path = None
        last = getattr(self, "last_opened", "") or ""
        if path is None and last.lower().endswith((".fchk", ".fch", ".molden", ".molden.input", ".out", ".log")):
            path = last
        return open_diradical(self, path)

    def open_defaults(self, tab=0):
        from .defaults import open_defaults
        return open_defaults(self, tab if isinstance(tab, int) else 0)

    def open_remote(self, job=None, tab=None):
        from .remote_window import open_remote
        return open_remote(self, job, tab)

    def open_cluster(self, take_structure=False):
        from .cluster_window import open_cluster
        open_cluster(self, take_structure is True)

    def open_strain(self):
        from .strain_panel import open_strain
        open_strain(self)

    def open_orca_json(self, path):
        """ORCA .json (orca_2json): orbitals are read from the .molden.input of the same job (same MOs, made
        by orca_2mkl); without it the geometry is shown."""
        base = path[:-5]
        for b in (base, base.rsplit(".", 1)[0]):            # NAME.json, NAME.property.json
            for ext in (".molden.input", ".molden"):
                if os.path.isfile(b + ext):
                    self.statusBar().showMessage(f"{os.path.basename(path)}: orbitals read from "
                                                 f"{os.path.basename(b + ext)} (same job).", 15000)
                    from .surface_panel import open_volume
                    return open_volume(self, b + ext)
        import json as _json
        from .surface_panel import mol_from_numbers
        from . import volume as V
        try:
            with open(path, encoding="utf-8") as fh:
                d = _json.load(fh)
            m = d.get("Molecule", d)
            atoms = m.get("Atoms") or []
            nums = [int(a.get("ElementNumber") or V.SYMBOLS.index(str(a.get("ElementLabel")).capitalize()))
                    for a in atoms]
            xyz = np.array([a["Coords"] for a in atoms], float)
            if not str(m.get("CoordinateUnits", "Bohrs")).lower().startswith("bohr"):
                xyz = xyz / V.BOHR
            if not nums:
                raise ValueError("no atoms in the file")
            mol = mol_from_numbers(nums, xyz, int(m.get("Charge", 0) or 0))
        except Exception as ex:  # noqa: BLE001
            return self.error(f"{os.path.basename(path)} is not an ORCA .json with a molecule ({ex}).\n\n"
                              "For orbitals drop the .molden.input of the job (or the .out).")
        self.load_external_3d(mol, os.path.basename(path))
        self.statusBar().showMessage(f"{os.path.basename(path)}: geometry only – for orbitals open "
                                     f"{os.path.basename(base)}.molden.input (made with every ORCA job).", 20000)

    def load_external_3d(self, mol, origin, energy_eh=None, method="", charge=None, mult=None):
        """Show a ready 3D structure (e.g. a TS) as it is – no sanitizing, no rebuilding. With energy_eh the
        energy (and its method, charge, multiplicity) comes along – shown and used by the structure list."""
        self.push_undo()
        self.source = None
        has_e = energy_eh is not None and not math.isnan(energy_eh)
        self.mol = mol
        self.energies = [energy_eh * core.KCAL_PER_EH] * mol.GetNumConformers() if has_e else []
        self.emeth = [method or "energy from file (Eh)"] * mol.GetNumConformers() if has_e else []
        self.ext_spin = (mol, charge, mult) if has_e and charge is not None else None
        self.loaded_name = (mol, origin)
        self.view.trace = None
        self.show_model()
        self.statusBar().showMessage(f"Loaded {origin}" + (f" – E = {energy_eh:.8f} Eh ({self.emeth[0]})."
                                                           if has_e else "."))

    def gaussian(self):
        if not self.need_mol():
            return
        GaussianDialog(self, self.mol, self.view.conf_id, self.st,
                       core.formula_and_mass(self.mol)[0]).exec()

    def copy_orca_quick(self):
        if not self.need_mol():
            return
        ch, mu = core.default_charge_mult(self.mol)
        clip.write_text(core.orca_input(
            self.mol, self.view.conf_id, self.st.value("orca/keywords", core.ORCA_PRESETS[0][1]),
            ch, mu, int(self.st.value("orca/nprocs", 4)), int(self.st.value("orca/maxcore", 2000)),
            self.st.value("orca/extra", "")))
        self.statusBar().showMessage(f"Copied ORCA input (charge {ch}, multiplicity {mu}).")

    def save_3d(self):
        if not self.need_mol():
            return
        last = self.st.value("lastdir", os.path.expanduser("~"))
        name = os.path.join(last, core.formula_and_mass(self.mol)[0])
        path, flt = QFileDialog.getSaveFileName(
            self, "Save 3D coordinates", name,
            "XYZ (*.xyz);;MOL (*.mol);;SDF – all conformers (*.sdf);;PDB (*.pdb);;ORCA input (*.inp);;"
            "Gaussian input (*.gjf *.com)")
        if not path:
            return
        self.st.setValue("lastdir", os.path.dirname(path))
        ext = os.path.splitext(path)[1].lower()
        if not ext:
            ext = {"XYZ": ".xyz", "MOL": ".mol", "SDF": ".sdf", "PDB": ".pdb", "ORCA": ".inp",
                   "Gaussian": ".gjf"}[flt.split()[0]]
            path += ext
        cid = self.view.conf_id
        try:
            if ext == ".xyz":
                self._ensure_e()
                e, m = self.energies[cid], self.emeth[cid]
                comment = f"{core.formula_and_mass(self.mol)[0]}" + \
                          (f"  {m} E={core.format_energy(e, m)}" if m and not math.isnan(e) else "")
                txt = core.xyz_block(self.mol, cid, comment)
            elif ext == ".mol":
                txt = core.molblock_3d(self.mol, cid)
            elif ext == ".sdf":
                self._ensure_e()
                core.write_sdf(path, self.mol, self.energies, ",".join(sorted(set(m for m in self.emeth if m))))
                txt = None
            elif ext == ".pdb":
                txt = Chem.MolToPDBBlock(self.mol, confId=cid)
            elif ext == ".inp":
                ch, mu = core.default_charge_mult(self.mol)
                txt = core.orca_input(self.mol, cid, self.st.value("orca/keywords", core.ORCA_PRESETS[0][1]),
                                      ch, mu, int(self.st.value("orca/nprocs", 4)),
                                      int(self.st.value("orca/maxcore", 2000)), self.st.value("orca/extra", ""))
            elif ext in (".gjf", ".com"):
                ch, mu = core.default_charge_mult(self.mol)
                txt = core.gaussian_input(
                    self.mol, cid, self.st.value("g16/route", core.GAUSSIAN_PRESETS[0][1]), ch, mu,
                    int(self.st.value("g16/nprocs", 4)), self.st.value("g16/mem", "4GB"),
                    os.path.splitext(os.path.basename(path))[0] + ".chk"
                    if self.st.value("g16/chk", True, type=bool) else "",
                    "", self.st.value("g16/extra", ""))
            else:
                return self.error("Unknown extension " + ext)
            if txt is not None:
                with open(path, "w", newline="\n") as fh:
                    fh.write(txt)
            self.statusBar().showMessage("Saved " + path)
        except Exception as ex:  # noqa: BLE001
            self.error(str(ex))

    # ------------------------------------------------------------------ view
    def login_history(self):
        """When did Mol3D Bridge log in to the cluster? (Compare with the times of Duo requests.)"""
        path = os.path.join(user_data_dir(), "cluster_logins.log")
        rows = []
        try:
            with open(path, encoding="utf-8", errors="replace") as fh:
                rows = [l.rstrip() for l in fh]
        except OSError:
            pass
        text = "\n".join(rows[-300:]) or "No cluster login recorded yet."
        d = QDialog(self)
        d.setWindowTitle("Cluster login history")
        d.resize(760, 460)
        v = QVBoxLayout(d)
        v.addWidget(QLabel("Every login of Mol3D Bridge is listed here with its time. Mol3D Bridge only logs in "
                           "when you click (double-click a host / Connect) and never again by itself after the "
                           "connection is closed.\nA Duo request at a time that is not listed here came from "
                           "another program (e.g. Termius, MobaXterm, VS Code, WinSCP) or another computer."))
        t = QPlainTextEdit(text)
        t.setReadOnly(True)
        t.setFont(QFont("Consolas" if sys.platform == "win32" else "Monospace", 9))
        v.addWidget(t, 1)
        bb = QDialogButtonBox(QDialogButtonBox.Close)
        bb.rejected.connect(d.reject)
        v.addWidget(bb)
        t.moveCursor(QTextCursor.MoveOperation.End)
        d.exec()

    def forget_passwords(self):
        from . import passwords
        names = passwords.accounts()
        if not names:
            return QMessageBox.information(self, "Cluster passwords", "No cluster password is remembered.")
        if QMessageBox.question(self, "Cluster passwords", "Forget the remembered password for:\n\n  " +
                                "\n  ".join(names) + "\n\nThe next login asks again.") == QMessageBox.Yes:
            passwords.forget_all()
            self.statusBar().showMessage(f"Forgot {len(names)} remembered password(s).", 6000)

    def set_style(self, s_):
        self.view.style = s_; self.view.look["style"] = s_; self.view.update()

    def _look_changed(self):
        if hasattr(self, "a_orders"):
            self.a_orders.blockSignals(True)
            self.a_orders.setChecked(bool(self.view.look.get("orders", True)))
            self.a_orders.blockSignals(False)
        a = self._style_actions.get(self.view.style)
        if a is not None:
            a.setChecked(True)

    def set_labels(self, k):
        self.view.set_label_mode(k)

    def toggle_numbers(self):
        v = self.view
        v.set_label_mode("hetero" if v.labels in ("index", "symindex") else "symindex")

    def _label_button_text(self):
        v = self.view
        if v.labels in ("index", "symindex"):
            t = "# ORCA (0…)" if v.index_base == 0 else "# Gaussian (1…)"
        else:
            t = "# Labels"
        self.b_labels.setText(t + " ▾")

    def toggle_h(self, v):
        self.view.show_h = v; self.view.update()

    def toggle_dark(self, v):
        self.view.dark = v; self.view.update()

    def best_view(self):
        if self.mol is not None:
            self.view.R = core.best_view_rotation(self.mol, self.view.conf_id)
            self.view.update()

    def reset_zoom(self):
        self.view.zoom, self.view.pan = 1.0, QPointF(0, 0)
        self.view.update()

    def about(self):
        import rdkit
        from PySide6 import __version__ as pyside_version
        xtb = self.xtb_settings().path or "not installed"
        QMessageBox.about(self, f"About {APP}", (
            f"<h3>{APP} {__version__}</h3><p>© 2026 Takuma Miyamura · MIT license</p>"
            "<p>A Chem3D-style 3D companion for ChemDraw and ReShiki: paste a drawing, build and "
            "pre-optimize it in 3D (MMFF94 / UFF / GFN2-xTB / GFN-FF), adjust it by hand, and copy it "
            "back as a 2D or rotatable 3D structure, or write ORCA / Gaussian inputs.</p>"
            f"<p>RDKit {rdkit.__version__} · Qt for Python {pyside_version} · "
            f"Python {sys.version.split()[0]}<br>xtb: {xtb}</p>"
            "<p>Please cite RDKit (rdkit.org) and, when using xtb, Bannwarth, Ehlert, Grimme, "
            "<i>J. Chem. Theory Comput.</i> 2019, 15, 1652.</p>"
            "<p>Third-party licenses: THIRD_PARTY_NOTICES.md and the licenses folder in the "
            "installation folder. ChemDraw and Chem3D are trademarks of Revvity, Inc.; Mol3D Bridge is "
            "not affiliated with or endorsed by Revvity.</p>"))

    def help(self):
        QMessageBox.information(self, APP, __doc__.strip() + (
            "\n\nChemDraw ▸ here: select the structure in ChemDraw or ReShiki and Copy, then Ctrl+V here."
            "\nHere ▸ ChemDraw: rotate the model to the view you like, Ctrl+C, then paste in ChemDraw/ReShiki."
            "\n\nIf ChemDraw's normal copy can't be read, use ChemDraw ▸ Edit ▸ Copy As ▸ MOL Text."))


def _zip_has_strain(path):
    import zipfile
    try:
        with zipfile.ZipFile(path) as z:
            return any(n.endswith("total_force.txt") for n in z.namelist())
    except (OSError, zipfile.BadZipFile):
        return False


def app_icon():
    for name in ("icon.png", "icon_256.png"):
        path = os.path.join(RES, name)
        if os.path.exists(path):
            return QIcon(path)
    return _drawn_icon()


def _drawn_icon():
    pm = QPixmap(64, 64); pm.fill(Qt.transparent)
    p = QPainter(pm); p.setRenderHint(QPainter.Antialiasing)
    for (x, y, c) in ((20, 40, (125, 125, 125)), (44, 40, (240, 20, 20)), (32, 18, (48, 80, 248))):
        g = QRadialGradient(QPointF(x - 4, y - 4), 16)
        g.setColorAt(0, QColor(*c).lighter(170)); g.setColorAt(1, QColor(*c).darker(200))
        p.setBrush(g); p.setPen(Qt.NoPen); p.drawEllipse(QPointF(x, y), 12, 12)
    p.end()
    return QIcon(pm)


def _setup_logging():
    """Windowed builds have no console: send output and crashes to a log file."""
    import logging
    log_path = os.path.join(user_data_dir(), "mol3d_bridge.log")
    if sys.stderr is None or sys.stdout is None or getattr(sys, "frozen", False):
        fh = open(log_path, "a", encoding="utf-8", buffering=1)
        sys.stdout = sys.stdout or fh
        sys.stderr = fh
    logging.basicConfig(level=logging.INFO, stream=sys.stderr,
                        format="%(asctime)s %(levelname)s %(message)s")

    def hook(kind, value, tb):
        text = "".join(traceback.format_exception(kind, value, tb))
        try:
            sys.stderr.write(text)
        except Exception:  # noqa: BLE001
            pass
        app = QApplication.instance()
        if app is not None:
            QMessageBox.critical(None, APP, "An unexpected error occurred. Your structure is still "
                                 f"open.\n\n{value}\n\nDetails were written to:\n{log_path}")
    sys.excepthook = hook
    return log_path


def _isolated_settings():
    """The self-test uses its own empty settings file: your saved settings (routes, templates, cluster logins …)
    can neither make it fail nor be changed by it."""
    import tempfile
    import PySide6.QtCore as QC
    path = os.path.join(tempfile.mkdtemp(prefix="mol3d_selftest_"), "settings.ini")
    real = QC.QSettings

    class _SelftestSettings(real):
        def __init__(self, *a, **k):
            super().__init__(path, real.IniFormat)

    QC.QSettings = _SelftestSettings
    for name, mod in list(sys.modules.items()):
        if name.startswith("mol3d_bridge") and getattr(mod, "QSettings", None) is real:
            mod.QSettings = _SelftestSettings
    return path


def selftest() -> int:
    """Headless check used by the build pipeline: chemistry, clipboard formats, GUI start-up."""
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    app = QApplication.instance() or QApplication(sys.argv[:1])
    _isolated_settings()
    m = core.parse_text("C[C@H](N)C(=O)O")
    r = core.build_3d(m)
    ff = core.ff_trajectory(r.mol, 0, "MMFF94")
    core.apply_positions(r.mol, 0, ff.final)
    d2 = core.drawing_from_3d(r.mol, 0, np.eye(3))
    d3 = core.drawing_3d_from_view(r.mol, 0, np.eye(3))
    assert d2.smiles == Chem.MolToSmiles(m), "2D round trip"
    assert d3.molblock3d and (d3.cdx3d or not core.HAS_CDX), "3D copy"
    from .api import Molecule3D
    api_m = Molecule3D.from_smiles("C[C@H](N)C(=O)O")
    api_m.minimize("MMFF94")
    assert api_m.stereo_ok() and "* xyz" in api_m.orca_input(), "Python API"
    core.orca_input(r.mol, 0)
    core.gaussian_input(r.mol, 0)
    from . import ts as tsmod
    mp = tsmod.map_atoms(core.build_3d(Chem.MolFromSmiles("C=CO"), None).mol,
                         core.build_3d(Chem.MolFromSmiles("O=CC"), None).mol)
    assert len(mp.broken) + len(mp.formed) == 2, "TS atom mapping"
    w = Main()
    w.show()
    w.open_ts()
    app.processEvents()
    w.ts_win.close()
    w.open_cluster()                       # StrainViz on the cluster: window + SSH libraries
    app.processEvents()
    import paramiko
    paramiko.Ed25519Key.from_private_key  # noqa: B018  (nacl/bcrypt/cryptography bundled)
    paramiko.RSAKey.generate(1024)
    from . import cluster
    assert cluster.parse_log("[x] a protons optimized\n", 1)["protons"] == 1, "StrainViz log"
    w.cluster_win.close()
    from . import qcout
    from . import picture
    w.accept_structure(Chem.MolFromSmiles("CC(=O)O"), "selftest")
    w.view.set_molecule(core.build_3d(Chem.MolFromSmiles("CC(=O)O"), None).mol)
    img = picture.image(w.view, picture._options(w.view), 400)
    assert img.width() == 400 and img.height() > 50, "picture export"
    from . import volume as vol
    h2 = vol.Wavefunction([1, 1], np.array([[0, 0, -0.7], [0, 0, 0.7]]),
                          [vol.Shell(0, 0, False, np.array([1.0]), np.array([1.0]), np.array([0, 0, -0.7])),
                           vol.Shell(1, 0, False, np.array([1.0]), np.array([1.0]), np.array([0, 0, 0.7]))],
                          2, np.array([[0.6, 0.6]]), np.array([-0.5]), n_alpha=1, n_beta=1)
    g_, _ = vol.auto_grid(h2.coords, spacing=0.3)
    psi = vol.Evaluator(h2).fields(g_, [("s", "mo", h2.mo_a[0])])["s"]
    assert len(vol.isosurface(psi, g_, 0.05)[0]) > 50, "isosurface"
    try:
        from . import tddft_export  # noqa: F401  (openpyxl bundled)
    except ImportError as ex:
        raise AssertionError(f"openpyxl missing: {ex}")
    from . import fragments as fr
    cp = core.build_3d(Chem.MolFromSmiles("c1ccc(cc1)c1ccccc1"), None).mol
    assert len(fr.symmetric_copies(cp, fr.complete_deletion(cp, [0, 1, 2, 3, 4, 5]))) == 2, "fragments"
    assert abs(qcout.spectrum([qcout.ExcitedState(1, 4.0, f=0.5)], "f", [310.0], 0.4)[0]) > 0, "spectra"
    from . import calcjobs, terminal
    terminal._stream(terminal._screen_class()(80, 24, lambda b: None)).feed(b"\x1b[1;31mok\x1b[0m\x1b[3b")
    assert "%pal nprocs 8 end" in calcjobs.fit_input("! HF\n* xyz 0 1\nH 0 0 0\nH 0 0 .7\n*\n", "ORCA", "x", 8,
                                                     "16gb")[0], "job inputs (pyte, calcjobs)"
    w.open_remote()
    for t_ in ("terminal", "files", "jobs"):     # Cluster menu / calculations bar
        w.open_remote(tab=t_)
    assert w.calcbar.isVisible() or not w.isVisible()
    app.processEvents()
    w.remote_win.close()
    from . import eddb, inputs as inp
    assert eddb.command("runEDDB", "x.fchk", "pathway", [1, 2, 3], True)[3:5] == ["-p", "1-2-3-1"], "EDDB"
    w.accept_structure(Chem.MolFromSmiles("OCC=O"), "selftest")
    for job, _ in inp.JOBS:
        for prog in ("Gaussian", "ORCA"):
            if job in inp.ONLY and prog not in inp.ONLY[job]:
                continue
            o = {"scan_atoms": "1 2"} if job == "scan" else {}
            inp.build(prog, job, inp.METHODS[prog][0], "SMD", "water", o, ["O", "C", "C", "O"],
                      np.eye(4, 3), 1)
    d = GaussianDialog(w, w.mol, 0, w.st)
    assert re.search(r"(?mi)^#", d.preview.toPlainText()), "input window"
    d.close()
    w.view.sel = [0, 1]
    assert w.view.hide_bonds([0, 1]) == 1 and w.view.add_bond(0, 1), "display bonds"
    from . import builder as B, defaults as dfl
    bz = B.new_molecule("Benzene")[0]
    h = next(x.GetIdx() for x in bz.GetAtoms() if x.GetAtomicNum() == 1)
    tol = B.attach(bz, h, "Methyl")[0]
    ring_c = next(x.GetIdx() for x in tol.GetAtoms() if x.GetIsAromatic() and x.GetTotalNumHs(True) == 1)
    assert "n" in Chem.MolToSmiles(Chem.RemoveHs(B.change_element(tol, [ring_c], "N"))), "builder"
    w.builder_apply(tol, "selftest", [])
    w.view.sel = [0, 1]
    w.builder_bond(1)
    assert w.mol.GetNumAtoms() > 12 and "-1" in core.gaussian_input(B.set_frozen(w.mol, [0]), 0, "#p hf"), \
        "builder / freeze"
    from . import diradical as drd, hostguest as hg
    assert abs(drd.yamaguchi(1.2, 0.8) - (1 - 0.4 / 1.04)) < 1e-9, "diradical"
    cplx, hh, gg = hg.place_guest(bz, B.new_molecule("Methane")[0])
    assert hg.host_guest(cplx) == (hh, gg) and "counterpoise=2" in hg.gaussian_cp_input(cplx, hh, gg, "hf/sto-3g"), \
        "host-guest"
    from . import guide as gd, nci as nc
    assert all(gd.html_for(k) for k in gd.GUIDE), "guide"
    rr = np.zeros((9, 9, 9)) + 0.01
    sx, sl = nc.analyse(rr, vol.Grid(np.zeros(3), np.eye(3) * 0.2, rr.shape))
    assert sx.shape == rr.shape, "NCI"
    dd = dfl.DefaultsDialog(w, w.st)
    assert dd.check(dd.values()) == "", "defaults window"
    dd.close()

    w.close()
    msg = (f"{APP} {__version__} selftest OK  (RDKit CDX support: {core.HAS_CDX}, "
           f"xtb: {w.xtb_settings().path or 'none'})")
    xtb = w.xtb_settings()
    if xtb.path:
        r2 = core.xtb_optimize(r.mol, 0, "GFN2-xTB", xtb)
        msg += f"\n  GFN2-xTB check: {core.format_energy(r2.energy, 'GFN2-xTB')}"
    out = os.environ.get("MOL3D_SELFTEST_OUT")
    if out:
        with open(out, "w") as fh:
            fh.write(msg + "\n")
    if sys.stdout is not None:
        print(msg)
    return 0


def main():
    if "--selftest" in sys.argv:
        sys.exit(selftest())
    if sys.platform.startswith("win"):
        try:  # own taskbar icon/group instead of python.exe
            import ctypes
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(APP_ID)
        except Exception:  # noqa: BLE001
            pass
    app = QApplication(sys.argv)
    app.setStyle("Fusion")
    from . import fit
    fit.install(app)                 # every window fits on small (laptop) screens
    app.setApplicationName("Mol3D Bridge")
    app.setOrganizationName("Mol3DBridge")
    app.setApplicationVersion(__version__)
    _setup_logging()
    app.setWindowIcon(app_icon())
    w = Main()
    w.show()
    files = [a for a in sys.argv[1:] if os.path.exists(a)]
    if files:
        w.load_path(files[0])
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
