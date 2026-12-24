"""Animate a series of structures (rows of the structure list, scan points …) as one smooth movie.

- atom numbers are matched to the first structure (graph isomorphism, the permutation with the lowest RMSD),
- every structure is aligned: fit on all atoms, on three chosen atoms (atom 1 at the origin, atom 2 on +x,
  atom 3 in the xy plane), or not at all,
- smooth (Catmull-Rom spline, eased) or linear in-between frames, speed in seconds per step,
- loop / back and forth / once; export as multi-frame .xyz (structures only or all frames) or animated GIF.
Bonds present in every structure are drawn normally; bonds that form or break along the way are dashed.
"""
from __future__ import annotations

import math

import numpy as np
from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QFormLayout, QGroupBox,
                               QHBoxLayout, QLabel, QListWidget, QMainWindow, QPushButton, QSlider, QSpinBox,
                               QSplitter, QVBoxLayout, QWidget)
from rdkit import Chem

from . import core

FPS = 30


# ---------------------------------------------------------------------------------------------- geometry
def kabsch(P, Q, idx=None):
    """Rotation R and translation t with P @ R.T + t ≈ Q (least squares over the atoms idx)."""
    idx = np.arange(len(P)) if idx is None else np.asarray(idx)
    p, q = P[idx], Q[idx]
    pc, qc = p.mean(0), q.mean(0)
    H = (p - pc).T @ (q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)) or 1.0
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - pc @ R.T


def fit(P, Q, idx=None):
    R, t = kabsch(P, Q, idx)
    return P @ R.T + t


def rmsd_fit(P, Q):
    return float(np.sqrt(((fit(P, Q) - Q) ** 2).sum(1).mean()))


def axis_frame(P, a, b, c):
    """Coordinates in the frame of three atoms: a at the origin, b on +x, c in the xy plane (y > 0)."""
    x = P[b] - P[a]
    x /= np.linalg.norm(x) or 1.0
    v = P[c] - P[a]
    z = np.cross(x, v)
    nz = np.linalg.norm(z)
    if nz < 1e-8:                                  # collinear: any perpendicular
        z = np.cross(x, [0, 0, 1.0]) if abs(x[2]) < 0.9 else np.cross(x, [0, 1.0, 0])
        nz = np.linalg.norm(z)
    z /= nz
    y = np.cross(z, x)
    return (P - P[a]) @ np.array([x, y, z]).T


def _skeleton(m):
    s = Chem.RWMol(m)
    for a in s.GetAtoms():
        a.SetIsAromatic(False)
        a.SetFormalCharge(0)
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(0)
    for b in s.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    s.UpdatePropertyCache(strict=False)
    return s


def match_atoms(ref, mol, max_matches=3000):
    """perm with mol-atom perm[i] ↔ ref-atom i: same connectivity (bond orders ignored), lowest RMSD after
    fitting. Identity if the numbering already fits or the bonding differs. Returns (perm, changed, note)."""
    n = ref.GetNumAtoms()
    P, Q = mol.GetConformer().GetPositions(), ref.GetConformer().GetPositions()
    ident = list(range(n))
    same_el = [a.GetAtomicNum() for a in ref.GetAtoms()] == [a.GetAtomicNum() for a in mol.GetAtoms()]
    if same_el and bonds_of(ref) == bonds_of(mol):
        return ident, False, ""            # numbering already consistent: keep it (a real rotation stays real)
    if same_el:
        best, best_r = ident, rmsd_fit(P, Q)
    else:
        best, best_r = None, math.inf
    try:
        matches = _skeleton(mol).GetSubstructMatches(_skeleton(ref), uniquify=False, useChirality=False,
                                                     maxMatches=max_matches)
    except Exception:  # noqa: BLE001
        matches = ()
    for mt in matches:
        if len(mt) != n:
            continue
        r = rmsd_fit(P[list(mt)], Q)
        if r < best_r - 1e-6:
            best, best_r = list(mt), r
    if best is None:
        return ident, False, "different elements / order and different bonding – could not match"
    return best, best != ident, ("" if matches else "bonding differs – numbering kept")


def bonds_of(mol, perm=None):
    inv = None
    if perm is not None:
        inv = {m: i for i, m in enumerate(perm)}
    out = set()
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if inv is not None:
            i, j = inv[i], inv[j]
        out.add((min(i, j), max(i, j)))
    return out


def catmull_rom(F, s):
    """Point at path parameter s (0 … n-1) through the frames F (n, N, 3), centripetal-free uniform spline."""
    n = len(F)
    i = min(int(math.floor(s)), n - 2)
    u = s - i
    p0, p1, p2, p3 = F[max(i - 1, 0)], F[i], F[i + 1], F[min(i + 2, n - 1)]
    u2, u3 = u * u, u * u * u
    return 0.5 * ((2 * p1) + (-p0 + p2) * u + (2 * p0 - 5 * p1 + 4 * p2 - p3) * u2 + (-p0 + 3 * p1 - 3 * p2 + p3) * u3)


def ease(u):
    return u * u * (3 - 2 * u)


def path_point(F, s, smooth=True):
    n = len(F)
    if n == 1:
        return F[0]
    s = min(max(s, 0.0), n - 1.0)
    i = min(int(math.floor(s)), n - 2)
    u = s - i
    if smooth:
        return catmull_rom(F, i + ease(u))
    return F[i] * (1 - u) + F[i + 1] * u


def prepare(items, renumber=True, align="all", atoms3=None):
    """items: [(name, mol, e_kcal, method)] → dict(frames (n, N, 3), base mol, dashed bonds, notes)."""
    ref = items[0][1]
    n_at = ref.GetNumAtoms()
    notes = []
    form0 = core.formula_and_mass(ref)[0]
    frames, bsets = [], []
    for k, (name, mol, _e, _m) in enumerate(items):
        if mol.GetNumAtoms() != n_at or core.formula_and_mass(mol)[0] != form0:
            raise ValueError(f"“{name}” is a different molecule ({core.formula_and_mass(mol)[0]} vs {form0}) – "
                             "only structures of one molecule can be animated.")
        perm = list(range(n_at))
        if renumber and k > 0:
            perm, changed, note = match_atoms(ref, mol)
            if changed:
                notes.append(f"{name}: atom numbers matched to the first structure")
            elif note:
                notes.append(f"{name}: {note}")
        P = mol.GetConformer().GetPositions()[perm]
        frames.append(P)
        bsets.append(bonds_of(mol, perm))
    F = np.array(frames, float)
    if align == "three" and atoms3 and len(atoms3) == 3:
        F = np.array([axis_frame(P, *atoms3) for P in F])
    elif align == "all":
        heavy = [i for i, a in enumerate(ref.GetAtoms()) if a.GetAtomicNum() > 1] or None
        out = [F[0] - F[0].mean(0)]
        for P in F[1:]:
            out.append(fit(P, out[-1], heavy))           # chain: each onto the previous (no flips)
        F = np.array(out)
    common = set.intersection(*bsets)
    dashed = sorted(set.union(*bsets) - common)
    base = Chem.RWMol(ref)
    for b in list(base.GetBonds()):
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if (min(i, j), max(i, j)) not in common:
            base.RemoveBond(i, j)
    base = base.GetMol()
    try:
        base.UpdatePropertyCache(strict=False)
    except Exception:  # noqa: BLE001
        pass
    return dict(frames=F, mol=base, dashed=dashed, notes=notes)


def xyz_frames(symbols, frames, comments):
    out = []
    for P, c in zip(frames, comments):
        out.append(f"{len(symbols)}\n{c}\n" + "".join(f"{s:<2} {x:14.8f} {y:14.8f} {z:14.8f}\n"
                                                      for s, (x, y, z) in zip(symbols, P)))
    return "".join(out)


# ---------------------------------------------------------------------------------------------- window
class AnimateWindow(QMainWindow):
    def __init__(self, main, items, title="Animation"):
        super().__init__(main)
        from .app import MolView
        self.main, self.items = main, [it for it in items if it[1] is not None]
        self.setWindowTitle(f"{title} – {len(self.items)} structures")
        self.st = main.st
        self.view = MolView()
        self.view.look_title = "Animation"
        self.view.index_base = getattr(main.view, "index_base", 1)
        self.view.selectionChanged.connect(self._sel_changed)
        side = QWidget()
        sl = QVBoxLayout(side)
        self.lst = QListWidget()
        self.lst.currentRowChanged.connect(self._jump)
        sl.addWidget(QLabel("<b>Structures</b> (in this order)"))
        sl.addWidget(self.lst, 1)

        g = QGroupBox("Playback")
        f = QFormLayout(g)
        self.speed = QDoubleSpinBox()
        self.speed.setRange(0.05, 10.0)
        self.speed.setSingleStep(0.1)
        self.speed.setDecimals(2)
        self.speed.setSuffix(" s per step")
        self.speed.setValue(float(self.st.value("anim/speed", 0.8)))
        self.speed.valueChanged.connect(lambda v: self.st.setValue("anim/speed", v))
        f.addRow("Speed", self.speed)
        self.hold = QDoubleSpinBox()
        self.hold.setRange(0.0, 5.0)
        self.hold.setSingleStep(0.1)
        self.hold.setSuffix(" s")
        self.hold.setValue(float(self.st.value("anim/hold", 0.0)))
        self.hold.setToolTip("Pause at every structure")
        self.hold.valueChanged.connect(lambda v: self.st.setValue("anim/hold", v))
        f.addRow("Pause at each", self.hold)
        self.smooth = QCheckBox("Smooth (spline, eased)")
        self.smooth.setChecked(self.st.value("anim/smooth", True, type=bool))
        self.smooth.toggled.connect(lambda v: self.st.setValue("anim/smooth", v))
        f.addRow("", self.smooth)
        self.loop = QComboBox()
        self.loop.addItems(["Back and forth", "Loop", "Once"])
        self.loop.setCurrentText(self.st.value("anim/loop", "Back and forth"))
        self.loop.currentTextChanged.connect(lambda v: self.st.setValue("anim/loop", v))
        f.addRow("Repeat", self.loop)
        sl.addWidget(g)

        g2 = QGroupBox("Atoms and orientation")
        f2 = QFormLayout(g2)
        self.renum = QCheckBox("Match atom numbers to the first structure")
        self.renum.setToolTip("Same molecule numbered differently (other program, other drawing): the atoms are "
                              "renumbered by connectivity, choosing the symmetry-equivalent numbering that moves "
                              "least.")
        self.renum.setChecked(True)
        self.renum.toggled.connect(self.rebuild)
        f2.addRow(self.renum)
        self.align = QComboBox()
        self.align.addItem("Fit all heavy atoms (least motion)", "all")
        self.align.addItem("Fix 3 atoms on the axes", "three")
        self.align.addItem("No alignment (coordinates as they are)", "none")
        self.align.currentIndexChanged.connect(self.rebuild)
        f2.addRow("Align", self.align)
        row = QHBoxLayout()
        self.b3 = QPushButton("Use the 3 selected atoms")
        self.b3.setToolTip("Click three atoms in the view (1st → origin, 2nd → +x axis, 3rd → xy plane), then "
                           "press this button")
        self.b3.clicked.connect(self.use_selected)
        self.l3 = QLabel("–")
        row.addWidget(self.b3)
        row.addWidget(self.l3, 1)
        f2.addRow(row)
        self.numbers = QCheckBox("Show atom numbers")
        self.numbers.toggled.connect(lambda v: (setattr(self.view, "labels", "index" if v else "hetero"),
                                                self.view.update()))
        f2.addRow(self.numbers)
        sl.addWidget(g2)

        g3 = QGroupBox("Export")
        e3 = QVBoxLayout(g3)
        for text, slot in (("Save structures as .xyz trajectory…", lambda: self.save_xyz(False)),
                           ("Save all animation frames as .xyz…", lambda: self.save_xyz(True)),
                           ("Save as animated GIF…", self.save_gif)):
            b = QPushButton(text)
            b.clicked.connect(slot)
            e3.addWidget(b)
        sl.addWidget(g3)
        self.note = QLabel("")
        self.note.setWordWrap(True)
        self.note.setStyleSheet("color: gray")
        sl.addWidget(self.note)

        center = QWidget()
        cl = QVBoxLayout(center)
        cl.setContentsMargins(0, 0, 0, 0)
        cl.addWidget(self.view, 1)
        bar = QHBoxLayout()
        self.play = QPushButton("▶ Play")
        self.play.setCheckable(True)
        self.play.toggled.connect(self._play)
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setRange(0, 1000)
        self.slider.sliderMoved.connect(self._scrub)
        self.where = QLabel("")
        self.where.setMinimumWidth(260)
        bar.addWidget(self.play)
        bar.addWidget(self.slider, 1)
        bar.addWidget(self.where)
        cl.addLayout(bar)
        split = QSplitter()
        split.addWidget(center)
        split.addWidget(side)
        split.setStretchFactor(0, 3)
        split.setStretchFactor(1, 1)
        self.setCentralWidget(split)
        self.resize(1200, 760)

        self.atoms3 = None
        self.s = 0.0                 # path parameter 0 … n-1
        self.dir = 1
        self.pause_left = 0.0
        self.timer = QTimer(self)
        self.timer.setInterval(int(1000 / FPS))
        self.timer.timeout.connect(self._tick)
        es = [it[2] for it in self.items]
        self.energies = es
        ok = [e for e in es if e is not None]
        lo = min(ok) if ok else None
        for name, _m, e, meth in self.items:
            self.lst.addItem(name + (f"   ΔE {e - lo:.2f} kcal/mol" if e is not None and lo is not None else ""))
        self.rebuild()

    # ------------------------------------------------------------------ data
    def rebuild(self, *_):
        mode = self.align.currentData()
        waiting = mode == "three" and not self.atoms3
        if waiting:
            mode = "none"
        try:
            d = prepare(self.items, self.renum.isChecked(), mode, self.atoms3)
        except Exception as ex:  # noqa: BLE001
            self.note.setText(str(ex))
            self.data = None
            return
        self.data = d
        first = self.view.mol is None
        self.view.set_molecule(Chem.Mol(d["mol"]), 0, keep_view=not first)
        self.view.extra_bonds = d["dashed"]
        self.view.labels = "index" if self.numbers.isChecked() else "hetero"
        msg = list(d["notes"])
        if d["dashed"]:
            msg.append(f"{len(d['dashed'])} bond(s) form or break along the way – drawn dashed.")
        if mode == "three" and self.atoms3:
            b = self.view.index_base
            msg.append("Fixed: atom {} at the origin, {} on +x, {} in the xy plane.".format(
                *[a + b for a in self.atoms3]))
        if waiting:
            msg.insert(0, "Fix 3 atoms: click three atoms in the view (1st → origin, 2nd → +x, 3rd → xy plane), "
                          "then ‘Use the 3 selected atoms’.")
        self.note.setText("\n".join(msg))
        self.show_s(self.s)
        if first:
            self.view.recenter()

    def _sel_changed(self, *_):
        sel = list(self.view.sel)
        self.b3.setEnabled(len(sel) == 3)

    def use_selected(self):
        sel = list(self.view.sel)
        if len(sel) != 3:
            return self.main.error("Select exactly three atoms in the animation view first.")
        self.atoms3 = sel
        b = self.view.index_base
        self.l3.setText(" – ".join(f"{self.view.mol.GetAtomWithIdx(a).GetSymbol()}{a + b}" for a in sel))
        self.align.setCurrentIndex(self.align.findData("three"))
        self.view.sel = []
        self.rebuild()
        self.view.recenter()

    # ------------------------------------------------------------------ playback
    def n(self):
        return len(self.data["frames"]) if self.data else 0

    def show_s(self, s):
        if not self.data:
            return
        n = self.n()
        self.s = min(max(s, 0.0), n - 1.0)
        P = path_point(self.data["frames"], self.s, self.smooth.isChecked())
        core.apply_positions(self.view.mol, 0, P)
        self.view.update()
        self.slider.blockSignals(True)
        self.slider.setValue(int(round(1000 * self.s / max(1, n - 1))))
        self.slider.blockSignals(False)
        k = int(round(self.s))
        e = self.energies[k] if k < len(self.energies) else None
        lo = min([x for x in self.energies if x is not None], default=None)
        at = abs(self.s - k) < 1e-6
        self.where.setText((f"{self.items[k][0]}" if at else
                            f"between {int(math.floor(self.s)) + 1} and {int(math.floor(self.s)) + 2}") +
                           (f"  ·  ΔE {e - lo:.2f} kcal/mol" if at and e is not None and lo is not None else ""))
        self.lst.blockSignals(True)
        self.lst.setCurrentRow(k)
        self.lst.blockSignals(False)

    def _jump(self, k):
        if k >= 0:
            self.play.setChecked(False)
            self.show_s(float(k))

    def _scrub(self, v):
        self.play.setChecked(False)
        self.show_s(v / 1000 * max(1, self.n() - 1))

    def _play(self, on):
        if on and self.n() > 1:
            if self.loop.currentText() == "Once" and self.s >= self.n() - 1:
                self.s = 0.0
            self.dir = 1 if self.dir == 0 else self.dir
            self.timer.start()
            self.play.setText("❚❚ Pause")
        else:
            self.timer.stop()
            self.play.setText("▶ Play")

    def _tick(self):
        n = self.n()
        if n < 2:
            return
        dt = 1.0 / FPS
        if self.pause_left > 0:
            self.pause_left -= dt
            return
        s0 = self.s
        s = s0 + self.dir * dt / max(0.01, self.speed.value())
        hit = None                                     # a structure reached in this tick
        if self.dir > 0 and math.floor(s) > math.floor(s0 + 1e-9):
            hit = float(math.floor(s))
        elif self.dir < 0 and math.ceil(s) < math.ceil(s0 - 1e-9):
            hit = float(math.ceil(s))
        mode = self.loop.currentText()
        if s >= n - 1:
            hit = n - 1.0
            if mode == "Back and forth":
                self.dir = -1
            elif mode == "Once":
                self.play.setChecked(False)
        elif s <= 0:
            hit = 0.0
            self.dir = 1
        if hit is not None:
            s = hit
            if self.hold.value() > 0:
                self.pause_left = self.hold.value()
            if hit == n - 1.0 and mode == "Loop":
                self.show_s(s)
                self.s = 0.0 if self.hold.value() == 0 else s
                self._wrap = True
                return
        if getattr(self, "_wrap", False):
            self._wrap = False
            s = 0.0
        self.show_s(s)

    # ------------------------------------------------------------------ export
    def _frames_for_export(self, all_frames):
        F = self.data["frames"]
        n = len(F)
        if not all_frames:
            def eh(e, m):
                return e is not None and (core.is_xtb(m) or "Eh" in m or m.startswith(("ORCA", "Gaussian")))
            return list(F), [f"{name} | {m}" + (f" | E = {e / core.KCAL_PER_EH:.8f} Eh" if eh(e, m) else
                                                 (f" | E = {e:.4f} kcal/mol" if e is not None else ""))
                             for (name, _mol, e, m) in self.items]
        per = max(2, int(round(self.speed.value() * FPS)))
        out, com = [], []
        for i in range(n - 1):
            for j in range(per):
                s = i + j / per
                out.append(path_point(F, s, self.smooth.isChecked()))
                com.append(f"frame {len(out)} | s = {s:.3f}")
        out.append(F[-1])
        com.append(f"frame {len(out)} | {self.items[-1][0]}")
        return out, com

    def save_xyz(self, all_frames):
        if not self.data:
            return
        p, _ = QFileDialog.getSaveFileName(self, "Save trajectory", "trajectory.xyz", "XYZ (*.xyz)")
        if not p:
            return
        frames, com = self._frames_for_export(all_frames)
        syms = [a.GetSymbol() for a in self.data["mol"].GetAtoms()]
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(xyz_frames(syms, frames, com))
        self.statusBar().showMessage(f"Saved {len(frames)} frames to {p}", 10000)

    def save_gif(self):
        if not self.data:
            return
        p, _ = QFileDialog.getSaveFileName(self, "Save animation", "animation.gif", "GIF (*.gif)")
        if not p:
            return
        self.play.setChecked(False)
        try:
            from PIL import Image
        except ImportError:
            return self.main.error("Saving a GIF needs Pillow (pip install pillow).")
        F = self.data["frames"]
        n = len(F)
        per = max(2, int(round(self.speed.value() * 20)))          # 20 frames per second in the GIF
        ss = [i + j / per for i in range(n - 1) for j in range(per)] + [n - 1.0]
        hold = int(round(self.hold.value() * 20))
        seq = []
        for s in ss:
            seq.append(s)
            if hold and abs(s - round(s)) < 1e-9:
                seq += [s] * hold
        if self.loop.currentText() == "Back and forth":
            seq = seq + seq[-2:0:-1]
        imgs = []
        keep = self.s
        from PySide6.QtWidgets import QApplication
        for k, s in enumerate(seq):
            self.show_s(s)
            QApplication.processEvents()
            from PySide6.QtGui import QImage
            q = self.view.grab().toImage().convertToFormat(QImage.Format.Format_RGB32)
            w, h = q.width(), q.height()
            buf = np.frombuffer(q.constBits(), np.uint8, count=q.sizeInBytes()).reshape(h, q.bytesPerLine())
            arr = buf[:, :w * 4].reshape(h, w, 4)[:, :, [2, 1, 0]]
            img = Image.fromarray(arr.copy())
            if w > 800:
                img = img.resize((800, int(h * 800 / w)), Image.LANCZOS)
            imgs.append(img.convert("P", palette=Image.ADAPTIVE, colors=255))
            if k % 10 == 0:
                self.statusBar().showMessage(f"Rendering GIF frame {k + 1} / {len(seq)} …")
        imgs[0].save(p, save_all=True, append_images=imgs[1:], duration=50,
                     loop=0 if self.loop.currentText() != "Once" else 1, disposal=2)
        self.show_s(keep)
        self.statusBar().showMessage(f"Saved {len(imgs)} frames to {p}", 10000)

    def closeEvent(self, e):
        self.timer.stop()
        super().closeEvent(e)
