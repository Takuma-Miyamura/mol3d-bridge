"""StrainViz window, steps 1–2: the structure (+ Gaussian or ORCA optimization on the cluster) and the fragments."""
from __future__ import annotations

import os
import re

from PySide6.QtCore import QObject, Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QAbstractItemView, QCheckBox, QFileDialog, QFormLayout, QFrame, QHBoxLayout,
                               QLabel, QLineEdit, QMessageBox, QPushButton, QSplitter, QTableWidget,
                               QTableWidgetItem, QVBoxLayout, QWidget)
from rdkit import Chem

from . import cluster as C
from . import core, fragments as F
from .app import MolView

OK_C, WARN_C, ERR_C = "#2e7d32", "#b26a00", "#c62828"
CAP_C = QColor(255, 140, 0)
LABELS = {"engine": "Program", "theory": "Gaussian theory", "orca_keywords": "ORCA keywords", "cores": "Cores",
          "memory": "Memory", "time": "Time limit", "partition": "Partition", "account": "Account",
          "module": "Gaussian module", "orca_module": "ORCA module", "orca_command": "ORCA command"}
HELP = {
    "theory": "Gaussian method/basis, e.g. M062X/6-31G(d) – the same for the optimization and StrainViz",
    "cores": "Cores on one node (ntasks-per-node)",
    "memory": "Memory for the job, e.g. 150gb (Gaussian gets 90 % of it)",
    "time": "Wall-time limit, days-hours:minutes:seconds",
    "partition": "Leave empty for the default partition",
    "account": "Leave empty unless your group uses a SLURM account",
    "module": "Environment module that provides g16",
    "engine": "Gaussian: the original StrainViz scripts (StrainViz.bash). ORCA: the same two runs per fragment "
              "with ORCA, analysed by Mol3D Bridge (validated against StrainViz: identical numbers on the "
              "same optimization path)",
    "orca_keywords": "ORCA simple-input keywords for both runs (Opt is added), e.g. r2SCAN-3c, "
                     "wB97X-D4 def2-TZVP, B3LYP D4 def2-SVP",
    "orca_module": "module load … for ORCA (several separated by spaces)",
    "orca_command": "Empty: ${ORCADIR}/bin/orca from the module. Or e.g. $HOME/orca_6_1_0_avx2/orca",
}
GAUSSIAN_ONLY, ORCA_ONLY = ("theory", "module"), ("orca_keywords", "orca_module", "orca_command")


def html_checks(items):
    sym = {"ok": ("✓", OK_C), "warn": ("⚠", WARN_C), "error": ("✗", ERR_C)}
    return "<br>".join(f"<span style='color:{sym[l][1]}'>{sym[l][0]}</span> {t}" for l, t in items)


# ======================================================================================
class Settings(QObject):
    """Job settings shared by every settings box in the window (and saved in QSettings)."""
    changed = Signal(str, str)

    def __init__(self, st):
        super().__init__()
        self.st = st
        self.boxes = []

    def value(self, k):
        from .defaults import strainviz_default
        v = self.st.value("cluster/job_" + k, None)
        return v if v is not None else strainviz_default(self.st, k)

    def reload(self):
        """Show the stored values in every box (after Calculation defaults… was saved)."""
        for b in self.boxes:
            for k, e in b.items():
                val = str(self.value(k))
                e.blockSignals(True)
                if hasattr(e, "setCurrentText"):
                    e.setCurrentText(val)
                else:
                    e.setText(val)
                e.blockSignals(False)
                if hasattr(e, "currentTextChanged"):
                    e.currentTextChanged.emit(val)

    def values(self):
        return {k: str(self.value(k)).strip() for k in LABELS}

    def box(self, keys=tuple(LABELS)):
        f = QFrame()
        f.setFrameShape(QFrame.StyledPanel)
        form = QFormLayout(f)
        edits = {}
        rows = {}
        for k in keys:
            if k == "engine":
                from PySide6.QtWidgets import QComboBox
                e = QComboBox()
                e.addItems(["Gaussian", "ORCA"])
                e.setCurrentText(str(self.value(k)) or "Gaussian")
                e.setToolTip(HELP[k])
                e.text = e.currentText
                e.setText = e.setCurrentText
                e.currentTextChanged.connect(lambda t, key=k, me=e: self._set(key, t, me))
                edits[k] = e
                form.addRow(LABELS[k], e)
                continue
            e = QLineEdit(str(self.value(k)))
            e.setToolTip(HELP[k])
            if k in ("partition", "account"):
                e.setPlaceholderText(HELP[k])
            e.textChanged.connect(lambda t, key=k, me=e: self._set(key, t, me))
            edits[k] = e
            form.addRow(LABELS[k], e)
        self.boxes.append(edits)
        if "engine" in edits:
            from PySide6.QtWidgets import QCheckBox
            tr = QCheckBox("trim the capped ends (current StrainViz)")
            tr.setToolTip("StrainViz fixed its fragment-end trimming in July 2026 (GitHub issue #50). On = the "
                          "current version's numbers; off = results as with StrainViz before the fix "
                          "(e.g. [5]CPP: 109.1 vs 107.0 kcal/mol). Used by the ORCA analysis here.")
            tr.setChecked(self.st.value("strainviz/trim", True, type=bool))
            tr.toggled.connect(lambda on: self.st.setValue("strainviz/trim", on))
            form.addRow("Analysis", tr)
            edits_trim = tr
            def show(t, form=form, edits=edits):
                for key, w in edits.items():
                    vis = not ((key in GAUSSIAN_ONLY and t == "ORCA") or (key in ORCA_ONLY and t != "ORCA"))
                    form.setRowVisible(w, vis)
                form.setRowVisible(edits_trim, t == "ORCA")
            edits["engine"].currentTextChanged.connect(show)
            show(edits["engine"].currentText())
        return f, edits

    def _set(self, key, text, origin):
        self.st.setValue("cluster/job_" + key, text)
        for b in self.boxes:
            e = b.get(key)
            if e is not None and e is not origin and e.text() != text:
                e.blockSignals(True)
                e.setText(text)
                e.blockSignals(False)
        self.changed.emit(key, text)


def _item(v, color=None, align=Qt.AlignLeft | Qt.AlignVCenter):
    it = QTableWidgetItem(str(v))
    it.setFlags(it.flags() & ~Qt.ItemIsEditable)
    if color:
        it.setForeground(QColor(color))
    it.setTextAlignment(align)
    return it


# ======================================================================================
class PrepareTab(QWidget):
    """Step 1: the molecule – take it, check it, optimize it with Gaussian or ORCA on the cluster."""

    def __init__(self, win):
        super().__init__()
        self.win = win
        self.mol = None
        h = QHBoxLayout(self)
        left = QVBoxLayout()
        intro = QLabel("<b>1 · The molecule.</b> Draw or paste it in the main window and pre-optimize it "
                       "there (MMFF94 or GFN2-xTB, Ctrl+M) – that saves cluster time. Then optimize it with "
                       "Gaussian or ORCA at the level of theory StrainViz will use.")
        intro.setWordWrap(True)
        left.addWidget(intro)
        row = QHBoxLayout()
        b1 = QPushButton("Take the structure from the main window")
        b1.clicked.connect(self.take_from_main)
        b2 = QPushButton("Open file…")
        b2.setToolTip(".xyz / .mol / .sdf, or a Gaussian / ORCA output (its last geometry)")
        b2.clicked.connect(self.open_file)
        row.addWidget(b1)
        row.addWidget(b2)
        row.addStretch(1)
        left.addLayout(row)
        self.view = MolView()
        self.view.look_title = "StrainViz preparation"
        self.view.empty_text = "Take the structure from the main window\n(or open a file)"
        left.addWidget(self.view, 1)
        h.addLayout(left, 1)

        right = QVBoxLayout()
        form = QFormLayout()
        self.name = QLineEdit()
        self.name.setPlaceholderText("e.g. 5CPP  (no spaces)")
        self.name.textChanged.connect(lambda _: self.check())
        form.addRow("Name", self.name)
        right.addLayout(form)
        self.info = QLabel()
        self.info.setTextFormat(Qt.RichText)
        self.info.setWordWrap(True)
        right.addWidget(self.info)
        right.addWidget(QLabel("<b>Optimization</b> (Gaussian or ORCA – same program as the StrainViz runs)"))
        box, self.edits = win.settings.box()
        right.addWidget(box)
        self.freq = QCheckBox("Also frequencies (proves a true minimum; costs extra time)")
        self.freq.setChecked(win.st.value("cluster/opt_freq", True, type=bool))
        self.freq.toggled.connect(lambda v: win.st.setValue("cluster/opt_freq", v))
        right.addWidget(self.freq)
        self.extra = QLineEdit(win.st.value("cluster/opt_extra", ""))
        self.extra.setPlaceholderText("extra keywords, e.g. EmpiricalDispersion=GD3BJ (Gaussian) or CPCM(water) (ORCA)")
        self.extra.textChanged.connect(lambda t: win.st.setValue("cluster/opt_extra", t))
        right.addWidget(self.extra)
        self.b_opt = QPushButton("Optimize on the cluster")
        self.b_opt.setMinimumHeight(36)
        self.b_opt.setStyleSheet("QPushButton:enabled { background:#1e88e5; color:white; font-weight:bold; }")
        self.b_opt.clicked.connect(self.optimize)
        right.addWidget(self.b_opt)
        self.b_asis = QPushButton("Already optimized – make fragments with it  →")
        self.b_asis.setToolTip("Use this geometry as it is (e.g. opened from your own Gaussian output)")
        self.b_asis.clicked.connect(self.use_as_is)
        right.addWidget(self.b_asis)
        note = QLabel("The optimization runs as its own SLURM job (tab 4). When it has finished, click "
                      "<i>Use optimized structure</i> there to make the fragments.")
        note.setWordWrap(True)
        note.setStyleSheet("color: gray")
        right.addWidget(note)
        right.addStretch(1)
        rw = QWidget()
        rw.setLayout(right)
        rw.setFixedWidth(360)
        h.addWidget(rw)
        self.check()

    # ---------------------------------------------------------------- structure
    def set_mol(self, mol, name="", origin=""):
        mol = Chem.Mol(mol)
        if mol.GetNumConformers() == 0:
            return self.win.error("This structure has no 3D coordinates.")
        if any(a.GetNumImplicitHs() for a in mol.GetAtoms()):
            mol = Chem.AddHs(mol, addCoords=True)
        self.mol = mol
        self.origin = origin
        self.view.set_molecule(mol)
        if name:
            self.name.setText(re.sub(r"[^A-Za-z0-9._+-]", "_", name)[:40])
        self.check()

    def take_from_main(self):
        m = self.win.main.mol
        if m is None:
            return self.win.error("The main window has no structure yet – paste or open one there first.")
        mm = Chem.Mol(m)
        cid = self.win.main.view.conf_id
        if cid != 0 or mm.GetNumConformers() > 1:
            keep = Chem.Conformer(mm.GetConformer(cid))
            mm.RemoveAllConformers()
            mm.AddConformer(keep, assignId=True)
        self.set_mol(mm, self.name.text() or "molecule", "the main window")

    def open_file(self):
        path, _ = QFileDialog.getOpenFileName(self, "Structure", self.win.st.value("lastdir", os.path.expanduser("~")),
                                              "Structures (*.xyz *.mol *.sdf *.out *.log);;All files (*)")
        if not path:
            return
        self.win.st.setValue("lastdir", os.path.dirname(path))
        try:
            from . import qcout
            if qcout.sniff(path):
                from .calc_panel import mol_for
                r = qcout.load(path)
                mol = mol_for(r)
                if not r.normal or (len(r.frames) > 1 and not any(f.converged for f in r.frames)):
                    QMessageBox.warning(self, "StrainViz", "This output did not finish normally or the "
                                        "optimization did not converge – its last geometry is used anyway.")
            else:
                mol = core.load_file(path)
        except Exception as ex:  # noqa: BLE001
            return self.win.error(f"Could not read {os.path.basename(path)}:\n{ex}")
        self.set_mol(mol, os.path.splitext(os.path.basename(path))[0], os.path.basename(path))

    def charge_mult(self):
        return core.default_charge_mult(self.mol) if self.mol is not None else (0, 1)

    def check(self):
        items = []
        if self.mol is None:
            self.info.setText("")
            self.b_opt.setEnabled(False)
            self.b_asis.setEnabled(False)
            return []
        f, mw = core.formula_and_mass(self.mol)
        ch, mu = self.charge_mult()
        items.append(("ok", f"{f} · {self.mol.GetNumAtoms()} atoms · charge {ch}, multiplicity {mu}"))
        items += F.check_molecule(self.mol, ch, mu)
        name = self.name.text().strip()
        if not C.NAME_RE.match(name or "-"):
            items.append(("error", "Enter a name without spaces or special characters."))
        self.info.setText(html_checks(items))
        ok = not any(l == "error" for l, _ in items)
        self.b_opt.setEnabled(ok and self.win.proj is not None)
        self.b_opt.setToolTip("" if self.win.proj is not None else "Connect to the cluster first")
        self.b_asis.setEnabled(ok)
        return items

    def optimize(self):
        if self.mol is None or self.win.proj is None:
            return
        s = self.win.settings.values()
        e = C.validate_settings(s)
        if e:
            return self.win.error(e)
        name = self.name.text().strip()
        ch, mu = self.charge_mult()
        syms = [a.GetSymbol() for a in self.mol.GetAtoms()]
        xyz = self.mol.GetConformer().GetPositions().tolist()
        freq, extra = self.freq.isChecked(), self.extra.text().strip()
        orca = s.get("engine") == "ORCA"
        line = (f"! {s['orca_keywords']} Opt{' Freq' if freq else ''} {extra}" if orca
                else f"#p {s['theory']} opt{' freq' if freq else ''} {extra}")
        if QMessageBox.question(self, "Optimize", f"Optimize <b>{name}</b> ({len(syms)} atoms) with "
                                f"{'ORCA' if orca else 'Gaussian'}?<br><br>{line}<br>"
                                f"{s['cores']} cores · {s['memory']} · max {s['time']}") != QMessageBox.Yes:
            return

        def ok(jobid):
            self.win.statusBar().showMessage(f"Optimization job {jobid} submitted for {name}.", 10000)
            self.win._select_job = jobid
            self.win.tabs.setCurrentIndex(3)

        self.win.call("Submitting the optimization…",
                      lambda: self.win.proj.submit_opt(name, syms, xyz, ch, mu, s, freq, extra), ok)

    def use_as_is(self):
        if self.mol is not None:
            self.win.frag_tab.set_structure(self.mol, self.name.text().strip(), "as given")
            self.win.tabs.setCurrentIndex(1)


# ======================================================================================
class FragmentTab(QWidget):
    """Step 2: fragments – pick atoms to delete, caps are added automatically."""

    def __init__(self, win):
        super().__init__()
        self.win = win
        self.mol = None
        self.name = ""
        self.frags: list[F.Fragment] = []
        h = QHBoxLayout(self)
        sp = QSplitter(Qt.Horizontal)
        h.addWidget(sp)

        lw = QWidget()
        left = QVBoxLayout(lw)
        left.setContentsMargins(0, 0, 0, 0)
        self.title = QLabel("<b>2 · Fragments.</b>")
        self.title.setTextFormat(Qt.RichText)
        self.title.setWordWrap(True)
        left.addWidget(self.title)
        how = QLabel("Mark the atoms to <b>delete</b> for one fragment. <b>Select</b>: click atoms, drag a box, "
                     "double-click a ring (right-drag turns). <b>Rotate</b>: drag to turn without marking. Their H atoms go with them; every cut bond gets a capping H. "
                     "Delete pieces so the strain can relax – e.g. one phenylene of a nanohoop.")
        how.setWordWrap(True)
        how.setStyleSheet("color: gray")
        left.addWidget(how)
        self.base = MolView()
        self.base.look_title = "StrainViz – fragments"
        self.base.set_mode("pick")
        self.base.pick_style = "select"
        self.base.labels = "none"
        mrow = QHBoxLayout()
        from PySide6.QtWidgets import QButtonGroup, QToolButton
        self.mode_grp = QButtonGroup(self)
        for key, text, tip in (("rotate", "⟲  Rotate", "Drag to turn the molecule – clicks do not change the marks"),
                               ("select", "⬚  Select", "Click atoms to mark / unmark them, drag a box over empty "
                                                       "space to mark many, double-click a ring; right-drag turns")):
            tb = QToolButton()
            tb.setText(text)
            tb.setToolTip(tip)
            tb.setCheckable(True)
            tb.setChecked(key == "select")
            tb.setProperty("key", key)
            tb.setStyleSheet("QToolButton { padding: 4px 12px; } QToolButton:checked { background:#2f6db5; "
                             "color:white; font-weight:bold; border-radius:3px; }")
            self.mode_grp.addButton(tb)
            mrow.addWidget(tb)
        self.mode_grp.setExclusive(True)
        self.mode_grp.buttonClicked.connect(lambda b: self._pick_style(b.property("key")))
        mrow.addStretch(1)
        left.addLayout(mrow)
        self.base.empty_text = "Optimize the molecule (step 1),\nor click 'Already optimized' there"
        self.base.selectionChanged.connect(lambda _: self._sel_changed())
        left.addWidget(self.base, 1)
        row = QHBoxLayout()
        self.b_make = QPushButton("Make fragment")
        self.b_make.setToolTip("One fragment without the marked atoms")
        self.b_make.clicked.connect(lambda: self.make(False))
        self.b_sym = QPushButton("Make fragment + symmetric copies")
        self.b_sym.setToolTip("Also every fragment that is equivalent by the molecule's symmetry "
                              "(StrainViz: 'symmetrically deleting portions')")
        self.b_sym.clicked.connect(lambda: self.make(True))
        b_clear = QPushButton("Clear marks")
        b_clear.clicked.connect(self._clear_sel)
        self.cover = QCheckBox("Color by coverage")
        self.cover.setToolTip("Green: atom is in at least one fragment, red: in none")
        self.cover.toggled.connect(lambda _: self._paint_coverage())
        for b in (self.b_make, self.b_sym, b_clear):
            row.addWidget(b)
        row.addStretch(1)
        row.addWidget(self.cover)
        left.addLayout(row)
        self.sel_lbl = QLabel("")
        self.sel_lbl.setStyleSheet("color: gray")
        left.addWidget(self.sel_lbl)
        sp.addWidget(lw)

        rw = QWidget()
        right = QVBoxLayout(rw)
        right.setContentsMargins(0, 0, 0, 0)
        self.tbl = QTableWidget(0, 4)
        self.tbl.setHorizontalHeaderLabels(["Fragment", "Atoms", "Caps", "Notes"])
        self.tbl.verticalHeader().setVisible(False)
        self.tbl.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.tbl.setSelectionMode(QAbstractItemView.SingleSelection)
        self.tbl.horizontalHeader().setStretchLastSection(True)
        self.tbl.itemSelectionChanged.connect(self._frag_selected)
        right.addWidget(self.tbl, 1)
        self.prev = MolView()
        self.prev.look_title = "StrainViz – fragment preview"
        self.prev.labels = "none"
        self.prev.empty_text = "Click a fragment to see it\n(capping H in orange)"
        self.prev.setMinimumSize(300, 240)
        right.addWidget(self.prev, 1)
        row2 = QHBoxLayout()
        b_del = QPushButton("Delete fragment")
        b_del.clicked.connect(self.delete_frag)
        b_edit = QPushButton("Mark again")
        b_edit.setToolTip("Put this fragment's deleted atoms back as marks, e.g. to change them")
        b_edit.clicked.connect(self.mark_again)
        b_save = QPushButton("Save files on this PC…")
        b_save.clicked.connect(self.save_local)
        for b in (b_del, b_edit, b_save):
            row2.addWidget(b)
        right.addLayout(row2)
        self.summary = QLabel("")
        self.summary.setTextFormat(Qt.RichText)
        self.summary.setWordWrap(True)
        right.addWidget(self.summary)
        self.b_up = QPushButton("Upload to the cluster  →  3 Submit")
        self.b_up.setMinimumHeight(36)
        self.b_up.setStyleSheet("QPushButton:enabled { background:#1e88e5; color:white; font-weight:bold; }")
        self.b_up.clicked.connect(self.upload)
        right.addWidget(self.b_up)
        sp.addWidget(rw)
        sp.setSizes([640, 460])
        self._update()

    # ---------------------------------------------------------------- state
    def set_structure(self, mol, name, origin=""):
        if self.frags and QMessageBox.question(
                self, "Fragments", "Start new fragments for this structure? The current fragments are discarded."
        ) != QMessageBox.Yes:
            return False
        m = Chem.Mol(mol)
        if m.GetNumConformers() > 1:
            keep = Chem.Conformer(m.GetConformer(0))
            m.RemoveAllConformers()
            m.AddConformer(keep, assignId=True)
        self.mol, self.name, self.frags = m, name, []
        self.base.set_molecule(m)
        self.base.set_mode("pick")
        self.prev.set_molecule(None)
        self.title.setText(f"<b>2 · Fragments of {name}</b> <span style='color:gray'>({m.GetNumAtoms()} atoms, "
                           f"geometry {origin})</span>")
        self._update()
        return True

    def _clear_sel(self):
        self.base.sel = []
        self.base._emit_sel()

    def _pick_style(self, key):
        self.base.pick_style = key
        self.base.setCursor(Qt.CrossCursor if key == "select" else Qt.OpenHandCursor)

    def _sel_changed(self):
        if self.mol is None:
            return
        d = F.complete_deletion(self.mol, self.base.sel)
        self.sel_lbl.setText(f"{len(self.base.sel)} atoms marked → {len(d)} deleted (with their H)"
                             if self.base.sel else "")
        self._update()

    def make(self, symmetric):
        if self.mol is None or not self.base.sel:
            return
        d = F.complete_deletion(self.mol, self.base.sel)
        sets = F.symmetric_copies(self.mol, d) if symmetric else [d]
        have = {f.deleted for f in self.frags}
        new = [s for s in sets if s not in have]
        if not new:
            return self.win.statusBar().showMessage("These fragments exist already.", 6000)
        for s in new:
            k = len(self.frags) + 1
            while any(f.name == f"frag{k}" for f in self.frags):
                k += 1
            self.frags.append(F.make(self.mol, s, f"frag{k}"))
        self.base.sel = []
        self.base._emit_sel()
        self._fill()
        self.tbl.selectRow(len(self.frags) - len(new))
        self.win.statusBar().showMessage(f"{len(new)} fragment{'s' if len(new) != 1 else ''} added.", 6000)

    def _fill(self):
        t = self.tbl
        t.blockSignals(True)
        t.setRowCount(len(self.frags))
        for r, f in enumerate(self.frags):
            t.setItem(r, 0, _item(f.name))
            t.setItem(r, 1, _item(f.n_atoms, align=Qt.AlignCenter))
            t.setItem(r, 2, _item(len(f.caps), align=Qt.AlignCenter))
            t.setItem(r, 3, _item("⚠ " + "; ".join(f.warnings) if f.warnings else "✓",
                                  WARN_C if f.warnings else OK_C))
        t.blockSignals(False)
        t.resizeColumnsToContents()
        self._update()

    def _frag_selected(self):
        rows = self.tbl.selectionModel().selectedRows()
        if not rows or self.mol is None:
            return
        f = self.frags[rows[0].row()]
        m, caps = F.fragment_mol(self.mol, f)
        zoom = self.prev.zoom if self.prev.mol is not None else 1.0
        self.prev.set_molecule(m)
        self.prev.R = self.base.R.copy()                 # same orientation as the molecule on the left
        self.prev.zoom = zoom
        self.prev.atom_colors = {c: CAP_C for c in caps}
        self.prev.update()
        self.base.atom_colors = {i: QColor(200, 60, 60) for i in f.deleted}
        self.base.update()
        self.win.statusBar().showMessage(f"{f.name}: red atoms in the left view are deleted, orange H in the "
                                         "preview are the caps.", 8000)

    def delete_frag(self):
        rows = self.tbl.selectionModel().selectedRows()
        if rows:
            del self.frags[rows[0].row()]
            for k, f in enumerate(self.frags):
                f.name = f"frag{k + 1}"
            self.base.atom_colors = {}
            self.prev.set_molecule(None)
            self._fill()

    def mark_again(self):
        rows = self.tbl.selectionModel().selectedRows()
        if rows:
            f = self.frags[rows[0].row()]
            self.base.sel = sorted(i for i in f.deleted if self.mol.GetAtomWithIdx(i).GetAtomicNum() != 1)
            self.base.atom_colors = {}
            self.base._emit_sel()

    def _paint_coverage(self):
        if self.mol is None:
            return
        if self.cover.isChecked() and self.frags:
            c = F.coverage(self.mol, self.frags)
            self.base.atom_colors = {i: (QColor(210, 40, 40) if n == 0 else QColor(60, 170, 80))
                                     for i, n in enumerate(c)}
        else:
            self.base.atom_colors = {}
        self.base.update()

    def _update(self):
        has = self.mol is not None
        self.b_make.setEnabled(has and bool(self.base.sel))
        self.b_sym.setEnabled(has and bool(self.base.sel))
        items = []
        if has and self.frags:
            c = F.coverage(self.mol, self.frags)
            miss = int((c == 0).sum())
            items.append(("ok", f"{len(self.frags)} fragments → {2 * len(self.frags)} {self.win.settings.value('engine') or 'Gaussian'} runs"))
            items.append(("warn", f"{miss} of {len(c)} atoms are in no fragment – their strain cannot be "
                                  "measured (tick 'Color by coverage')") if miss else
                         ("ok", f"all {len(c)} atoms are covered"))
            nw = sum(1 for f in self.frags if f.warnings)
            if nw:
                items.append(("warn", f"{nw} fragment{'s have' if nw > 1 else ' has'} notes – check them"))
        self.summary.setText(html_checks(items))
        self.b_up.setEnabled(has and bool(self.frags) and self.win.proj is not None)
        self.b_up.setToolTip("" if self.win.proj is not None else "Connect to the cluster first")
        if self.cover.isChecked():
            self._paint_coverage()

    # ---------------------------------------------------------------- output
    def texts(self):
        base = F.xyz_text(F.base_lines(self.mol), self.name)
        return base, [(f.name, F.xyz_text(F.fragment_lines(self.mol, f), f.name)) for f in self.frags]

    def save_local(self):
        if self.mol is None or not self.frags:
            return
        d = QFileDialog.getExistingDirectory(self, "Folder for the StrainViz input (NAME.xyz + NAME/)",
                                             self.win.st.value("lastdir", os.path.expanduser("~")))
        if not d:
            return
        base, frags = self.texts()
        os.makedirs(os.path.join(d, self.name), exist_ok=True)
        with open(os.path.join(d, self.name + ".xyz"), "w", newline="\n") as fh:
            fh.write(base)
        for n, t in frags:
            with open(os.path.join(d, self.name, n + ".xyz"), "w", newline="\n") as fh:
                fh.write(t)
        self.win.statusBar().showMessage(f"Saved {self.name}.xyz and {len(frags)} fragments in {d}", 10000)

    def upload(self):
        if self.mol is None or not self.frags or self.win.proj is None:
            return
        name = self.name
        base, frags = self.texts()
        m = C.check_molecule(name, base, frags)                   # the same checks StrainViz' inputs get
        errs = [t for l, t in m.checks if l == "error"]
        if errs:
            return self.win.error("The files would not work: " + "; ".join(errs))
        exists = any(x.name == name for x in self.win.mols)
        if exists and QMessageBox.question(
                self, "Upload", f"{name} already exists on the cluster. Replace its input files (old fragments "
                "and Gaussian outputs in input/{name}/ are removed)?") != QMessageBox.Yes:
            return

        def ok(_):
            self.win.statusBar().showMessage(f"{name}: molecule and {len(frags)} fragments uploaded.", 10000)
            self.win._want_mol = name
            if self.win.tabs.currentIndex() == 2:
                self.win.refresh_molecules()
            else:
                self.win.tabs.setCurrentIndex(2)         # refreshes the list

        self.win.call(f"Uploading {name}…", lambda: self.win.proj.upload_texts(name, base, frags), ok)
