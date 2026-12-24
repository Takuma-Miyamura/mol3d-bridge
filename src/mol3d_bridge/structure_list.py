"""Structure list: a small spreadsheet-like scratch list of geometries with their energies.

Add the structure on screen (with the energy of its method), compare ΔE at a glance, recompute every
row with the same xtb method (single point or optimization), show a row again, copy the table to Excel.
The list is kept in user_data_dir()/structure_list.json until it is cleared.
"""
from __future__ import annotations

import json
import math
import os
import time

import numpy as np
from PySide6.QtCore import QItemSelectionModel, Qt
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QAbstractItemView, QDockWidget, QFileDialog, QHBoxLayout, QHeaderView, QLabel,
                               QMenu, QMessageBox, QPushButton, QTableWidget, QTableWidgetItem, QToolButton,
                               QVBoxLayout, QWidget)
from rdkit import Chem

from . import core

KCAL = core.KCAL_PER_EH
COLS = ["Name", "Formula", "Charge / mult.", "Method", "E (Eh)", "ΔE (kcal/mol)", "Note"]
QC = ("xtb", "GFN", "ORCA", "Gaussian", "DFT", "HF", "(Eh)")     # energies in Eh; force fields only in kcal/mol


def is_qc(method: str) -> bool:
    return any(k.lower() in (method or "").lower() for k in QC)


def delta_e(rows):
    """ΔE (kcal/mol) of every row relative to the lowest row of the same molecule (formula) and method –
    different charges / multiplicities of one molecule are compared (spin-state energies); None without energy."""
    key = lambda r: (r["method"], r.get("formula", ""))  # noqa: E731
    best = {}
    for r in rows:
        e = r.get("e_kcal")
        if e is not None and not math.isnan(e):
            best[key(r)] = min(best.get(key(r), e), e)
    return [None if r.get("e_kcal") is None or math.isnan(r["e_kcal"]) else r["e_kcal"] - best[key(r)]
            for r in rows]


def spin_text(r):
    c, m = r.get("charge"), r.get("mult")
    return "" if c is None else f"{c:+d} / {m}".replace("+0", "0")


def table_text(rows):
    """Tab-separated table (pastes into Excel as columns)."""
    out = ["\t".join(COLS)]
    for r, d in zip(rows, delta_e(rows)):
        e = r.get("e_kcal")
        eh = "" if e is None or math.isnan(e) else (f"{e / KCAL:.8f}" if is_qc(r["method"]) else f"{e:.4f} kcal/mol")
        out.append("\t".join([r["name"], r.get("formula", ""), spin_text(r), r["method"], eh,
                              "" if d is None else f"{d:.2f}", r.get("note", "")]))
    return "\n".join(out) + "\n"


def xtb_label(method, st):
    """Method name as stored in the list: spGFN2-xTB when spin polarization is on, + ALPB solvent."""
    lab = ("sp" + method) if st.spinpol and method == "GFN2-xTB" else method
    return lab + (f" ALPB({st.solvent})" if st.solvent not in ("", "none", None) else "")


def mol_of(row):
    m = Chem.MolFromMolBlock(row["molblock"], removeHs=False, sanitize=False)
    if m is not None:
        try:
            m.UpdatePropertyCache(strict=False)
            Chem.GetSymmSSSR(m)
        except Exception:  # noqa: BLE001
            pass
    return m


def make_row(mol, conf_id, name, e_kcal, method, note="", charge=None, mult=None):
    m = Chem.Mol(mol, confId=conf_id) if mol.GetNumConformers() > 1 else Chem.Mol(mol)
    if charge is None:
        charge, mult = core.default_charge_mult(mol)
    return dict(name=name, formula=core.formula_and_mass(mol)[0], method=method or "–", charge=int(charge),
                mult=int(mult),
                e_kcal=None if e_kcal is None or math.isnan(e_kcal) else float(e_kcal),
                note=note, molblock=Chem.MolToMolBlock(m, kekulize=False), added=time.strftime("%Y-%m-%d %H:%M"))


class _RowTable(QTableWidget):
    """Table whose rows are reordered by drag and drop (whole rows, the data list follows)."""

    def __init__(self, owner, *a):
        super().__init__(*a)
        self.owner = owner
        self.setDragEnabled(True)
        self.setAcceptDrops(True)
        self.viewport().setAcceptDrops(True)
        self.setDragDropOverwriteMode(False)
        self.setDropIndicatorShown(True)
        self.setDragDropMode(QAbstractItemView.InternalMove)
        self.setDefaultDropAction(Qt.MoveAction)

    def dropEvent(self, e):
        if e.source() is not self:
            return super().dropEvent(e)
        pos = e.position().toPoint() if hasattr(e, "position") else e.pos()
        target = self.rowAt(pos.y())
        if target < 0:
            target = self.rowCount()
        else:
            r = self.visualRect(self.model().index(target, 0))
            if pos.y() > r.center().y():
                target += 1
        e.setDropAction(Qt.IgnoreAction)          # we move the data ourselves (no cell overwriting)
        e.accept()
        self.owner.move_rows(sorted({ix.row() for ix in self.selectionModel().selectedRows()}), target)


class StructureList(QDockWidget):
    def __init__(self, main):
        super().__init__("Structure list", main)
        self.main = main
        self.setObjectName("structure_list")
        self.rows = []
        from .app import user_data_dir
        self.path = os.path.join(user_data_dir(), "structure_list.json")
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(4, 4, 4, 4)
        bar = QHBoxLayout()

        def btn(text, tip, slot, menu=None):
            b = QToolButton() if menu else QPushButton(text)
            if menu:
                b.setText(text)
                b.setMenu(menu)
                b.setPopupMode(QToolButton.InstantPopup)
            else:
                b.clicked.connect(slot)
            b.setToolTip(tip)
            bar.addWidget(b)
            return b

        btn("+ Add current", "Add the structure on screen with its energy (from the last minimization or the "
            "calculation step shown)", self.add_current)
        btn("Show", "Show the selected row in the main window (or double-click a row)", self.show_selected)
        xm = QMenu(self)
        xm.addAction("Single point of rows without energy", lambda: self.recompute(False, which="missing"))
        xm.addAction("Single point of the selected rows", lambda: self.recompute(False))
        xm.addAction("Single point of all rows", lambda: self.recompute(False, which="all"))
        xm.addSeparator()
        xm.addAction("Optimize the selected rows", lambda: self.recompute(True))
        xm.addAction("Optimize all rows", lambda: self.recompute(True, which="all"))
        btn("Calculate ▾", "Single point or optimization with the method in the main toolbar (force field, "
            "GFN2-xTB or GFN-FF; charge and multiplicity from the toolbar) – so every ΔE uses the same method",
            None, xm)
        btn("Animate…", "Play the selected rows (or all) in list order as a smooth animation: speed, atom-number "
            "matching, alignment on 3 atoms, export as .xyz trajectory or GIF", self.animate)
        btn("Remove", "Remove the selected rows", self.remove_selected)
        em = QMenu(self)
        em.addAction("Copy table (paste into Excel)", self.copy_table)
        em.addAction("Save table as CSV…", self.save_csv)
        em.addAction("Save geometries as multi-frame .xyz…", self.save_xyz)
        em.addSeparator()
        em.addAction("Clear the list…", self.clear)
        btn("Export ▾", "Copy or save the table and geometries", None, em)
        bar.addStretch(1)
        lay.addLayout(bar)
        self.tbl = _RowTable(self, 0, len(COLS))
        self.tbl.setHorizontalHeaderLabels(COLS)
        self.tbl.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.tbl.setEditTriggers(QAbstractItemView.DoubleClicked | QAbstractItemView.EditKeyPressed |
                                 QAbstractItemView.SelectedClicked)
        self.tbl.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.tbl.horizontalHeader().setStretchLastSection(True)
        self.tbl.setSortingEnabled(False)
        self.tbl.horizontalHeader().sectionClicked.connect(self.sort_by)
        self.tbl.itemChanged.connect(self._edited)
        self.tbl.cellDoubleClicked.connect(lambda r, c: c not in (0, 6) and self.show_row(r))
        lay.addWidget(self.tbl, 1)
        from PySide6.QtGui import QKeySequence, QShortcut
        for keys, d in (("Alt+Up", -1), ("Alt+Down", 1)):
            sc = QShortcut(QKeySequence(keys), self.tbl)
            sc.setContext(Qt.WidgetWithChildrenShortcut)
            sc.activated.connect(lambda d=d: self.nudge(d))
        self.info = QLabel("")
        self.info.setWordWrap(True)
        self.info.setStyleSheet("color: gray")
        lay.addWidget(self.info)
        self.setWidget(w)
        self.setMinimumWidth(420)
        self.load()

    # ------------------------------------------------------------------ storage
    def load(self):
        try:
            with open(self.path, encoding="utf-8") as fh:
                self.rows = json.load(fh)
        except (OSError, ValueError):
            self.rows = []
        self.refresh()

    def save(self):
        if not self.path:
            return
        try:
            os.makedirs(os.path.dirname(self.path), exist_ok=True)
            with open(self.path, "w", encoding="utf-8") as fh:
                json.dump(self.rows, fh)
        except OSError:
            pass

    # ------------------------------------------------------------------ table
    def refresh(self):
        t = self.tbl
        t.blockSignals(True)
        t.setRowCount(len(self.rows))
        des = delta_e(self.rows)
        methods = {r["method"] for r in self.rows if r.get("e_kcal") is not None}
        forms = {r.get("formula") for r in self.rows}
        for i, (r, d) in enumerate(zip(self.rows, des)):
            e = r.get("e_kcal")
            eh = "" if e is None else (f"{e / KCAL:.8f}" if is_qc(r["method"]) else f"{e:.3f} kcal/mol")
            vals = [r["name"], r.get("formula", ""), spin_text(r), r["method"], eh,
                    "" if d is None else f"{d:.2f}", r.get("note", "")]
            for c, v in enumerate(vals):
                it = QTableWidgetItem(v)
                if c not in (0, 6):
                    it.setFlags(it.flags() & ~Qt.ItemIsEditable)
                if c in (2, 4, 5):
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                if c == 5 and d is not None and abs(d) < 1e-6:
                    it.setForeground(QColor("#2a8a2a"))
                t.setItem(i, c, it)
        t.blockSignals(False)
        t.resizeColumnsToContents()
        if len(methods) > 1:
            self.info.setText(f"⚠ {len(methods)} different methods in the list – ΔE is only compared within one "
                              "method (and one molecule). Use xtb ▾ to recompute every row with the same method.")
        elif len(forms) > 1:
            self.info.setText("ΔE is relative to the lowest row of the same molecule (formula) and method – "
                              "several molecules are in the list, each has its own 0.00.")
        else:
            self.info.setText("Drag rows to reorder (or Alt+↑ / Alt+↓). Name and Note: double-click to edit. ΔE is "
                              "relative to the lowest row of the same molecule and method. Click a column title "
                              "to sort.")

    def _edited(self, it):
        r = self.rows[it.row()]
        if it.column() == 0:
            r["name"] = it.text()
        elif it.column() == 6:
            r["note"] = it.text()
        self.save()

    def sort_by(self, col):
        des = delta_e(self.rows)
        key = {0: lambda i: self.rows[i]["name"].lower(), 1: lambda i: self.rows[i].get("formula", ""),
               2: lambda i: (self.rows[i].get("charge") or 0, self.rows[i].get("mult") or 0),
               3: lambda i: self.rows[i]["method"],
               4: lambda i: (self.rows[i]["method"], self.rows[i]["e_kcal"] if self.rows[i].get("e_kcal") is not None
                             else math.inf),
               5: lambda i: (des[i] is None, des[i] or 0.0), 6: lambda i: self.rows[i].get("note", "")}[col]
        order = sorted(range(len(self.rows)), key=key)
        if getattr(self, "_last_sort", None) == col:
            order.reverse()
            self._last_sort = None
        else:
            self._last_sort = col
        self.rows = [self.rows[i] for i in order]
        self.refresh()
        self.save()

    def move_rows(self, rows, target):
        """Move the rows (indices) so that they start before `target` (index in the old order)."""
        if not rows:
            return
        moving = [self.rows[i] for i in rows]
        keep = [r for i, r in enumerate(self.rows) if i not in rows]
        t = target - sum(1 for i in rows if i < target)
        self.rows = keep[:t] + moving + keep[t:]
        self.refresh()
        self.save()
        sm = self.tbl.selectionModel()
        self.tbl.clearSelection()
        for k in range(t, t + len(moving)):
            self.tbl.selectRow(k) if k == t else sm.select(self.tbl.model().index(k, 0),
                                                           QItemSelectionModel.Select | QItemSelectionModel.Rows)

    def nudge(self, d):
        rows = self.selected()
        if not rows:
            return
        if d < 0 and rows[0] > 0:
            self.move_rows(rows, rows[0] - 1)
        elif d > 0 and rows[-1] < len(self.rows) - 1:
            self.move_rows(rows, rows[-1] + 2)

    def selected(self):
        return sorted({ix.row() for ix in self.tbl.selectionModel().selectedRows()})

    # ------------------------------------------------------------------ actions
    def current_energy(self):
        """(energy kcal/mol or None, method, charge, mult) of the structure on screen."""
        m = self.main
        cid = m.view.conf_id
        ch, mu = core.default_charge_mult(m.mol)
        if cid < len(m.energies) and not math.isnan(m.energies[cid]) and m.emeth[cid]:
            meth = m.emeth[cid]
            ext = getattr(m, "ext_spin", None)
            if ext and ext[0] is m.mol:
                return m.energies[cid], meth, ext[1], ext[2]
            if core.is_xtb(meth):
                st = m.xtb_settings()
                ch = ch if st.charge is None else st.charge
                mu = mu if st.uhf is None else st.uhf + 1
                meth = xtb_label(meth, st)
            return m.energies[cid], meth, ch, mu
        p = getattr(m, "calc_panel", None)
        if p is not None and p.isVisible() and p.r is not None and 0 <= p.frame < len(p.r.frames):
            f = p.r.frames[p.frame]
            pos = m.mol.GetConformer(cid).GetPositions()
            if f.energy is not None and f.coords.shape == pos.shape and np.abs(f.coords - pos).max() < 1e-3:
                meth = p.r.method.split(" relaxed scan")[0] if p.r.program == "xtb" else \
                    f"{p.r.program}: {p.r.method[:60]}".strip(": ")
                return f.energy * KCAL, meth, p.r.charge, p.r.mult
        return None, "", ch, mu

    def add_current(self):
        m = self.main
        if m.mol is None:
            return m.error("Nothing on screen to add.")
        e, meth, ch, mu = self.current_energy()
        n = len(self.rows) + 1
        p = getattr(m, "calc_panel", None)
        base = p.r.name if p is not None and p.isVisible() and p.r is not None and e is not None and \
            meth and not meth.startswith(("MMFF", "UFF")) and meth == self._panel_method(p) else "structure"
        name = f"{base} {n}" if base == "structure" else f"{base} – step {p.frame + 1}"
        ln = getattr(m, "loaded_name", None)
        if base == "structure" and ln and ln[0] is m.mol:
            name = f"{ln[1]} ({n})"
        self.rows.append(make_row(m.mol, m.view.conf_id, name, e, meth or "–",
                                  "" if e is not None else "no energy yet – Calculate ▾ ▸ Single point", ch, mu))
        self.refresh()
        self.save()
        self.tbl.selectRow(len(self.rows) - 1)
        self.show()
        self.raise_()
        m.statusBar().showMessage(f"Added “{name}” to the structure list"
                                  + (f" ({meth})." if e is not None else " (no energy yet)."), 8000)

    @staticmethod
    def _panel_method(p):
        return p.r.method.split(" relaxed scan")[0] if p.r.program == "xtb" else \
            f"{p.r.program}: {p.r.method[:60]}".strip(": ")

    def show_selected(self):
        rows = self.selected()
        if rows:
            self.show_row(rows[0])

    def show_row(self, i):
        r = self.rows[i]
        mol = mol_of(r)
        if mol is None:
            return self.main.error("This geometry could not be read.")
        self.main.load_external_3d(mol, r["name"])
        if r.get("e_kcal") is not None:
            self.main.energies, self.main.emeth = [r["e_kcal"]], [r["method"]]
            self.main.show_model(keep_view=True, conf=0)
        self.main.statusBar().showMessage(f"Showing “{r['name']}” from the structure list.", 8000)

    def remove_selected(self):
        for i in reversed(self.selected()):
            del self.rows[i]
        self.refresh()
        self.save()

    def clear(self):
        if self.rows and QMessageBox.question(self, "Structure list",
                                              f"Remove all {len(self.rows)} rows?") != QMessageBox.Yes:
            return
        self.rows = []
        self.refresh()
        self.save()

    def copy_table(self):
        from . import clipboard as clip
        rows = [self.rows[i] for i in self.selected()] or self.rows
        clip.write_text(table_text(rows))
        self.main.statusBar().showMessage(f"Copied {len(rows)} rows – paste into Excel.", 6000)

    def save_csv(self):
        p, _ = QFileDialog.getSaveFileName(self, "Save table", "structure_list.csv", "CSV (*.csv)")
        if p:
            import csv
            with open(p, "w", newline="", encoding="utf-8-sig") as fh:
                wr = csv.writer(fh)
                for line in table_text(self.rows).splitlines():
                    wr.writerow(line.split("\t"))

    def save_xyz(self):
        p, _ = QFileDialog.getSaveFileName(self, "Save geometries", "structure_list.xyz", "XYZ (*.xyz)")
        if not p:
            return
        rows = [self.rows[i] for i in self.selected()] or self.rows
        with open(p, "w", encoding="utf-8") as fh:
            for r in rows:
                m = mol_of(r)
                e = r.get("e_kcal")
                com = f"{r['name']} | {r['method']}" + (f" | E = {e / KCAL:.8f} Eh" if e is not None and
                                                         is_qc(r["method"]) else "")
                fh.write(core.xyz_block(m, -1, com).rstrip("\n") + "\n")

    def add_many(self, items):
        """items: (mol, name, energy kcal/mol or None, method, charge, mult)."""
        for mol, name, e, meth, ch, mu in items:
            self.rows.append(make_row(mol, 0, name, e, meth, "" if e is not None else
                                      "no energy – Calculate ▾ ▸ Single point of rows without energy", ch, mu))
        self.refresh()
        self.save()
        n = len(items)
        self.tbl.clearSelection()
        sm = self.tbl.selectionModel()
        for k in range(len(self.rows) - n, len(self.rows)):
            sm.select(self.tbl.model().index(k, 0), QItemSelectionModel.Select | QItemSelectionModel.Rows)
        self.show()
        self.raise_()
        self.main.statusBar().showMessage(f"Added {n} structure{'s' if n != 1 else ''} to the structure list.", 8000)

    def animate(self):
        rows = [self.rows[i] for i in self.selected()]
        if len(rows) < 2:
            rows = self.rows
        if len(rows) < 2:
            return self.main.error("Select two or more rows to animate (or have at least two rows in the list).")
        from .animate import AnimateWindow
        w = AnimateWindow(self.main, [(r["name"], mol_of(r), r.get("e_kcal"), r["method"]) for r in rows])
        w.show()
        self._anim_win = w

    def recompute(self, optimize, which="selected"):
        m = self.main
        if which == "all":
            idx = list(range(len(self.rows)))
        elif which == "missing":
            idx = [i for i, r in enumerate(self.rows) if r.get("e_kcal") is None]
            if not idx:
                return m.statusBar().showMessage("Every row already has an energy.", 6000)
        else:
            idx = self.selected()
        if not idx:
            return m.error("Select the rows to recompute (or use the ‘all rows’ entries).")
        method = m.ff()
        xtb = core.is_xtb(method)
        st = m.xtb_settings()
        if xtb and not st.path:
            return m.xtb_dialog()
        rows = [(i, mol_of(self.rows[i])) for i in idx]
        from .app import StreamWorker

        def fn(progress, cancel):
            out = []
            for k, (i, mol) in enumerate(rows):
                if cancel.is_set():
                    break
                progress(f"{method} {'optimization' if optimize else 'single point'}: row {k + 1} / {len(rows)}…")
                cid = mol.GetConformer().GetId()
                if not xtb:
                    try:
                        Chem.SanitizeMol(mol)
                    except Exception:  # noqa: BLE001
                        pass
                if optimize:
                    r = core.xtb_optimize(mol, cid, method, st, cancel=cancel) if xtb else \
                        core.ff_trajectory(mol, cid, method, None, cancel=cancel)
                    core.apply_positions(mol, cid, r.final)
                    out.append((i, mol, r.energy))
                else:
                    e = core.xtb_energy(mol, cid, method, st) * KCAL if xtb else core.single_point(mol, cid, method)
                    if math.isnan(e):
                        raise RuntimeError(f"{method} has no parameters for row {i + 1}.")
                    out.append((i, mol, e))
            return out

        def done(res):
            m.busy(False)
            for i, mol, e in res:
                r = self.rows[i]
                ch0, mu0 = core.default_charge_mult(mol)
                if xtb:
                    r["charge"] = ch0 if st.charge is None else st.charge
                    r["mult"] = mu0 if st.uhf is None else st.uhf + 1
                r["e_kcal"], r["method"] = float(e), xtb_label(method, st) if xtb else method
                if optimize:
                    r["molblock"] = Chem.MolToMolBlock(mol, kekulize=False)
                    r["note"] = (r.get("note", "") + " · optimized").strip(" ·") if "optimized" not in \
                        r.get("note", "") else r["note"]
                elif r.get("note", "").startswith("no energy"):
                    r["note"] = ""
            self.refresh()
            self.save()
            m.statusBar().showMessage(f"{len(res)} rows recomputed with {method}.", 8000)

        w = StreamWorker(fn)
        w.setParent(self)
        w.frame.connect(lambda s: isinstance(s, str) and m.statusBar().showMessage(s))
        w.done.connect(done)
        w.failed.connect(lambda e: (m.busy(False), e and m.error(e)))
        self._worker = w
        m.busy(True, f"Recomputing {len(rows)} rows with {method}…")
        w.start()
