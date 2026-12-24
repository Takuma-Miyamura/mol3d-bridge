"""Gaussian / ORCA input window: calculation type, method, solvent, options, user templates,
inputs for many structures at once, submission to the cluster."""
from __future__ import annotations

import os
import sys

from PySide6.QtCore import Qt
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (QCheckBox, QComboBox, QDialog, QDialogButtonBox, QDoubleSpinBox, QFileDialog,
                               QFormLayout, QHBoxLayout, QInputDialog, QLabel, QLineEdit, QMessageBox,
                               QPlainTextEdit, QPushButton, QRadioButton, QSpinBox, QVBoxLayout, QWidget)

from . import core
from . import inputs as I


def _mono():
    f = QFont("Consolas" if sys.platform.startswith("win") else "Menlo" if sys.platform == "darwin" else "Monospace")
    f.setStyleHint(QFont.Monospace)
    return f


def safe_name(text, fallback="job"):
    t = "".join(c if c.isalnum() or c in "._+-" else "_" for c in os.path.splitext(text)[0])[:40].strip("._")
    return t or fallback


class InputDialog(QDialog):
    program = "Gaussian"

    def __init__(self, parent, mol, conf_id, settings, title=""):
        super().__init__(parent)
        P = self.program
        self.setWindowTitle(f"{P} input")
        self.resize(820, 780)
        self.mol, self.conf_id, self.st = mol, conf_id, settings
        self.templates = I.Templates(settings, P)
        self._auto_route = True          # kept for older callers; the route is always "auto + your edits"
        self._edits = ([], [])           # (tokens you removed, tokens you added) – survive every rebuild
        self._last_auto = ""
        self._typing = False
        self._busy = False
        ch, mu = core.default_charge_mult(mol)
        meta = getattr(parent, "calc_meta", None) or {}
        if meta.get("charge") is not None and meta.get("source"):
            ch, mu = meta.get("charge", ch), meta.get("mult", mu)
        sel = list(getattr(getattr(parent, "view", None), "sel", []) or [])

        # ---- widgets
        self.tmpl = QComboBox()
        self.tmpl.setMinimumWidth(220)
        b_ts = QPushButton("Save as template…")
        b_ts.setToolTip("Keep everything except the structure under a name – for many calculations at the same "
                        "level and settings")
        b_ts.clicked.connect(self.save_template)
        b_td = QPushButton("Delete")
        b_td.clicked.connect(self.delete_template)
        b_def = QPushButton("My defaults")
        b_def.setToolTip("Calculation, method, solvent, cores and memory from Settings ▸ Calculation defaults…")
        b_def.clicked.connect(self.apply_defaults)
        self.job = QComboBox()
        for key, name in I.JOBS:
            if key in I.ONLY and P not in I.ONLY[key]:
                continue
            self.job.addItem(name, key)
        self.method = QComboBox()
        self.method.setEditable(True)
        self.method.addItems(I.METHODS[P])
        self.method.setToolTip("Method and basis set (and dispersion) – type any" +
                               (" Gaussian method/basis" if P == "Gaussian" else " ORCA simple keywords"))
        self.model = QComboBox()
        self.model.addItems(["no solvent", "SMD", "CPCM"])
        self.solvent = QComboBox()
        self.solvent.setEditable(True)
        self.solvent.addItems(I.SOLVENTS)
        # job options
        self.nstates = QSpinBox(); self.nstates.setRange(1, 200); self.nstates.setValue(20)
        self.root = QSpinBox(); self.root.setRange(1, 200); self.root.setValue(1)
        self.triplets = QCheckBox("also triplets")
        self.irc = QSpinBox(); self.irc.setRange(5, 500); self.irc.setValue(50)
        self.scan_atoms = QLineEdit(" ".join(str(a + 1) for a in sel) if 2 <= len(sel) <= 4 else "")
        self.scan_atoms.setPlaceholderText("e.g. 3 7  (1-based; click the atoms in the 3D view first)")
        self.scan_steps = QSpinBox(); self.scan_steps.setRange(1, 200); self.scan_steps.setValue(10)
        self.scan_step = QDoubleSpinBox(); self.scan_step.setRange(-180, 180); self.scan_step.setDecimals(3)
        self.scan_step.setValue(0.1)
        self.cas_nel = QSpinBox(); self.cas_nel.setRange(1, 40); self.cas_nel.setValue(2)
        self.cas_norb = QSpinBox(); self.cas_norb.setRange(1, 40); self.cas_norb.setValue(2)
        self.cas_nroots = QSpinBox(); self.cas_nroots.setRange(1, 50); self.cas_nroots.setValue(1)
        self.nevpt2 = QCheckBox("+ NEVPT2")
        self.nevpt2.setChecked(True)
        self.nevpt2.setToolTip("Dynamic correlation on top of CASSCF (strongly recommended for energies)")
        self.cas_start = QComboBox()
        self.cas_start.addItem("start: MP2 natural orbitals", "mp2nat")
        self.cas_start.addItem("start: orbitals from a .gbw file", "moread")
        self.cas_moinp = QLineEdit()
        self.cas_moinp.setPlaceholderText("file.gbw")
        self.cas_moinp.setMaximumWidth(140)
        self.sp_method = QComboBox()
        self.sp_method.setEditable(True)
        self.sp_method.addItems([I.SP_DEFAULT[P]] + [m for m in I.METHODS[P] if m != I.SP_DEFAULT[P]])
        self.sp_method.setToolTip("Level of theory for the single point at the optimized geometry")
        self.opt_rows = {}
        self.charge = QSpinBox(); self.charge.setRange(-20, 20); self.charge.setValue(ch)
        self.mult = QSpinBox(); self.mult.setRange(1, 15); self.mult.setValue(mu)
        self.nprocs = QSpinBox(); self.nprocs.setRange(1, 512)
        if P == "Gaussian":
            self.nprocs.setValue(int(settings.value("g16/nprocs", 4)))
            self.mem = QLineEdit(settings.value("g16/mem", "4GB")); self.mem.setMaximumWidth(90)
            self.chk = QCheckBox("%chk (named after the file)")
            self.chk.setChecked(settings.value("g16/chk", True, type=bool))
        else:
            self.nprocs.setValue(int(settings.value("orca/nprocs", 4)))
            self.mem = QSpinBox(); self.mem.setRange(0, 1_000_000); self.mem.setSingleStep(500)
            self.mem.setValue(int(settings.value("orca/maxcore", 2000)))
            self.chk = QCheckBox("coordinates in a separate .xyz (* xyzfile)")
        self.xyzfile = self.chk if P != "Gaussian" else None
        self.title = QLineEdit(title)
        self.extra = QPlainTextEdit()
        self.extra.setPlaceholderText("Your own additions: " + ("text after the coordinates – gen basis, "
                                                                 "more ModRedundant lines, link1 …" if P == "Gaussian"
                                                                 else "%scf … end, %basis … end, %geom … end …"))
        self.extra.setMaximumHeight(70)
        self.route = QLineEdit()
        self.route.setFont(_mono())
        self.route.setToolTip("Built from the choices above. Your edits are kept: a keyword you delete (e.g. "
                              "TightSCF) stays deleted and one you add stays added when charge, multiplicity, method "
                              "or anything else changes. ↺ goes back to the plain built line.")
        self.b_rebuild = QPushButton("↺")
        self.b_rebuild.setToolTip("Forget your edits of this line and rebuild it from the choices above")
        self.b_rebuild.setMaximumWidth(34)
        self.b_rebuild.clicked.connect(self.reset_route)
        self.notes = QLabel("")
        self.notes.setWordWrap(True)
        self.notes.setStyleSheet("color:#2e6f95")
        self.preview = QPlainTextEdit()
        self.preview.setFont(_mono())

        # ---- layout
        lay = QVBoxLayout(self)
        top = QHBoxLayout()
        top.addWidget(QLabel("Template"))
        top.addWidget(self.tmpl, 1)
        top.addWidget(b_ts)
        top.addWidget(b_td)
        top.addWidget(b_def)
        from .guide import JOB_TOPIC, guide_button
        self.b_guide = guide_button(self, lambda: JOB_TOPIC.get(self.job.currentData()) or "opt", "About this…")
        top.addWidget(self.b_guide)
        lay.addLayout(top)
        form = QFormLayout()
        self.form = form
        form.addRow("Calculation", self.job)
        form.addRow("Method / basis", self.method)
        srow = QHBoxLayout()
        srow.addWidget(self.model)
        srow.addWidget(self.solvent, 1)
        form.addRow("Solvent", srow)
        for key, label, widgets in (
                ("td", "Excited states", [QLabel("states"), self.nstates, QLabel("optimize root"), self.root,
                                          self.triplets]),
                ("irc", "IRC", [QLabel("points per direction"), self.irc]),
                ("scan", "Scan", [QLabel("atoms"), self.scan_atoms, QLabel("steps"), self.scan_steps,
                                  QLabel("step (Å or °)"), self.scan_step]),
                ("casscf", "Active space", [QLabel("electrons"), self.cas_nel, QLabel("orbitals"), self.cas_norb,
                                            QLabel("roots"), self.cas_nroots] +
                 ([self.nevpt2, self.cas_start, self.cas_moinp] if P != "Gaussian" else [])),
                ("optsp", "Step 2 level", [self.sp_method])):
            w = QWidget()
            h = QHBoxLayout(w)
            h.setContentsMargins(0, 0, 0, 0)
            for x in widgets:
                h.addWidget(x)
            h.addStretch()
            form.addRow(label, w)
            self.opt_rows[key] = w
        row = QHBoxLayout()
        for lab, w in (("Charge", self.charge), ("Multiplicity", self.mult),
                       ("%nprocshared" if P == "Gaussian" else "nprocs", self.nprocs),
                       ("%mem" if P == "Gaussian" else "maxcore (MB)", self.mem)):
            row.addWidget(QLabel(lab))
            row.addWidget(w)
        row.addWidget(self.chk)
        row.addStretch()
        form.addRow(row)
        form.addRow("Title", self.title)
        form.addRow("Your additions", self.extra)
        rrow = QHBoxLayout()
        rrow.addWidget(self.route, 1)
        rrow.addWidget(self.b_rebuild)
        form.addRow("Route (#)" if P == "Gaussian" else "Keywords (!)", rrow)
        lay.addLayout(form)
        lay.addWidget(self.notes)
        lay.addWidget(QLabel("Preview (editable):"))
        lay.addWidget(self.preview, 1)
        bb = QDialogButtonBox()
        copy_b = bb.addButton("Copy", QDialogButtonBox.ActionRole)
        save_b = bb.addButton("Save…", QDialogButtonBox.ActionRole)
        many_b = bb.addButton("Several structures…", QDialogButtonBox.ActionRole)
        many_b.setToolTip("The same calculation for every conformer, or for a set of structure files – "
                          "save the inputs or submit them all")
        sub_b = bb.addButton("Submit to cluster…", QDialogButtonBox.ActionRole)
        sub_b.setToolTip("Put this input into the cluster window's Jobs tab (cores, memory, time; then Submit)")
        bb.addButton(QDialogButtonBox.Close)
        copy_b.clicked.connect(self.copy)
        save_b.clicked.connect(self.save)
        many_b.clicked.connect(self.several)
        sub_b.clicked.connect(self.submit)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)

        # ---- signals
        for w in (self.job, self.model):
            w.currentIndexChanged.connect(self._components)
        for w in (self.method, self.solvent):
            w.currentTextChanged.connect(self._components)
        for w in (self.nstates, self.root, self.irc, self.scan_steps, self.scan_step, self.mult):
            w.valueChanged.connect(self._components)
        self.triplets.toggled.connect(self._components)
        for w in (self.cas_nel, self.cas_norb, self.cas_nroots):
            w.valueChanged.connect(self._components)
        self.nevpt2.toggled.connect(self._components)
        self.cas_start.currentIndexChanged.connect(self._components)
        self.cas_moinp.textChanged.connect(self._components)
        self.sp_method.currentTextChanged.connect(self._components)
        self.scan_atoms.textChanged.connect(self._scan_default)
        self.scan_atoms.textChanged.connect(self._components)
        self.route.textEdited.connect(self._route_edited)
        for w in (self.charge, self.nprocs):
            w.valueChanged.connect(self.refresh)
        (self.mem.textChanged if P == "Gaussian" else self.mem.valueChanged).connect(self.refresh)
        self.title.textChanged.connect(self.refresh)
        self.extra.textChanged.connect(self.refresh)
        self.chk.toggled.connect(self.refresh)
        self.tmpl.activated.connect(self._template_chosen)
        self._fill_templates()
        from .defaults import input_defaults, remember_last
        start = dict(input_defaults(settings, P), route=None)
        if remember_last(settings):
            start.update(self._last() or {})
        self.apply(start)
        if sel and 2 <= len(sel) <= 4:
            self.scan_atoms.setText(" ".join(str(a + 1) for a in sel))
            self._scan_default(self.scan_atoms.text())

    # ------------------------------------------------------------------ state ⇄ widgets
    def state(self):
        return {"job": self.job.currentData(), "method": self.method.currentText(),
                "model": self.model.currentText(), "solvent": self.solvent.currentText(),
                "nstates": self.nstates.value(), "root": self.root.value(), "triplets": self.triplets.isChecked(),
                "irc_points": self.irc.value(), "scan_steps": self.scan_steps.value(),
                "scan_step": self.scan_step.value(), "nprocs": self.nprocs.value(),
                "mem": self.mem.text() if self.program == "Gaussian" else self.mem.value(),
                "extra": self.extra.toPlainText(), "route": self.route.text() if any(self._edits) else None,
                "route_edits": [list(self._edits[0]), list(self._edits[1])],
                "chk": self.chk.isChecked(), "cas_nel": self.cas_nel.value(), "cas_norb": self.cas_norb.value(),
                "cas_nroots": self.cas_nroots.value(), "nevpt2": self.nevpt2.isChecked(),
                "cas_start": self.cas_start.currentData(), "sp_method": self.sp_method.currentText()}

    def template_state(self):
        """Everything except the structure: also charge, multiplicity, scan atoms and the exact keyword line
        (the title stays the structure's name – it also names the files)."""
        d = self.state()
        d.update(charge=self.charge.value(), mult=self.mult.value(),
                 scan_atoms=self.scan_atoms.text(), cas_moinp=self.cas_moinp.text(), route=self.route.text(),
                 route_edits=[list(self._edits[0]), list(self._edits[1])])
        return d

    def apply(self, d):
        self._busy = True
        try:
            if d.get("charge") is not None:
                self.charge.setValue(int(d["charge"]))
            if d.get("mult") is not None:
                self.mult.setValue(int(d["mult"]))
            if d.get("title") is not None:
                self.title.setText(d["title"])
            if d.get("scan_atoms") is not None:
                self.scan_atoms.setText(d["scan_atoms"])
            if d.get("cas_moinp") is not None:
                self.cas_moinp.setText(d["cas_moinp"])
            if d.get("job"):
                k = self.job.findData(d["job"])
                if k >= 0:
                    self.job.setCurrentIndex(k)
            if d.get("method"):
                self.method.setCurrentText(d["method"])
            if d.get("model"):
                self.model.setCurrentText(d["model"])
            if d.get("solvent"):
                self.solvent.setCurrentText(d["solvent"])
            for key, w in (("nstates", self.nstates), ("root", self.root), ("irc_points", self.irc),
                           ("scan_steps", self.scan_steps), ("nprocs", self.nprocs)):
                if d.get(key) is not None:
                    w.setValue(int(d[key]))
            for key, w in (("cas_nel", self.cas_nel), ("cas_norb", self.cas_norb), ("cas_nroots", self.cas_nroots)):
                if d.get(key) is not None:
                    w.setValue(int(d[key]))
            if d.get("nevpt2") is not None:
                self.nevpt2.setChecked(bool(d["nevpt2"]))
            if d.get("cas_start"):
                self.cas_start.setCurrentIndex(max(0, self.cas_start.findData(d["cas_start"])))
            if d.get("sp_method"):
                self.sp_method.setCurrentText(d["sp_method"])
            if d.get("scan_step") is not None:
                self.scan_step.setValue(float(d["scan_step"]))
            if d.get("triplets") is not None:
                self.triplets.setChecked(bool(d["triplets"]))
            if d.get("mem") not in (None, ""):
                if self.program == "Gaussian":
                    self.mem.setText(str(d["mem"]))
                else:
                    self.mem.setValue(int(d["mem"]))
            if d.get("extra") is not None:
                self.extra.setPlainText(d["extra"])
            if d.get("chk") is not None and self.program == "Gaussian":
                self.chk.setChecked(bool(d["chk"]))
        finally:
            self._busy = False
        if d.get("route_edits") is not None:
            self._edits = (list(d["route_edits"][0]), list(d["route_edits"][1]))
        elif "route" in d:
            self._edits = ([], [])
        self._components()
        if d.get("route") and d.get("route_edits") is None:          # older template / last state: exact line
            self._edits_from(self._last_auto, d["route"])
            self.refresh()

    def apply_defaults(self):
        from .defaults import input_defaults
        self.tmpl.setCurrentIndex(0)
        self.apply(dict(input_defaults(self.st, self.program), route=None))

    def _last(self):
        import json
        try:
            return json.loads(self.st.value(f"inputdlg/{self.program}/last", "") or "{}")
        except ValueError:
            return {}

    def _remember(self):
        import json
        s = self.state()
        self.st.setValue(f"inputdlg/{self.program}/last", json.dumps(s))
        line, extra = self.route.text(), self._after()
        if self.program == "Gaussian":
            self.st.setValue("g16/route", line)
            self.st.setValue("g16/nprocs", self.nprocs.value())
            self.st.setValue("g16/mem", self.mem.text().strip())
            self.st.setValue("g16/chk", self.chk.isChecked())
            self.st.setValue("g16/extra", extra)
        else:
            self.st.setValue("orca/keywords", line)
            self.st.setValue("orca/nprocs", self.nprocs.value())
            self.st.setValue("orca/maxcore", self.mem.value())
            self.st.setValue("orca/extra", extra)

    # ------------------------------------------------------------------ templates
    def _fill_templates(self, select=None):
        self.tmpl.blockSignals(True)
        self.tmpl.clear()
        self.tmpl.addItem("— choose a template —", None)
        for name in sorted(self.templates.all(), key=str.lower):
            self.tmpl.addItem(name, name)
        if select:
            self.tmpl.setCurrentIndex(max(0, self.tmpl.findData(select)))
        self.tmpl.blockSignals(False)

    def _template_chosen(self, i):
        name = self.tmpl.itemData(i)
        if name:
            self.apply(self.templates.all().get(name, {}))

    def save_template(self):
        cur = self.tmpl.currentData() or f"{self.job.currentText().split(' (')[0]} – {self.method.currentText()}" + \
            (f" – mult {self.mult.value()}" if self.mult.value() > 1 else "") + \
            (f" – charge {self.charge.value():+d}" if self.charge.value() else "")
        name, ok = QInputDialog.getText(self, "Template", "Name of the template (same name = replace):", text=cur)
        if ok and name.strip():
            self.templates.save(name.strip(), self.template_state())
            self._fill_templates(name.strip())

    def delete_template(self):
        name = self.tmpl.currentData()
        if name and QMessageBox.question(self, "Template", f"Delete the template '{name}'?") == QMessageBox.Yes:
            self.templates.delete(name)
            self._fill_templates()

    # ------------------------------------------------------------------ building
    def _components(self, *_):
        if self._busy:
            return
        job = self.job.currentData()
        self.form.setRowVisible(self.opt_rows["td"], job in ("td", "tdopt"))
        self.root.setEnabled(job == "tdopt")
        self.form.setRowVisible(self.opt_rows["irc"], job == "irc")
        self.form.setRowVisible(self.opt_rows["scan"], job == "scan")
        self.form.setRowVisible(self.opt_rows["casscf"], job == "casscf")
        self.form.setRowVisible(self.opt_rows["optsp"], job == "optsp")
        self.cas_moinp.setVisible(self.cas_start.currentData() == "moread")
        prev = getattr(self, "_method_before_cas", None)
        if job != "casscf" and prev and " " not in self.method.currentText().strip() and \
                "/" not in self.method.currentText():
            self._busy = True                      # leaving CASSCF: the field held only a basis set
            self.method.setCurrentText(prev)
            self._busy = False
            self._method_before_cas = None
        if job == "casscf":
            cur = self.method.currentText().strip()
            looks_functional = (" " in cur) or ("/" in cur) or cur.upper().startswith(("B3", "PBE", "M06", "WB97",
                                                                                         "R2SCAN", "XTB", "HF"))
            if looks_functional:
                self._method_before_cas = cur
                self._busy = True
                self.method.setCurrentText(I.CAS_BASIS["Gaussian" if self.program == "Gaussian" else "ORCA"])
                self._busy = False
            if self.program == "Gaussian" and not self.chk.isChecked():
                self.chk.setChecked(True)
        self.solvent.setEnabled(self.model.currentIndex() > 0)
        if job == "epr" and self.method.currentText() == I.METHODS["ORCA"][0]:
            self._busy = True
            self.method.setCurrentText("B3LYP def2-TZVP")
            self._busy = False
        self.refresh()

    def _scan_default(self, text):
        """A sensible step for the coordinate type – unless the user has set one."""
        import re
        n = len(re.findall(r"\d+", text))
        defaults = {2: 0.1, 3: 5.0, 4: 10.0}
        if n in defaults and round(self.scan_step.value(), 3) in (0.1, 5.0, 10.0):
            self.scan_step.setValue(defaults[n])
            self.scan_steps.setValue({2: 10, 3: 12, 4: 36}[n])

    @staticmethod
    def _tok(line):
        return line.split()

    def _edits_from(self, base, text):
        """Remember how `text` differs from the built line `base` (tokens removed / added)."""
        b, t = self._tok(base), self._tok(text)
        bl, tl = [x.lower() for x in b], [x.lower() for x in t]
        removed = [x for x in bl if x not in tl and x not in ("!", "#", "#p", "#n", "#t")]
        added = [x for x in t if x.lower() not in bl]
        self._edits = (removed, added)

    def with_edits(self, line):
        rem, add = self._edits
        if not rem and not add:
            return line
        t = [x for x in self._tok(line) if x.lower() not in rem]
        have = {x.lower() for x in t}
        t += [x for x in add if x.lower() not in have]
        return " ".join(t)

    def _route_edited(self, *_):
        self._edits_from(self._last_auto, self.route.text())
        self._typing = True
        try:
            self.refresh()
        finally:
            self._typing = False

    def reset_route(self):
        self._edits = ([], [])
        self.refresh()

    def _parts(self, mol=None, conf_id=None):
        mol = mol if mol is not None else self.mol
        conf_id = self.conf_id if conf_id is None else conf_id
        syms = [a.GetSymbol() for a in mol.GetAtoms()]
        xyz = mol.GetConformer(conf_id).GetPositions()
        opts = {"nstates": self.nstates.value(), "root": self.root.value(), "triplets": self.triplets.isChecked(),
                "irc_points": self.irc.value(), "scan_atoms": self.scan_atoms.text(),
                "scan_steps": self.scan_steps.value(), "scan_step": self.scan_step.value(),
                "cas_nel": self.cas_nel.value(), "cas_norb": self.cas_norb.value(),
                "cas_nroots": self.cas_nroots.value(), "nevpt2": self.nevpt2.isChecked(),
                "cas_start": self.cas_start.currentData(), "cas_moinp": self.cas_moinp.text(),
                "sp_method": self.sp_method.currentText()}
        model = {"no solvent": "none"}.get(self.model.currentText(), self.model.currentText())
        job = self.job.currentData()
        if job == "custom":
            return (self.route.text() or ("#p " if self.program == "Gaussian" else "! ")), "", []
        return I.build(self.program, job, self.method.currentText(), model, self.solvent.currentText(), opts,
                       syms, xyz, self.mult.value(), self.charge.value())

    def _after(self, built_after=None):
        if built_after is None:
            try:
                built_after = self._parts()[1]
            except ValueError:
                built_after = ""
        return "\n".join(x for x in (built_after, self.extra.toPlainText().strip()) if x)

    def text(self, path=None, mol=None, conf_id=None, name=None):
        mol = mol if mol is not None else self.mol
        conf_id = self.conf_id if conf_id is None else conf_id
        line, after, notes = self._parts(mol, conf_id)
        line = self.with_edits(line)
        extra = self._after(after)
        jobname = name or (os.path.splitext(os.path.basename(path))[0] if path else
                           safe_name(self.title.text() or core.formula_and_mass(mol)[0]))
        extra = extra.replace("JOBNAME", jobname)
        line = line.replace("JOBNAME", jobname)
        if self.program == "Gaussian":
            chk = ""
            if self.chk.isChecked():
                chk = (name or (os.path.splitext(os.path.basename(path))[0] if path else
                                core.formula_and_mass(mol)[0])) + ".chk"
            return core.gaussian_input(mol, conf_id, line, self.charge.value(), self.mult.value(),
                                       self.nprocs.value(), self.mem.text().strip(), chk,
                                       self.title.text(), extra)
        xyzname = None
        if self.chk.isChecked():
            xyzname = (os.path.splitext(os.path.basename(path))[0] if path else (name or "structure")) + ".xyz"
        mult = self.mult.value()
        if self.job.currentData() == "diradical" and mult == 1:
            mult = 3                    # ORCA BrokenSym: give the high-spin state; the singlet is made from it
        return core.orca_input(mol, conf_id, line, self.charge.value(), mult, self.nprocs.value(),
                               self.mem.value(), extra, self.title.text(), xyzname)

    def refresh(self, *_):
        if self._busy:
            return
        try:
            line, after, notes = self._parts()
            if self.job.currentData() != "custom":
                self._last_auto = line
            if not self._typing:
                self.route.setText(self.with_edits(line) if self.job.currentData() != "custom" else line)
            if any(self._edits):
                rem, add = self._edits
                notes = list(notes) + ["your keyword edits are kept" +
                                       (f" (removed: {' '.join(rem)})" if rem else "") +
                                       (f" (added: {' '.join(add)})" if add else "") + " – ↺ to undo"]
            self.preview.setPlainText(self.text())
            self.notes.setText(" · ".join(notes))
            self.notes.setStyleSheet("color:#2e6f95")
        except ValueError as ex:
            self.notes.setText(str(ex))
            self.notes.setStyleSheet("color:#c62828")
        nelec = sum(a.GetAtomicNum() for a in self.mol.GetAtoms()) - self.charge.value()
        bad = (nelec % 2 == 0) != (self.mult.value() % 2 == 1)
        self.mult.setStyleSheet("background:#ffd6d6" if bad else "")
        self.mult.setToolTip(f"{nelec} electrons" + (" – impossible multiplicity!" if bad else ""))

    def _main(self):
        w = self.parent()
        while w is not None and not hasattr(w, "open_remote"):
            w = w.parent() if hasattr(w, "parent") else None
        if w is None:
            from PySide6.QtWidgets import QApplication
            w = next((t for t in QApplication.topLevelWidgets() if hasattr(t, "open_remote")), None)
        return w

    def ext(self):
        return ".gjf" if self.program == "Gaussian" else ".inp"

    def run_program(self):
        """Cluster program for the Jobs tab: EPR runs with ORCA 5 (as runorca504.sh)."""
        if self.program != "Gaussian" and self.job.currentData() == "epr":
            return "ORCA 5"
        return self.program

    # ------------------------------------------------------------------ actions
    def copy(self):
        from . import clipboard as clip
        clip.write_text(self.preview.toPlainText())
        self._remember()

    def save(self):
        last = self.st.value("lastdir", os.path.expanduser("~"))
        name = self.job_name() + self.ext()
        flt = "Gaussian input (*.gjf *.com);;All files (*)" if self.program == "Gaussian" else \
            "ORCA input (*.inp);;All files (*)"
        path, _ = QFileDialog.getSaveFileName(self, f"Save {self.program} input", os.path.join(last, name), flt)
        if not path:
            return
        self.st.setValue("lastdir", os.path.dirname(path))
        txt = self.preview.toPlainText()
        if txt == self.text():
            txt = self.text(path)          # %chk / xyzfile named after the chosen file
        self._write(path, txt)
        if self.program != "Gaussian" and self.chk.isChecked():
            xyz = os.path.join(os.path.dirname(path), os.path.splitext(os.path.basename(path))[0] + ".xyz")
            with open(xyz, "w", newline="\n") as fh:
                fh.write(core.xyz_block(self.mol, self.conf_id, self.title.text() or "Mol3D Bridge"))
        self._remember()
        self.accept()

    def _write(self, path, txt):
        if self.program == "Gaussian" and not txt.endswith("\n\n"):
            txt = txt.rstrip("\n") + "\n\n"
        with open(path, "w", newline="\n") as fh:
            fh.write(txt)

    def job_name(self):
        """Job / file name: the Title of this window (else the structure's name, else the formula)."""
        return safe_name(self.title.text().strip() or getattr(self.parent(), "name_hint", "") or
                         core.formula_and_mass(self.mol)[0])

    def submit(self):
        if self.program != "Gaussian" and self.chk.isChecked():
            return QMessageBox.information(self, "Submit", "Untick '* xyzfile' to submit – the coordinates must "
                                                           "be in the input.")
        name = self.job_name()
        self._remember()
        txt = self.preview.toPlainText()
        if self.program == "Gaussian" and txt == self.text():
            txt = self.text(name=name)
        self._main().open_remote({"text": txt, "filename": name + self.ext(), "program": self.run_program()})
        self.accept()

    def several(self):
        """The same calculation for many structures."""
        d = SeveralDialog(self)
        if not d.exec():
            return
        items, errors = [], []
        if d.r_conf.isChecked():
            stem = self.job_name()
            for c in self.mol.GetConformers():
                nm = f"{stem}_conf{c.GetId() + 1:02d}"
                try:
                    items.append((nm, self.text(mol=self.mol, conf_id=c.GetId(), name=nm)))
                except ValueError as ex:
                    errors.append(f"{nm}: {ex}")
        else:
            for p in d.files:
                nm = safe_name(os.path.basename(p))
                try:
                    m = _load_structure(p)
                    if m.GetNumAtoms() != self.mol.GetNumAtoms() and self.job.currentData() == "scan":
                        raise ValueError("different molecule – scan atoms would not fit")
                    items.append((nm, self.text(mol=m, conf_id=m.GetConformer().GetId(), name=nm)))
                except Exception as ex:  # noqa: BLE001
                    errors.append(f"{os.path.basename(p)}: {ex}")
        if not items:
            return QMessageBox.warning(self, "Inputs", "Nothing to write.\n" + "\n".join(errors))
        self._remember()
        if d.r_save.isChecked():
            folder = QFileDialog.getExistingDirectory(self, "Folder for the inputs", self.st.value("lastdir", ""))
            if not folder:
                return
            for nm, txt in items:
                self._write(os.path.join(folder, nm + self.ext()), txt)
            QMessageBox.information(self, "Inputs", f"{len(items)} inputs written to {folder}." +
                                    ("\n\nSkipped:\n" + "\n".join(errors) if errors else ""))
        else:
            self._main().open_remote({"batch": [(nm + self.ext(), txt) for nm, txt in items],
                                       "program": self.run_program()})
            if errors:
                QMessageBox.warning(self, "Inputs", "Skipped:\n" + "\n".join(errors))
            self.accept()


def _load_structure(path):
    """Any structure file Mol3D Bridge reads (xyz, mol, sdf, pdb, Gaussian/ORCA input or output)."""
    from . import qcout, readers
    low = path.lower()
    if low.endswith((".out", ".log")):
        r = qcout.load(path)
        from .calc_panel import mol_for
        return mol_for(r)
    kind = readers.kind_of(path)
    if kind in ("gaussian_input", "orca_input", "turbomole", "xyz"):
        st, _ = readers.read(path)
        m = core.mol_from_xyz(st.xyz(), charge=st.charge)
        if m is None:
            raise ValueError("atoms could not be read")
        return m
    return core.load_file(path)


class SeveralDialog(QDialog):
    def __init__(self, parent):
        super().__init__(parent)
        self.setWindowTitle("Several structures")
        self.files = []
        n = parent.mol.GetNumConformers()
        lay = QVBoxLayout(self)
        lay.addWidget(QLabel("<b>The same calculation, the same settings, for</b>"))
        self.r_conf = QRadioButton(f"all {n} conformers of the structure on screen")
        self.r_files = QRadioButton("these structure files (xyz, mol, sdf, inputs, outputs):")
        self.r_conf.setChecked(n > 1)
        self.r_files.setChecked(n <= 1)
        self.r_conf.setEnabled(n > 1)
        lay.addWidget(self.r_conf)
        row = QHBoxLayout()
        row.addWidget(self.r_files)
        b = QPushButton("Choose files…")
        b.clicked.connect(self._pick)
        row.addWidget(b)
        lay.addLayout(row)
        self.lbl = QLabel("")
        self.lbl.setStyleSheet("color:#555")
        lay.addWidget(self.lbl)
        lay.addWidget(QLabel("<b>and</b>"))
        self.r_save = QRadioButton("save the inputs in a folder")
        self.r_submit = QRadioButton("submit them all on the cluster (one job each)")
        self.r_save.setChecked(True)
        lay.addWidget(self.r_save)
        lay.addWidget(self.r_submit)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self._ok)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)

    def _pick(self):
        fs, _ = QFileDialog.getOpenFileNames(self, "Structures", "", "Structures (*.xyz *.mol *.sdf *.pdb *.mol2 "
                                             "*.gjf *.com *.inp *.out *.log);;All files (*)")
        if fs:
            self.files = fs
            self.r_files.setChecked(True)
            self.lbl.setText(f"{len(fs)} files: " + ", ".join(os.path.basename(f) for f in fs[:6]) +
                             (" …" if len(fs) > 6 else ""))

    def _ok(self):
        if self.r_files.isChecked() and not self.files:
            return QMessageBox.information(self, "Several structures", "Choose the files first.")
        self.accept()


class GaussianInputDialog(InputDialog):
    program = "Gaussian"


class OrcaInputDialog(InputDialog):
    program = "ORCA"
