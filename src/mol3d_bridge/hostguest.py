"""Host–guest binding: place or dock a guest (ORCA DOCKER), counterpoise-corrected binding energies
(Gaussian counterpoise=2; ORCA: five single points with ghost atoms in one $new_job input), and a reader that
turns the finished output into ΔE, BSSE and ΔE(CP).

Boys–Bernardi: ΔE(CP) = E(AB) − E(A in AB basis) − E(B in AB basis), all at the complex geometry;
BSSE = [E(A) + E(B)] − [E(A in AB basis) + E(B in AB basis)] (monomers at the complex geometry)."""
from __future__ import annotations

import os
import re
from dataclasses import dataclass

import numpy as np
from rdkit import Chem

from . import core

KCAL = 627.509474
MARK = "# Mol3D Bridge binding energy"


# ----------------------------------------------------------------------------- fragments
def fragments(mol):
    """Disconnected parts (ghost atoms left out), largest first."""
    frags = [list(f) for f in Chem.GetMolFrags(mol, sanitizeFrags=False)]
    frags = [[a for a in f if mol.GetAtomWithIdx(a).GetAtomicNum() > 0] for f in frags]
    return sorted([f for f in frags if f], key=len, reverse=True)


def host_guest(mol):
    fr = fragments(mol)
    if len(fr) < 2:
        return None
    host = fr[0]
    guest = sorted(a for f in fr[1:] for a in f)
    return host, guest


def charge_mult(mol, atoms):
    q = sum(mol.GetAtomWithIdx(a).GetFormalCharge() for a in atoms)
    rad = sum(mol.GetAtomWithIdx(a).GetNumRadicalElectrons() for a in atoms)
    ne = sum(mol.GetAtomWithIdx(a).GetAtomicNum() for a in atoms) - q
    m = rad + 1
    if (ne % 2 == 0) != (m % 2 == 1):
        m = 2 if ne % 2 else 1
    return q, m


def submol(mol, atoms, conf_id=0):
    """The atoms as a molecule of their own (one conformer)."""
    keep = set(atoms)
    rw = Chem.RWMol(Chem.Mol(mol, confId=int(conf_id)))
    for a in sorted((a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in keep), reverse=True):
        rw.RemoveAtom(a)
    m = rw.GetMol()
    m.UpdatePropertyCache(strict=False)
    return m


def place_guest(host, guest):
    """Combine host and guest with the guest's center on the host's center (the cavity of a ring), turned so
    that its longest axis lies in the host's mean plane. Returns (complex, host atoms, guest atoms)."""
    hp = host.GetConformer().GetPositions()
    gp = guest.GetConformer().GetPositions()
    hc, gc = hp.mean(axis=0), gp.mean(axis=0)
    _, _, vh = np.linalg.svd(hp - hc)
    _, _, vg = np.linalg.svd(gp - gc)
    R = vh.T @ vg                        # guest principal axes onto the host's
    if np.linalg.det(R) < 0:
        vg[2] *= -1
        R = vh.T @ vg
    new = (gp - gc) @ R.T + hc
    g = Chem.Mol(guest)
    conf = g.GetConformer()
    for i, xyz in enumerate(new):
        conf.SetAtomPosition(i, xyz.tolist())
    c = Chem.CombineMols(host, g)
    c = Chem.Mol(c)
    c.UpdatePropertyCache(strict=False)
    nh = host.GetNumAtoms()
    return c, list(range(nh)), list(range(nh, c.GetNumAtoms()))


# ----------------------------------------------------------------------------- inputs
def docker_input(mol, host, guest, guest_file, conf_id=0, level="GFN2-xTB", fix_host=False, nprocs=4,
                 charges=None):
    """ORCA 6 DOCKER: the host in the input, the guest in its own .xyz. → (input text, guest xyz text)."""
    (qh, mh), (qg, mg) = charges or (charge_mult(mol, host), charge_mult(mol, guest))
    kw = {"GFN2-xTB": "! XTB", "GFN-FF": "! DOCK(GFN-FF)", "quick": "! QUICKDOCK"}[level]
    hm, gm = submol(mol, host, conf_id), submol(mol, guest, conf_id)
    lines = [f"# host–guest docking written by Mol3D Bridge ({len(host)} host atoms, {len(guest)} guest atoms)",
             kw] + ([f"%pal nprocs {nprocs} end"] if nprocs > 1 else []) + ["%DOCKER", f'  GUEST "{guest_file}"']
    if fix_host:
        lines.append("  FIXHOST TRUE")
    lines += ["END", "", f"* xyz {qh} {mh}"] + core.xyz_lines(hm, 0) + ["*", ""]
    gx = core.xyz_block(gm, 0, f"{qg} {mg}")
    return "\n".join(lines), gx


def gaussian_cp_input(mol, host, guest, method, conf_id=0, opt=False, nprocs=4, mem="4GB", chk="", title="",
                      charges=None, solvent_kw=""):
    """Gaussian counterpoise=2 input with Fragment= labels (complex charge/mult, then host, then guest)."""
    (qh, mh), (qg, mg) = charges or (charge_mult(mol, host), charge_mult(mol, guest))
    q = qh + qg
    unp = (mh - 1) + (mg - 1)
    m = unp + 1
    conf = mol.GetConformer(conf_id)
    frag = {a: 1 for a in host}
    frag.update({a: 2 for a in guest})
    route = " ".join(x for x in ("#p", method, "opt" if opt else "", "counterpoise=2", solvent_kw) if x)
    L = [x for x in (f"%chk={chk}" if chk else "", f"%nprocshared={nprocs}" if nprocs > 1 else "",
                     f"%mem={mem}" if mem else "") if x]
    L += [route, "", title or f"{MARK}: host {len(host)} atoms (fragment 1), guest {len(guest)} atoms (fragment 2)",
          "", f"{q} {m} {qh} {mh} {qg} {mg}"]
    for a in sorted(frag):
        p = conf.GetAtomPosition(a)
        L.append(f" {mol.GetAtomWithIdx(a).GetSymbol()}(Fragment={frag[a]}) {p.x:14.8f} {p.y:14.8f} {p.z:14.8f}")
    return "\n".join(L) + "\n\n"


def orca_cp_input(mol, host, guest, keywords, conf_id=0, nprocs=4, maxcore=2000, charges=None, solvent_kw=""):
    """Five single points in one ORCA input: complex; host and guest each with the partner's ghost atoms
    (Sym:), and host and guest alone – all at the complex geometry."""
    (qh, mh), (qg, mg) = charges or (charge_mult(mol, host), charge_mult(mol, guest))
    q, m = qh + qg, (mh - 1) + (mg - 1) + 1
    conf = mol.GetConformer(conf_id)

    def line(a, ghost=False):
        p = conf.GetAtomPosition(a)
        sym = mol.GetAtomWithIdx(a).GetSymbol() + (":" if ghost else "")
        return f"  {sym:<3s} {p.x:14.8f} {p.y:14.8f} {p.z:14.8f}"

    kw = " ".join(x for x in ("!", keywords.strip().lstrip("!").strip(), solvent_kw) if x)
    jobs = [("complex", q, m, [line(a) for a in host] + [line(a) for a in guest]),
            ("host in the complex basis (guest atoms as ghosts)", qh, mh,
             [line(a) for a in host] + [line(a, True) for a in guest]),
            ("guest in the complex basis (host atoms as ghosts)", qg, mg,
             [line(a, True) for a in host] + [line(a) for a in guest]),
            ("host alone", qh, mh, [line(a) for a in host]),
            ("guest alone", qg, mg, [line(a) for a in guest])]
    out = [f"{MARK}: 5 single points – {len(host)} host atoms, {len(guest)} guest atoms"]
    for k, (what, qq, mm, xyz) in enumerate(jobs):
        if k:
            out += ["", "$new_job"]
        out += [f"# job {k + 1}: {what}", kw, f"%pal nprocs {nprocs} end" if nprocs > 1 else "%pal nprocs 1 end",
                f"%maxcore {maxcore}", "", f"* xyz {qq} {mm}"] + xyz + ["*"]
    return "\n".join(out) + "\n"


# ----------------------------------------------------------------------------- results
@dataclass
class Binding:
    program: str
    e_complex: float              # Eh
    de_raw: float                 # kcal/mol (negative = bound)
    de_cp: float                  # kcal/mol
    bsse: float                   # kcal/mol (positive)
    parts: dict
    source: str


def read_result(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    if "Counterpoise" in text and "Gaussian" in text[:20000]:
        corr = re.findall(r"Counterpoise:?\s*corrected energy\s*=\s*(-?\d+\.\d+)", text)
        bsse = re.findall(r"BSSE energy\s*=\s*(-?\d+\.\d+)", text)
        raw = re.findall(r"complexation energy\s*=\s*(-?\d+\.\d+)\s*kcal/mole\s*\(raw\)", text)
        cpd = re.findall(r"complexation energy\s*=\s*(-?\d+\.\d+)\s*kcal/mole\s*\(corrected\)", text)
        if not (corr and bsse and raw and cpd):
            raise ValueError("Counterpoise job found, but not finished (no corrected / complexation energies).")
        e_corr, b = float(corr[-1]), float(bsse[-1])
        return Binding("Gaussian", e_corr - b, float(raw[-1]), float(cpd[-1]), b * KCAL,
                       {"E(CP-corrected)": e_corr, "BSSE (Eh)": b}, path)
    e = [float(x) for x in re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)]
    if "O   R   C   A" in text or "ORCA" in text[:3000]:
        if len(e) < 5:
            raise ValueError(f"This ORCA output has {len(e)} of the 5 single points of a binding-energy job "
                             "(complex, host + ghosts, guest + ghosts, host, guest). Is it finished?")
        eab, ea_ab, eb_ab, ea, eb = e[-5:]
        return Binding("ORCA", eab, (eab - ea - eb) * KCAL, (eab - ea_ab - eb_ab) * KCAL,
                       ((ea + eb) - (ea_ab + eb_ab)) * KCAL,
                       {"E(complex)": eab, "E(host, complex basis)": ea_ab, "E(guest, complex basis)": eb_ab,
                        "E(host)": ea, "E(guest)": eb}, path)
    raise ValueError("Not a binding-energy output (Gaussian counterpoise=2, or the 5-step ORCA input from "
                     "Mol3D Bridge).")


def report_html(b: Binding):
    rows = "".join(f"<tr><td>{k}</td><td align=right>{v:.8f}</td></tr>" for k, v in b.parts.items())
    return (f"<p><b>{os.path.basename(b.source)}</b> ({b.program})</p>"
            f"<p style='font-size:13pt'>ΔE(CP) = <b>{b.de_cp:.2f}</b> kcal/mol &nbsp; "
            f"(uncorrected {b.de_raw:.2f}, BSSE {b.bsse:.2f})</p><table cellpadding=2>{rows}</table>"
            "<p style='color:#666'>Negative = bound. Energies at the complex geometry (no deformation energy, no "
            "thermal corrections).</p>")


def _read_guest(path):
    """A 3D structure from any file Mol3D Bridge reads (the last geometry of an output), or None."""
    low = path.lower()
    if low.endswith((".mol", ".sdf")):
        m = Chem.MolFromMolFile(path, removeHs=False)
        return m if m is not None and m.GetNumConformers() else None
    try:
        from . import readers
        if readers.kind_of(path):
            st, _ = readers.read(path)
            if not st.frames:
                return None
            return core.mol_from_xyz(st.xyz(-1), st.charge)
        from . import qcout
        r = qcout.load(path)
        return core.mol_from_xyz(r.xyz(-1), getattr(r, "charge", 0) or 0) if r.frames else None
    except Exception:  # noqa: BLE001
        return None


# ----------------------------------------------------------------------------- window
def open_hostguest(main):
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import (QApplication, QCheckBox, QComboBox, QDialog, QDialogButtonBox, QFileDialog,
                                   QFormLayout, QGroupBox, QHBoxLayout, QLabel, QLineEdit, QMessageBox,
                                   QPushButton, QSpinBox, QTableWidget, QTableWidgetItem, QTabWidget, QVBoxLayout,
                                   QWidget)
    from . import inputs as I
    from .input_dialog import safe_name

    class Dlg(QDialog):
        def __init__(self):
            super().__init__(main)
            self.setWindowTitle("Host–guest binding")
            self.resize(720, 600)
            self.st = main.st
            lay = QVBoxLayout(self)
            self.state = QLabel("")
            self.state.setWordWrap(True)
            self.state.setTextFormat(Qt.RichText)
            lay.addWidget(self.state)
            row = QHBoxLayout()
            b1 = QPushButton("Load guest from file…")
            b1.setToolTip("Put a guest (xyz / mol / sdf / any file Mol3D Bridge reads) in the center of the host "
                          "on screen")
            b1.clicked.connect(self.load_guest)
            b2 = QPushButton("Swap host / guest")
            b2.clicked.connect(self.swap)
            b3 = QPushButton("Re-read structure")
            b3.clicked.connect(self.refresh)
            for b in (b1, b2, b3):
                row.addWidget(b)
            row.addStretch()
            lay.addLayout(row)
            cm = QHBoxLayout()
            self.qh, self.mh, self.qg, self.mg = (QSpinBox() for _ in range(4))
            for w, lo, hi in ((self.qh, -20, 20), (self.mh, 1, 11), (self.qg, -20, 20), (self.mg, 1, 11)):
                w.setRange(lo, hi)
            for lab, w in (("Host charge", self.qh), ("mult", self.mh), ("Guest charge", self.qg), ("mult", self.mg)):
                cm.addWidget(QLabel(lab))
                cm.addWidget(w)
            cm.addStretch()
            lay.addLayout(cm)
            self.tabs = QTabWidget()
            lay.addWidget(self.tabs, 1)
            self._tab_dock()
            self._tab_cp()
            self._tab_results()
            bb = QDialogButtonBox(QDialogButtonBox.Close)
            from .guide import guide_button
            bb.addButton(guide_button(self, lambda: ("docker", "binding", "binding")[self.tabs.currentIndex()]), QDialogButtonBox.HelpRole)
            bb.rejected.connect(self.close)
            lay.addWidget(bb)
            self.swapped = False
            self.refresh()

        # ---- structure
        def refresh(self):
            m = main.mol
            self.hg = None
            if m is None:
                self.state.setText("No structure. Open or build the host (and guest) first.")
                return
            hg = host_guest(m)
            if hg is None:
                self.state.setText("<b>One molecule on screen</b> – that is the host. <i>Load guest from file…</i> "
                                   "places a guest in its center; then dock it (ORCA DOCKER) or move it by hand "
                                   "(E: edit atoms).")
                return
            h, g = hg
            if self.swapped:
                h, g = g, h
            self.hg = (h, g)
            fh = core.formula_and_mass(submol(m, h, main.view.conf_id))[0]
            fg = core.formula_and_mass(submol(m, g, main.view.conf_id))[0]
            self.state.setText(f"<b>Host</b> {fh} ({len(h)} atoms) &nbsp;·&nbsp; <b>Guest</b> {fg} ({len(g)} atoms) "
                               "– as on screen now.")
            for (q, mm), wq, wm in ((charge_mult(m, h), self.qh, self.mh), (charge_mult(m, g), self.qg, self.mg)):
                wq.setValue(q)
                wm.setValue(mm)

        def swap(self):
            self.swapped = not self.swapped
            self.refresh()

        def load_guest(self):
            if main.mol is None:
                return QMessageBox.information(self, "Host–guest", "Show the host first.")
            p, _ = QFileDialog.getOpenFileName(self, "Guest", self.st.value("lastdir", ""),
                                               "Structures (*.xyz *.mol *.sdf *.mol2 *.pdb *.log *.out *.fchk);;"
                                               "All files (*)")
            if not p:
                return
            try:
                g = _read_guest(p)
                if g is None:
                    raise ValueError("Could not read a structure.")
            except Exception as ex:  # noqa: BLE001
                return QMessageBox.warning(self, "Host–guest", f"{p}:\n{ex}")
            from . import builder as B
            host = B.single_conf(core.without_ghosts(main.mol), main.view.conf_id)
            c, _, _ = place_guest(host, B.single_conf(g, 0))
            main.builder_apply(c, "Guest placed in the center of the host – dock it, or move it (E) and "
                               "minimize.", [], keep_view=True)
            self.swapped = False
            self.refresh()

        def _charges(self):
            return (self.qh.value(), self.mh.value()), (self.qg.value(), self.mg.value())

        def _need(self):
            if self.hg is None:
                QMessageBox.information(self, "Host–guest", "Host and guest must both be on screen (two separate "
                                        "molecules). Load the guest from a file first.")
                return False
            return True

        def _name(self, suffix):
            base = safe_name(core.formula_and_mass(submol(main.mol, self.hg[0], main.view.conf_id))[0] + "_" +
                             core.formula_and_mass(submol(main.mol, self.hg[1], main.view.conf_id))[0])
            return f"{base}_{suffix}"

        # ---- docking
        def _tab_dock(self):
            w = QWidget()
            f = QFormLayout(w)
            info = QLabel("ORCA 6 DOCKER places the guest around the host many times, optimizes each pose with "
                          "GFN2-xTB (or GFN-FF) and keeps the best. Result: NAME.docker.xyz (best complex) and "
                          "NAME.docker.struc1.allopt.xyz (all poses) – open them here, then go to Binding energy.")
            info.setWordWrap(True)
            f.addRow(info)
            self.level = QComboBox()
            self.level.addItem("GFN2-xTB (normal)", "GFN2-xTB")
            self.level.addItem("GFN-FF (large hosts, faster)", "GFN-FF")
            self.level.addItem("Quick (fewer poses)", "quick")
            f.addRow("Level", self.level)
            self.fix = QCheckBox("Keep the host rigid (FIXHOST)")
            f.addRow(self.fix)
            row = QHBoxLayout()
            bs = QPushButton("Save input…")
            bs.clicked.connect(lambda: self.dock(False))
            bu = QPushButton("Submit to cluster…")
            bu.setStyleSheet("font-weight:bold")
            bu.clicked.connect(lambda: self.dock(True))
            row.addWidget(bs)
            row.addWidget(bu)
            row.addStretch()
            f.addRow(row)
            self.tabs.addTab(w, "1  Dock (ORCA DOCKER)")

        def dock(self, submit):
            if not self._need():
                return
            name = self._name("dock")
            gfile = name + "_guest.xyz"
            text, gx = docker_input(main.mol, *self.hg, gfile, main.view.conf_id, self.level.currentData(),
                                    self.fix.isChecked(), int(self.st.value("orca/nprocs", 4)), self._charges())
            self._out(name + ".inp", text, "ORCA", submit, {gfile: gx})

        # ---- counterpoise
        def _tab_cp(self):
            w = QWidget()
            f = QFormLayout(w)
            info = QLabel("Counterpoise-corrected binding energy at the geometry on screen (optimize the complex "
                          "first, or tick Optimize for Gaussian). Gaussian: counterpoise=2. ORCA: five single "
                          "points (complex, each partner with ghost atoms, each alone) in one input.")
            info.setWordWrap(True)
            f.addRow(info)
            self.prog = QComboBox()
            self.prog.addItems(["ORCA", "Gaussian"])
            self.method = QComboBox()
            self.method.setEditable(True)
            self.prog.currentTextChanged.connect(self._methods)
            f.addRow("Program", self.prog)
            f.addRow("Method", self.method)
            self.opt = QCheckBox("Optimize the complex in the same job (Gaussian: opt counterpoise=2)")
            f.addRow(self.opt)
            row = QHBoxLayout()
            bs = QPushButton("Save input…")
            bs.clicked.connect(lambda: self.cp(False))
            bu = QPushButton("Submit to cluster…")
            bu.setStyleSheet("font-weight:bold")
            bu.clicked.connect(lambda: self.cp(True))
            row.addWidget(bs)
            row.addWidget(bu)
            row.addStretch()
            f.addRow(row)
            self._methods("ORCA")
            self.tabs.addTab(w, "2  Binding energy")

        def _methods(self, prog):
            self.method.clear()
            if prog == "ORCA":
                self.method.addItems(["wB97X-D4 def2-TZVP", "r2SCAN-3c", "PBE0 D4 def2-TZVP",
                                      "DLPNO-CCSD(T) def2-TZVP def2-TZVP/C TightPNO", "B3LYP D3BJ def2-TZVP"])
            else:
                self.method.addItems(["wB97XD/def2TZVP", "B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ",
                                      "M062X/6-311+G(d,p)", "PBE1PBE/def2TZVP EmpiricalDispersion=GD3BJ"])
            self.opt.setEnabled(prog == "Gaussian")

        def cp(self, submit):
            if not self._need():
                return
            name = self._name("bind")
            cid = main.view.conf_id
            if self.prog.currentText() == "Gaussian":
                text = gaussian_cp_input(main.mol, *self.hg, self.method.currentText(), cid,
                                         self.opt.isChecked() and self.opt.isEnabled(),
                                         int(self.st.value("g16/nprocs", 4)), str(self.st.value("g16/mem", "4GB")),
                                         name + ".chk", charges=self._charges())
                self._out(name + ".gjf", text, "Gaussian", submit)
            else:
                text = orca_cp_input(main.mol, *self.hg, self.method.currentText(), cid,
                                     int(self.st.value("orca/nprocs", 4)), int(self.st.value("orca/maxcore", 2000)),
                                     self._charges())
                self._out(name + ".inp", text, "ORCA", submit)

        def _out(self, filename, text, program, submit, extra=None):
            if submit:
                d = None
                if extra:
                    import tempfile
                    d = tempfile.mkdtemp(prefix="mol3d_hg_")
                    for n, t in extra.items():
                        with open(os.path.join(d, n), "w", encoding="utf-8") as fh:
                            fh.write(t)
                main.open_remote({"text": text, "filename": filename, "program": program, "local_dir": d})
                return
            p, _ = QFileDialog.getSaveFileName(self, "Save input", os.path.join(self.st.value("lastdir", ""),
                                                                                filename))
            if not p:
                return
            with open(p, "w", encoding="utf-8") as fh:
                fh.write(text)
            for n, t in (extra or {}).items():
                with open(os.path.join(os.path.dirname(p), n), "w", encoding="utf-8") as fh:
                    fh.write(t)
            self.st.setValue("lastdir", os.path.dirname(p))
            main.statusBar().showMessage(f"Saved {p}" + (f" (+ {', '.join(extra)})" if extra else ""), 8000)

        # ---- results
        def _tab_results(self):
            w = QWidget()
            v = QVBoxLayout(w)
            row = QHBoxLayout()
            b = QPushButton("Open a finished binding job…")
            b.clicked.connect(self.read)
            row.addWidget(b)
            row.addWidget(QLabel("Label:"))
            self.label = QLineEdit()
            self.label.setPlaceholderText("e.g. guest name")
            self.label.setMaximumWidth(160)
            row.addWidget(self.label)
            add = QPushButton("Add to table")
            add.clicked.connect(self.add)
            row.addWidget(add)
            row.addStretch()
            v.addLayout(row)
            self.res = QLabel("Gaussian .log of a counterpoise=2 job, or the ORCA .out of the 5-step input.")
            self.res.setWordWrap(True)
            self.res.setTextFormat(Qt.RichText)
            v.addWidget(self.res)
            self.tbl = QTableWidget(0, 6)
            self.tbl.setHorizontalHeaderLabels(["Label", "ΔE(CP) kcal/mol", "ΔE raw", "BSSE", "Program", "File"])
            self.tbl.horizontalHeader().setStretchLastSection(True)
            v.addWidget(self.tbl, 1)
            row = QHBoxLayout()
            cp = QPushButton("Copy table")
            cp.clicked.connect(self.copy)
            rm = QPushButton("Remove row")
            rm.clicked.connect(self.remove)
            row.addWidget(cp)
            row.addWidget(rm)
            row.addStretch()
            v.addLayout(row)
            self.tabs.addTab(w, "3  Results")
            import json
            try:
                self.rows = json.loads(self.st.value("hostguest/rows", "") or "[]")
            except ValueError:
                self.rows = []
            self.cur = None
            self._fill()

        def read(self, path=None):
            p = path
            if not p:
                p, _ = QFileDialog.getOpenFileName(self, "Binding-energy output", self.st.value("lastdir", ""),
                                                   "Outputs (*.log *.out);;All files (*)")
            if not p:
                return
            try:
                b = read_result(p)
            except Exception as ex:  # noqa: BLE001
                return QMessageBox.warning(self, "Host–guest", str(ex))
            self.cur = b
            self.res.setText(report_html(b))
            if not self.label.text():
                self.label.setText(os.path.splitext(os.path.basename(p))[0])

        def add(self):
            if self.cur is None:
                return
            b = self.cur
            self.rows.append({"label": self.label.text().strip() or os.path.basename(b.source), "cp": b.de_cp,
                              "raw": b.de_raw, "bsse": b.bsse, "prog": b.program,
                              "file": os.path.basename(b.source)})
            self.label.clear()
            self._save()
            self._fill()

        def remove(self):
            r = self.tbl.currentRow()
            if 0 <= r < len(self.rows):
                self.rows.pop(r)
                self._save()
                self._fill()

        def _save(self):
            import json
            self.st.setValue("hostguest/rows", json.dumps(self.rows))

        def _fill(self):
            self.tbl.setRowCount(len(self.rows))
            for i, r in enumerate(self.rows):
                for c, v in enumerate((r["label"], f"{r['cp']:.2f}", f"{r['raw']:.2f}", f"{r['bsse']:.2f}",
                                       r["prog"], r["file"])):
                    it = QTableWidgetItem(v)
                    it.setFlags(it.flags() & ~Qt.ItemIsEditable)
                    self.tbl.setItem(i, c, it)

        def copy(self):
            lines = ["label\tdE_CP_kcal_mol\tdE_raw_kcal_mol\tBSSE_kcal_mol\tprogram\tfile"] + [
                f"{r['label']}\t{r['cp']:.3f}\t{r['raw']:.3f}\t{r['bsse']:.3f}\t{r['prog']}\t{r['file']}"
                for r in self.rows]
            QApplication.clipboard().setText("\n".join(lines))

    d = getattr(main, "hostguest_win", None)
    if d is None:
        d = main.hostguest_win = Dlg()
    else:
        d.refresh()
    d.show()
    d.raise_()
    return d
