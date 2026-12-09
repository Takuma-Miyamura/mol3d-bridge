"""Diradical character from natural-orbital occupation numbers.

Occupations come from
* an unrestricted (broken-symmetry) .fchk or Molden file: UHF/UKS natural orbitals (UNOs) of the total density,
  computed here from the alpha and beta MO coefficients (no overlap integrals needed: the beta MOs are expressed
  in the orthonormal alpha-MO basis);
* a Molden file of natural orbitals (fractional Occup=, e.g. orca_2mkl of .mp2nat / .unso / CASSCF .gbw);
* an ORCA output (the last block of "N[ i] = occ" lines – CASSCF or MP2 natural orbitals);
* a Gaussian log with pop=naturalorbital ("Eigenvalues --" rows of the natural orbitals).

Indices (Yamaguchi): T_i = (n_HONO−i − n_LUNO+i)/2, y_i = 1 − 2T_i/(1 + T_i²); 0 = closed shell, 1 = pure
diradical. Number of unpaired electrons: Head-Gordon N_U = Σ min(n, 2 − n); Takatsuka N_D = Σ n(2 − n).
"""
from __future__ import annotations

import os
import re
from dataclasses import dataclass, field

import numpy as np


@dataclass
class Occupations:
    occ: np.ndarray                 # natural occupation numbers, descending
    source: str
    kind: str                       # "UNO", "natural orbitals", "active space"
    notes: list = field(default_factory=list)


@dataclass
class Indices:
    y: list                          # y0, y1, …
    n_hono: list                     # occupations HONO, HONO-1, …
    n_luno: list                     # LUNO, LUNO+1, …
    nu_hg: float                     # Head-Gordon unpaired electrons
    nd_tak: float                    # Takatsuka odd electrons
    n_el: int


# ----------------------------------------------------------------------------- occupations
def uno_occupations(mo_a, mo_b, n_alpha, n_beta):
    """UHF natural-orbital occupations of the total density, S-free.
    mo_a, mo_b: (nmo, nbf) coefficient rows (any AO normalization, the same for both spins)."""
    Ca, Cb = np.asarray(mo_a, float), np.asarray(mo_b, float)
    # beta MOs in the orthonormal alpha-MO basis: Cb^T = Ca^T M  (exact when both span the same AO subspace)
    M, *_ = np.linalg.lstsq(Ca.T, Cb.T, rcond=None)
    Mb = M[:, :n_beta]
    D = Mb @ Mb.T
    D[np.arange(n_alpha), np.arange(n_alpha)] += 1.0
    occ = np.linalg.eigvalsh(0.5 * (D + D.T))
    return np.clip(np.sort(occ)[::-1], 0.0, 2.0)


def from_wavefunction(wf):
    if wf.mo_b is None:
        raise ValueError("This wavefunction is restricted (closed shell): every occupation is 2 or 0, y0 = 0. "
                         "Run a broken-symmetry UHF / UKS calculation (guess=mix, or ORCA BrokenSym) and open "
                         "that file.")
    occ = uno_occupations(wf.mo_a, wf.mo_b, wf.n_alpha, wf.n_beta)
    return Occupations(occ, wf.source or "", "UNO (UHF/UKS natural orbitals)")


def _molden_occ(path):
    """(alpha occupations, beta occupations) from a Molden file's Occup= lines."""
    a, b, spin = [], [], "alpha"
    with open(path, encoding="utf-8", errors="replace") as fh:
        for l in fh:
            s = l.strip()
            m = re.match(r"(?i)^spin\s*=\s*(\w+)", s)
            if m:
                spin = m.group(1).lower()
                continue
            m = re.match(r"(?i)^occup\s*=\s*([-+0-9.eEdD]+)", s)
            if m:
                (b if spin.startswith("b") else a).append(float(m.group(1).replace("D", "E").replace("d", "e")))
    return np.array(a), np.array(b)


def from_molden(path):
    a, b = _molden_occ(path)
    if len(a) and not len(b):
        frac = np.any((a > 0.02) & (a < 1.98))
        if frac:
            return Occupations(np.sort(np.clip(a, 0, 2))[::-1], path, "natural orbitals (Molden Occup)")
        raise ValueError("This Molden file holds closed-shell orbitals (occupations 2 / 0 only): y0 = 0. Use "
                         "natural orbitals (orca_2mkl of a .mp2nat / CASSCF .gbw) or an unrestricted calculation.")
    from .readers import read_molden
    _, wf = read_molden(path)
    if wf is None:
        raise ValueError("No orbitals in this Molden file.")
    return from_wavefunction(wf)


def from_orca_out(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = fh.read().splitlines()
    blocks, cur = [], []
    pat = re.compile(r"^\s*N\[\s*(\d+)\](?:\([^)]*\))?\s*=\s*([0-9]*\.[0-9]+)")
    for l in lines:
        m = pat.match(l)
        if m:
            cur.append(float(m.group(2)))
        elif cur:
            blocks.append(cur)
            cur = []
    if cur:
        blocks.append(cur)
    blocks = [b for b in blocks if len(b) >= 2]
    if not blocks:
        raise ValueError("No natural-orbital occupations (N[ i] = …) found in this ORCA output. Use a CASSCF or "
                         "MP2-natural-orbital job, or open the .molden / .fchk of a broken-symmetry run.")
    occ = np.sort(np.clip(np.array(blocks[-1]), 0, 2))[::-1]
    kind = "active space (CASSCF)" if "CASSCF" in "\n".join(lines[:4000]) else "natural orbitals"
    return Occupations(occ, path, kind)


def from_gaussian_log(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    k = text.rfind("Natural Orbital Coefficients")
    if k < 0:
        raise ValueError("No natural orbitals in this Gaussian log – add pop=naturalorbital (UHF/UKS) or open the "
                         ".fchk of a broken-symmetry run.")
    occ = []
    for l in text[k:].splitlines()[1:]:
        if "Eigenvalues --" in l:
            occ += [float(x) for x in re.findall(r"-?\d+\.\d+", l.split("--", 1)[1])]
        elif occ and re.match(r"^\s*(Density Matrix|Condensed|Alpha|Beta|\s*$)", l) and "Eigen" not in l and \
                not re.match(r"^\s+\d", l):
            if l.strip() == "" or "Density" in l or "Condensed" in l:
                break
    if not occ:
        raise ValueError("Natural orbitals found but no occupations could be read.")
    return Occupations(np.sort(np.clip(np.array(occ), 0, 2))[::-1], path, "natural orbitals (pop=NO)")


def read(path):
    """Occupations from any supported file."""
    p = path.lower()
    if p.endswith((".fchk", ".fch")):
        from .volume import read_fchk
        return from_wavefunction(read_fchk(path))
    if p.endswith((".molden", ".molden.input", ".mkl")) or ".molden" in os.path.basename(p):
        return from_molden(path)
    with open(path, encoding="utf-8", errors="replace") as fh:
        head = fh.read(200_000)
    if "O   R   C   A" in head or "* O   R   C   A *" in head or "ORCA" in head[:5000]:
        return from_orca_out(path)
    if "Gaussian" in head[:20000] or "Entering Gaussian System" in head:
        return from_gaussian_log(path)
    raise ValueError("Unknown file: open a .fchk, .molden, ORCA .out or Gaussian .log.")


# ----------------------------------------------------------------------------- indices
def yamaguchi(n_hono, n_luno):
    T = (n_hono - n_luno) / 2.0
    return 1.0 - 2.0 * T / (1.0 + T * T)


def indices(o: Occupations, k=3):
    occ = np.asarray(o.occ, float)
    n_el = int(round(float(occ.sum())))
    h = n_el // 2 - 1                         # HONO (0-based, descending order); odd counts: the singly occupied
    if n_el % 2:                              # one sits between, use the pair around it
        h = n_el // 2 - 1
    lu = h + 1 + (n_el % 2)
    ys, nh, nl = [], [], []
    for i in range(k):
        a, b = h - i, lu + i
        if a < 0 or b >= len(occ):
            break
        nh.append(float(occ[a]))
        nl.append(float(occ[b]))
        ys.append(float(yamaguchi(occ[a], occ[b])))
    nu = float(np.sum(np.minimum(occ, 2.0 - occ)))
    nd = float(np.sum(occ * (2.0 - occ)))
    return Indices(ys, nh, nl, nu, nd, n_el)


def report_html(o: Occupations, ix: Indices):
    rows = "".join(f"<tr><td>y{i}</td><td align=right>{y:.3f}</td><td align=right>{a:.4f}</td>"
                   f"<td align=right>{b:.4f}</td></tr>" for i, (y, a, b) in enumerate(zip(ix.y, ix.n_hono, ix.n_luno)))
    return (f"<p><b>{os.path.basename(o.source)}</b> – {o.kind}, {ix.n_el} electrons"
            f"{' in the active space' if 'active' in o.kind else ''}</p>"
            "<table cellpadding=3><tr><th></th><th>y<sub>i</sub></th><th>n(HONO−i)</th><th>n(LUNO+i)</th></tr>"
            f"{rows}</table>"
            f"<p>Unpaired electrons: N<sub>U</sub> (Head-Gordon) = {ix.nu_hg:.3f}, "
            f"N<sub>D</sub> (Takatsuka) = {ix.nd_tak:.3f}</p>")


# ----------------------------------------------------------------------------- window
def open_diradical(main, path=None):
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import (QApplication, QDialog, QDialogButtonBox, QFileDialog, QHBoxLayout, QLabel,
                                   QLineEdit, QMessageBox, QPushButton, QTableWidget, QTableWidgetItem,
                                   QVBoxLayout)
    from .plot import Plot

    class Dlg(QDialog):
        def __init__(self):
            super().__init__(main)
            self.setWindowTitle("Diradical character")
            self.resize(760, 640)
            lay = QVBoxLayout(self)
            row = QHBoxLayout()
            b = QPushButton("Open a result…")
            b.setToolTip(".fchk / .molden of a broken-symmetry UHF/UKS run, ORCA CASSCF or MP2-natural-orbital "
                         "output, Gaussian log with pop=naturalorbital")
            b.clicked.connect(self.pick)
            row.addWidget(b)
            row.addWidget(QLabel("Label (e.g. ring size n):"))
            self.label = QLineEdit()
            self.label.setMaximumWidth(120)
            row.addWidget(self.label)
            add = QPushButton("Add to series")
            add.clicked.connect(self.add)
            row.addWidget(add)
            row.addStretch()
            lay.addLayout(row)
            self.info = QLabel("Open a result file. Occupations near 1 mean diradical character.")
            self.info.setWordWrap(True)
            self.info.setTextFormat(Qt.RichText)
            lay.addWidget(self.info)
            self.tbl = QTableWidget(0, 6)
            self.tbl.setHorizontalHeaderLabels(["Label", "y0", "y1", "N_U", "N_D", "File"])
            self.tbl.horizontalHeader().setStretchLastSection(True)
            lay.addWidget(self.tbl, 1)
            self.plot = Plot()
            self.plot.setMinimumHeight(220)
            lay.addWidget(self.plot, 1)
            bb = QDialogButtonBox(QDialogButtonBox.Close)
            from .guide import guide_button
            bb.addButton(guide_button(self, "diradical"), QDialogButtonBox.HelpRole)
            cp = bb.addButton("Copy table", QDialogButtonBox.ActionRole)
            rm = bb.addButton("Remove row", QDialogButtonBox.ActionRole)
            cp.clicked.connect(self.copy)
            rm.clicked.connect(self.remove)
            bb.rejected.connect(self.close)
            lay.addWidget(bb)
            self.cur = None
            self.series = []
            self.st = main.st
            self._load_series()

        def pick(self):
            p, _ = QFileDialog.getOpenFileName(self, "Result with natural orbitals", self.st.value("lastdir", ""),
                                               "Results (*.fchk *.fch *.molden *.molden.input *.out *.log);;"
                                               "All files (*)")
            if p:
                self.load(p)

        def load(self, p):
            try:
                o = read(p)
                ix = indices(o)
            except Exception as ex:  # noqa: BLE001
                return QMessageBox.warning(self, "Diradical character", str(ex))
            self.cur = (o, ix)
            self.info.setText(report_html(o, ix))
            if not self.label.text():
                nums = re.findall(r"\d+(?:\.\d+)?", os.path.splitext(os.path.basename(p))[0])
                self.label.setText(nums[-1] if nums else os.path.splitext(os.path.basename(p))[0])

        def add(self):
            if self.cur is None:
                return
            o, ix = self.cur
            self.series.append({"label": self.label.text().strip() or str(len(self.series) + 1),
                                "y0": ix.y[0] if ix.y else 0.0, "y1": ix.y[1] if len(ix.y) > 1 else None,
                                "nu": ix.nu_hg, "nd": ix.nd_tak, "file": os.path.basename(o.source)})
            self.label.clear()
            self._save_series()
            self._fill()

        def remove(self):
            r = self.tbl.currentRow()
            if 0 <= r < len(self.series):
                self.series.pop(r)
                self._save_series()
                self._fill()

        def _fill(self):
            self.tbl.setRowCount(len(self.series))
            for i, s in enumerate(self.series):
                y1 = "–" if s.get("y1") is None else f"{s['y1']:.3f}"
                for c, v in enumerate((s["label"], f"{s['y0']:.3f}", y1, f"{s['nu']:.3f}",
                                       f"{s['nd']:.3f}", s["file"])):
                    it = QTableWidgetItem(v)
                    it.setFlags(it.flags() & ~Qt.ItemIsEditable)
                    self.tbl.setItem(i, c, it)
            pts = []
            for k, s in enumerate(self.series):
                try:
                    x = float(s["label"])
                except ValueError:
                    x = float(k + 1)
                pts.append((x, s["y0"]))
            pts.sort()
            ordered = sorted(self.series, key=lambda s: _num(s["label"]))
            if pts:
                xs = np.array([p[0] for p in pts])
                series = [{"x": xs, "y": np.array([s["y0"] for s in ordered]), "name": "y0", "kind": "line",
                           "points": True, "color": "#1e88e5", "width": 2.0}]
                if any(s.get("y1") is not None for s in ordered):
                    series.append({"x": xs, "y": np.array([np.nan if s.get("y1") is None else s["y1"]
                                                           for s in ordered]), "name": "y1", "kind": "line",
                                   "points": True, "color": "#e65100"})
                self.plot.set(series, xlabel="label (e.g. ring size n)", ylabel="diradical index", yrange=(0, 1))
            else:
                self.plot.set([])

        def copy(self):
            lines = ["label\ty0\ty1\tN_U\tN_D\tfile"] + [
                f"{s['label']}\t{s['y0']:.4f}\t{_fmt(s.get('y1'))}\t{s['nu']:.4f}\t{s['nd']:.4f}\t{s['file']}"
                for s in self.series]
            QApplication.clipboard().setText("\n".join(lines))

        def _save_series(self):
            import json
            self.st.setValue("diradical/series", json.dumps(self.series))

        def _load_series(self):
            import json
            try:
                self.series = json.loads(self.st.value("diradical/series", "") or "[]")
            except ValueError:
                self.series = []
            self._fill()

    d = getattr(main, "diradical_win", None)
    if d is None:
        d = main.diradical_win = Dlg()
    d.show()
    d.raise_()
    if path:
        d.load(path)
    return d


def _fmt(v):
    return "" if v is None else f"{v:.4f}"


def _num(s):
    try:
        return float(s)
    except ValueError:
        return 1e9
