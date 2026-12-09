"""One place for every calculation default: input files (Gaussian / ORCA), cluster jobs (cores, memory, time,
modules …), StrainViz and the programs that run on this PC. Stored in QSettings under defaults/…; saving also
puts the values into the windows (they then remember what was used last; their Defaults buttons bring these
values back). Export / import as JSON so a whole group can share one set."""
from __future__ import annotations

import json

from PySide6.QtWidgets import (QCheckBox, QComboBox, QDialog, QDialogButtonBox, QFileDialog, QFormLayout,
                               QGroupBox, QHBoxLayout, QLabel, QLineEdit, QMessageBox, QPlainTextEdit,
                               QScrollArea, QSpinBox, QTabWidget, QVBoxLayout, QWidget)

from . import calcjobs as J
from . import cluster as C
from . import inputs as I

PROGS_IN = ("Gaussian", "ORCA")
INPUT_FACTORY = {
    "Gaussian": {"job": "opt", "method": I.METHODS["Gaussian"][0], "model": "no solvent", "solvent": "water",
                 "nprocs": 4, "mem": "4GB", "chk": True},
    "ORCA": {"job": "opt", "method": I.METHODS["ORCA"][0], "model": "no solvent", "solvent": "water",
             "nprocs": 4, "mem": 2000, "chk": False},
}
LOCAL_FACTORY = {"xtb/threads": 4, "xtb/solvent": "none", "xtb/level": "normal", "eddb/cores": 0,
                 "ff": "MMFF94"}
SV_KEYS = ("engine", "theory", "orca_keywords", "cores", "memory", "time", "partition", "account", "module",
           "orca_module", "orca_command")
JOB_LABELS = {"cores": "Cores", "memory": "Memory", "time": "Time limit", "partition": "Partition",
              "account": "Account", "modules": "Modules", "workdir": "Folder on the cluster",
              "scratch": "Scratch folder", "command": "Program command"}
JOB_TIPS = {"cores": "SLURM --ntasks-per-node; the input gets the same (%NProcShared / %pal)",
            "memory": "SLURM --mem, e.g. 150gb – Gaussian gets 90 % as %Mem, ORCA 75 % per core as %maxcore",
            "time": "days-hours:minutes:seconds, e.g. 1-00:00:00",
            "partition": "empty = the cluster's default partition",
            "account": "empty unless your group uses a SLURM account",
            "modules": "one module per line (module load …)",
            "workdir": "where new job folders are made",
            "scratch": "everything except the results stays here (ORCA: .gbw, .hess …; Gaussian: .chk); empty = /scratch/$USER/JOBID",
            "command": "empty = g16 / ${ORCADIR}/bin/orca from the module"}


# ----------------------------------------------------------------------------- reading
def _get(st, key, factory):
    v = st.value(key, None)
    if v is None or v == "":
        return factory
    if isinstance(factory, bool):
        return v if isinstance(v, bool) else str(v).lower() in ("1", "true", "yes")
    if isinstance(factory, int):
        try:
            return int(v)
        except (TypeError, ValueError):
            return factory
    return str(v)


def input_defaults(st, program):
    p = "ORCA" if str(program).startswith("ORCA") else "Gaussian"
    return {k: _get(st, f"defaults/inp/{p}/{k}", f) for k, f in INPUT_FACTORY[p].items()}


def remember_last(st):
    return _get(st, "defaults/remember_last", True)


def calc_default(st, prog, key):
    return _get(st, f"defaults/calc/{prog}/{key}", J.DEFAULTS[prog][key])


def strainviz_default(st, key):
    return _get(st, f"defaults/strainviz/{key}", C.DEFAULT_SETTINGS[key])


def local_default(st, key):
    return _get(st, f"defaults/local/{key}", LOCAL_FACTORY[key])


def all_values(st):
    d = {"remember_last": remember_last(st),
         "inputs": {p: input_defaults(st, p) for p in PROGS_IN},
         "cluster": {p: {k: calc_default(st, p, k) for k in JOB_LABELS} for p in J.PROGRAMS},
         "strainviz": {k: strainviz_default(st, k) for k in SV_KEYS},
         "local": {k: local_default(st, k) for k in LOCAL_FACTORY}}
    return d


# ----------------------------------------------------------------------------- writing
def store(st, d):
    """Save a full / partial dict (as from all_values) and apply it to the 'current' keys the windows use."""
    if "remember_last" in d:
        st.setValue("defaults/remember_last", bool(d["remember_last"]))
    for p, vals in (d.get("inputs") or {}).items():
        if p not in INPUT_FACTORY:
            continue
        for k, v in vals.items():
            if k in INPUT_FACTORY[p]:
                st.setValue(f"defaults/inp/{p}/{k}", v)
    for p, vals in (d.get("cluster") or {}).items():
        if p not in J.DEFAULTS:
            continue
        for k, v in vals.items():
            if k in JOB_LABELS:
                st.setValue(f"defaults/calc/{p}/{k}", str(v))
    for k, v in (d.get("strainviz") or {}).items():
        if k in SV_KEYS:
            st.setValue(f"defaults/strainviz/{k}", str(v))
    for k, v in (d.get("local") or {}).items():
        if k in LOCAL_FACTORY:
            st.setValue(f"defaults/local/{k}", v)
    apply_now(st)


def apply_now(st):
    """Copy the defaults into the keys the windows start from."""
    for p in PROGS_IN:
        dv = input_defaults(st, p)
        key = f"inputdlg/{p}/last"
        try:
            last = json.loads(st.value(key, "") or "{}")
        except ValueError:
            last = {}
        last.update(dv)
        last["route"] = None
        st.setValue(key, json.dumps(last))
        if p == "Gaussian":
            st.setValue("g16/nprocs", dv["nprocs"]); st.setValue("g16/mem", dv["mem"]); st.setValue("g16/chk", dv["chk"])
        else:
            st.setValue("orca/nprocs", dv["nprocs"]); st.setValue("orca/maxcore", dv["mem"])
    for p in J.PROGRAMS:
        for k in JOB_LABELS:
            st.setValue(f"calc/{p}/{k}", calc_default(st, p, k))
    for k in SV_KEYS:
        st.setValue("cluster/job_" + k, strainviz_default(st, k))
    for k in ("xtb/threads", "xtb/solvent", "xtb/level", "eddb/cores", "ff"):
        st.setValue(k, local_default(st, k))


def reset(st, section=None):
    for grp in ({"inputs": "defaults/inp", "cluster": "defaults/calc", "strainviz": "defaults/strainviz",
                 "local": "defaults/local"}.get(section, "defaults"),):
        st.remove(grp)
    apply_now(st)


# ----------------------------------------------------------------------------- window
def _scroll(inner):
    sa = QScrollArea()
    sa.setWidgetResizable(True)
    sa.setWidget(inner)
    return sa


class DefaultsDialog(QDialog):
    """Settings ▸ Calculation defaults…"""

    def __init__(self, parent, st):
        super().__init__(parent)
        self.st = st
        self.setWindowTitle("Calculation defaults")
        self.resize(760, 720)
        self.w = {}
        lay = QVBoxLayout(self)
        intro = QLabel("The values every calculation window starts from – cores, memory, time, modules, methods. "
                       "<b>Save</b> also puts them into windows that are open. The windows then remember what you "
                       "used last; their <i>Defaults</i> button brings these values back.")
        intro.setWordWrap(True)
        lay.addWidget(intro)
        self.tabs = QTabWidget()
        lay.addWidget(self.tabs, 1)
        self._tab_inputs()
        self._tab_cluster()
        self._tab_strainviz()
        self._tab_local()
        bb = QDialogButtonBox(QDialogButtonBox.Save | QDialogButtonBox.Cancel)
        b_fac = bb.addButton("Factory values (this tab)", QDialogButtonBox.ResetRole)
        b_exp = bb.addButton("Export…", QDialogButtonBox.ActionRole)
        b_imp = bb.addButton("Import…", QDialogButtonBox.ActionRole)
        b_exp.setToolTip("Save all defaults as a .json file – e.g. to give the group one common set")
        b_imp.setToolTip("Load defaults from a .json file (shown here; Save to keep them)")
        bb.accepted.connect(self.save)
        bb.rejected.connect(self.reject)
        b_fac.clicked.connect(self.factory_tab)
        b_exp.clicked.connect(self.export)
        b_imp.clicked.connect(self.import_)
        lay.addWidget(bb)
        self.load(all_values(st))

    # ---- widgets
    def _field(self, path, kind, choices=(), tip="", rng=(1, 1024)):
        if kind == "int":
            w = QSpinBox(); w.setRange(*rng)
        elif kind == "bool":
            w = QCheckBox()
        elif kind == "choice":
            w = QComboBox(); w.setEditable(True); w.addItems([str(c) for c in choices])
        elif kind == "fixed":
            w = QComboBox()
            for data, text in choices:
                w.addItem(text, data)
        elif kind == "multi":
            w = QPlainTextEdit(); w.setMaximumHeight(64)
        else:
            w = QLineEdit()
        if tip:
            w.setToolTip(tip)
        self.w[path] = (w, kind)
        return w

    def _tab_inputs(self):
        page = QWidget()
        v = QVBoxLayout(page)
        jobs = [(k, n) for k, n in I.JOBS]
        for p in PROGS_IN:
            g = QGroupBox(f"{p} input window")
            f = QFormLayout(g)
            pj = [(k, n) for k, n in jobs if not (k in I.ONLY and p not in I.ONLY[k])]
            f.addRow("Calculation", self._field(("inputs", p, "job"), "fixed", pj))
            f.addRow("Method / basis", self._field(("inputs", p, "method"), "choice", I.METHODS[p]))
            row = QHBoxLayout()
            row.addWidget(self._field(("inputs", p, "model"), "fixed", [(m, m) for m in
                                                                        ("no solvent", "SMD", "CPCM")]))
            row.addWidget(self._field(("inputs", p, "solvent"), "choice", I.SOLVENTS), 1)
            f.addRow("Solvent", row)
            f.addRow("%nprocshared" if p == "Gaussian" else "nprocs (%pal)",
                     self._field(("inputs", p, "nprocs"), "int", rng=(1, 512)))
            if p == "Gaussian":
                f.addRow("%mem", self._field(("inputs", p, "mem"), "text", tip="e.g. 4GB, 16GB, 8000MB"))
                f.addRow("%chk named after the file", self._field(("inputs", p, "chk"), "bool"))
            else:
                f.addRow("%maxcore (MB per core)", self._field(("inputs", p, "mem"), "int", rng=(100, 1_000_000)))
                f.addRow("Coordinates in a separate .xyz", self._field(("inputs", p, "chk"), "bool"))
            v.addWidget(g)
        note = QLabel("Cores and memory written into an input are adjusted to the cluster job when it is "
                      "submitted (Cluster jobs tab).")
        note.setWordWrap(True)
        note.setStyleSheet("color:#555")
        v.addWidget(note)
        cb = self._field(("remember_last",), "bool")
        cb.setText("Input windows open with the settings used last time (off: always with these defaults)")
        v.addWidget(cb)
        v.addStretch()
        self.tabs.addTab(_scroll(page), "Input files")

    def _tab_cluster(self):
        page = QWidget()
        v = QVBoxLayout(page)
        for p in J.PROGRAMS:
            g = QGroupBox(p + ("  (EPR, as runorca504.sh)" if p == "ORCA 5" else ""))
            f = QFormLayout(g)
            for k, lab in JOB_LABELS.items():
                kind = "multi" if k == "modules" else "text"
                f.addRow(lab, self._field(("cluster", p, k), kind, tip=JOB_TIPS.get(k, "")))
            v.addWidget(g)
        v.addStretch()
        self.tabs.addTab(_scroll(page), "Cluster jobs")

    def _tab_strainviz(self):
        from .strainviz_prep import HELP, LABELS
        page = QWidget()
        v = QVBoxLayout(page)
        g = QGroupBox("New StrainViz studies")
        f = QFormLayout(g)
        for k in SV_KEYS:
            if k == "engine":
                w = self._field(("strainviz", k), "fixed", [("Gaussian", "Gaussian"), ("ORCA", "ORCA")],
                                tip=HELP.get(k, ""))
            else:
                w = self._field(("strainviz", k), "text", tip=HELP.get(k, ""))
            f.addRow(LABELS.get(k, k), w)
        v.addWidget(g)
        v.addStretch()
        self.tabs.addTab(_scroll(page), "StrainViz")

    def _tab_local(self):
        from . import core
        page = QWidget()
        v = QVBoxLayout(page)
        g = QGroupBox("Calculations on this PC")
        f = QFormLayout(g)
        f.addRow("Method for Minimize / conformers",
                 self._field(("local", "ff"), "fixed", [(m, m) for m in core.METHODS]))
        f.addRow("xtb threads", self._field(("local", "xtb/threads"), "int", rng=(1, 256)))
        f.addRow("xtb solvent (ALPB)", self._field(("local", "xtb/solvent"), "fixed",
                                                   [(s, s) for s in core.ALPB_SOLVENTS]))
        f.addRow("xtb convergence", self._field(("local", "xtb/level"), "fixed",
                                                [(s, s) for s in ("crude", "sloppy", "loose", "normal", "tight",
                                                                  "vtight")]))
        f.addRow("EDDB cores (0 = all)", self._field(("local", "eddb/cores"), "int", rng=(0, 256)))
        v.addWidget(g)
        v.addStretch()
        self.tabs.addTab(_scroll(page), "This PC")

    # ---- values ⇄ widgets
    @staticmethod
    def _dig(d, path):
        for k in path:
            if not isinstance(d, dict) or k not in d:
                return None
            d = d[k]
        return d

    def load(self, d, only=None):
        for path, (w, kind) in self.w.items():
            if only and path[0] != only:
                continue
            val = self._dig(d, path)
            if val is None:
                continue
            if kind == "int":
                w.setValue(int(val))
            elif kind == "bool":
                w.setChecked(bool(val))
            elif kind == "choice":
                w.setCurrentText(str(val))
            elif kind == "fixed":
                i = w.findData(val)
                if i < 0:
                    w.addItem(str(val), val); i = w.count() - 1
                w.setCurrentIndex(i)
            elif kind == "multi":
                w.setPlainText(str(val))
            else:
                w.setText(str(val))

    def values(self):
        d = {}
        for path, (w, kind) in self.w.items():
            val = {"int": lambda: w.value(), "bool": lambda: w.isChecked(), "choice": lambda: w.currentText(),
                   "fixed": lambda: w.currentData(), "multi": lambda: w.toPlainText().strip(),
                   "text": lambda: w.text().strip()}[kind]()
            cur = d
            for k in path[:-1]:
                cur = cur.setdefault(k, {})
            cur[path[-1]] = val
        return d

    def check(self, d):
        for p, s in d["cluster"].items():
            msg = J.validate(s, p)
            if msg:
                return f"Cluster jobs – {p}: {msg}"
        sv = d["strainviz"]
        msg = J.validate({"cores": sv["cores"], "memory": sv["memory"], "time": sv["time"],
                          "partition": sv["partition"], "account": sv["account"], "modules": ""}, "Gaussian")
        if msg:
            return "StrainViz: " + msg
        if d["inputs"]["Gaussian"]["mem"]:
            try:
                J.mem_mb(d["inputs"]["Gaussian"]["mem"])
            except Exception as ex:  # noqa: BLE001
                return f"Gaussian %mem: {ex}"
        return ""

    # ---- buttons
    def save(self):
        d = self.values()
        msg = self.check(d)
        if msg:
            return QMessageBox.warning(self, "Defaults", msg)
        store(self.st, d)
        refresh_open_windows(self.parent())
        self.accept()

    def factory_tab(self):
        sec = ("inputs", "cluster", "strainviz", "local")[self.tabs.currentIndex()]
        fac = {"inputs": {p: dict(INPUT_FACTORY[p]) for p in PROGS_IN},
               "cluster": {p: dict(J.DEFAULTS[p]) for p in J.PROGRAMS},
               "strainviz": {k: C.DEFAULT_SETTINGS[k] for k in SV_KEYS},
               "local": dict(LOCAL_FACTORY)}
        self.load(fac, only=sec)
        if sec == "inputs":
            self.load({"remember_last": True})

    def export(self):
        p, _ = QFileDialog.getSaveFileName(self, "Export defaults", "mol3d-defaults.json", "JSON (*.json)")
        if p:
            with open(p, "w", encoding="utf-8") as fh:
                json.dump(dict(self.values(), format="mol3d-bridge defaults 1"), fh, indent=2)

    def import_(self):
        p, _ = QFileDialog.getOpenFileName(self, "Import defaults", "", "JSON (*.json)")
        if not p:
            return
        try:
            with open(p, encoding="utf-8") as fh:
                d = json.load(fh)
            if not isinstance(d, dict):
                raise ValueError("not a defaults file")
        except Exception as ex:  # noqa: BLE001
            return QMessageBox.warning(self, "Import", f"Could not read {p}:\n{ex}")
        self.load(d)
        QMessageBox.information(self, "Import", "Loaded – check the tabs, then Save to keep them.")


def refresh_open_windows(main):
    """Put the new defaults into windows that are already open."""
    if main is None:
        return
    try:
        if hasattr(main, "ffcombo"):
            main.ffcombo.setCurrentText(str(main.st.value("ff", "MMFF94")))
        rw = getattr(main, "remote_win", None)
        if rw is not None:
            for i in range(rw.sessions.count()):
                s = rw.sessions.widget(i)
                jobs = getattr(s, "jobs", None)
                if jobs is not None:
                    jobs._load_settings(jobs.program.currentText())
        cw = getattr(main, "cluster_win", None)
        sv = getattr(cw, "settings_obj", None) if cw is not None else None
        if sv is not None and hasattr(sv, "reload"):
            sv.reload()
    except Exception:  # noqa: BLE001 – never block saving
        pass


def open_defaults(main, tab=0):
    d = DefaultsDialog(main, main.st)
    d.tabs.setCurrentIndex(tab)
    return d.exec()
