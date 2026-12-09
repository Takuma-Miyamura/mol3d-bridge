"""EDDB on this PC with runEDDB (D. W. Szczepanik et al., https://aromaticity.uj.edu.pl/runeddb/).

runEDDB is a free (academic) program by the Szczepanik group; Mol3D Bridge does not include it – it is
installed once (install.bat / install.sh puts it into ~/runEDDB) and found automatically. It reads Gaussian
.fchk, ORCA .json (orca_2json), .molden and plain .xyz (then it runs its built-in GFN2-xTB itself), and writes
EDDB / EDLB / BDF cube files, which Mol3D Bridge shows like any orbital.
"""
from __future__ import annotations

import glob
import os
import shutil
import subprocess
import sys
import threading
import time

from PySide6.QtCore import QObject, Qt, QUrl, Signal
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (QButtonGroup, QCheckBox, QDialog, QFileDialog, QFormLayout, QHBoxLayout, QLabel,
                               QLineEdit, QMessageBox, QPlainTextEdit, QPushButton, QRadioButton, QSpinBox,
                               QVBoxLayout)

URL = "https://aromaticity.uj.edu.pl/runeddb/download.html"
EXE = "runEDDB.exe" if sys.platform.startswith("win") else "runEDDB"
INPUTS = (".fchk", ".fch", ".json", ".molden", ".molden.input", ".xyz", ".49")


def find(st=None):
    cand = [st.value("eddb/path", "") if st is not None else "", shutil.which("runEDDB") or "",
            os.path.join(os.path.expanduser("~"), "runEDDB", EXE),
            os.path.join(os.path.expanduser("~"), "runEDDB", "bin", EXE)]
    for c in cand:
        if c and os.path.isfile(c):
            return c
    return ""


BASE = "https://aromaticity.uj.edu.pl/runeddb/"
TERMS = ("runEDDB is free of charge for academic and research use. It is provided \"as is\", without any "
         "warranty of any kind. Please cite the relevant publications in any resulting work. By downloading and "
         "using runEDDB you accept these terms (aromaticity.uj.edu.pl/runeddb).")


def package_name(system=None, machine=None):
    """runEDDB_<os>_<arch>.zip for this computer (the names on the download page)."""
    import platform
    system = (system or platform.system()).lower()
    machine = (machine or platform.machine()).lower()
    osn = "windows" if system.startswith(("win", "cygwin", "msys")) else "macos" if system == "darwin" else "linux"
    arch = "arm64" if machine in ("arm64", "aarch64", "armv8", "armv8l") else "x86_64"
    return f"runEDDB_{osn}_{arch}.zip"


def install(target=None, on_line=None, cancel=None, url=None):
    """Download runEDDB for this computer and put the program into ~/runEDDB (what its own installer does,
    without changing PATH – Mol3D Bridge remembers where it is). Returns the program's path."""
    import tempfile
    import urllib.request
    import zipfile
    say = on_line or (lambda *_: None)
    target = target or os.path.join(os.path.expanduser("~"), "runEDDB")
    url = url or BASE + package_name()
    say(f"Downloading {url} …")
    tmp = tempfile.mkdtemp(prefix="mol3d_runeddb_")
    zpath = os.path.join(tmp, "runEDDB.zip")
    if url.startswith("file:"):
        src_ = urllib.request.urlopen(url)
    else:
        from .net import urlopen               # the computer's certificates, like the other downloads
        src_ = urlopen(url)
    with src_ as r, open(zpath, "wb") as out:
        total = int(r.headers.get("Content-Length") or 0)
        got, last = 0, -10
        while True:
            if cancel and cancel():
                raise RuntimeError("cancelled")
            b = r.read(1 << 16)
            if not b:
                break
            out.write(b)
            got += len(b)
            pct = int(100 * got / total) if total else -1
            if pct >= last + 10:
                last = pct
                say(f"  {got / 1e6:.1f} MB" + (f" ({pct} %)" if pct >= 0 else ""))
    with zipfile.ZipFile(zpath) as z:
        names = [n for n in z.namelist() if os.path.basename(n) in (EXE, "runEDDB", "runEDDB.exe")
                 and not n.endswith("/")]
        if not names:
            raise RuntimeError("The download does not contain the runEDDB program: " + ", ".join(z.namelist()[:8]))
        os.makedirs(target, exist_ok=True)
        dest = os.path.join(target, EXE)
        with z.open(names[0]) as src, open(dest + ".part", "wb") as dst:   # only the program, by its name
            shutil.copyfileobj(src, dst)
    os.replace(dest + ".part", dest)
    if not sys.platform.startswith("win"):
        os.chmod(dest, 0o755)
    if sys.platform == "darwin":
        subprocess.run(["xattr", "-d", "com.apple.quarantine", dest], capture_output=True)
    shutil.rmtree(tmp, ignore_errors=True)
    say(f"Installed: {dest}")
    try:
        r = subprocess.run([dest, "--help"], capture_output=True, text=True, timeout=60,
                           creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        first = (r.stdout or r.stderr).strip().splitlines()[:1]
        say("runEDDB answers: " + (first[0] if first else "ok"))
    except Exception as ex:  # noqa: BLE001
        say(f"(could not start it for a check: {ex})")
    return dest


def command(exe, inp, scope="global", path_atoms=None, pi_only=False, maps=("eddb",), cores=0):
    cmd = [exe, "-i", inp]
    if scope == "pathway" and path_atoms:
        ring = list(path_atoms)
        if ring[0] != ring[-1]:
            ring.append(ring[0])
        cmd += ["-p", "-".join(str(a) for a in ring)]
    else:
        cmd += ["-g"]
    if pi_only:
        cmd += ["-a"]
    if maps:
        cmd += ["--export-cube", ",".join(maps)]
    if cores:
        cmd += ["-n", str(int(cores))]
    cmd += ["--table", "npa"]
    return cmd


def run(cmd, cwd, on_line=None, cancel=None):
    """Run runEDDB, stream its output; returns (exit code, output, new .cube files)."""
    t0 = time.time() - 1
    flags = 0x08000000 if sys.platform.startswith("win") else 0          # CREATE_NO_WINDOW
    p = subprocess.Popen(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                         encoding="utf-8", errors="replace", creationflags=flags)
    out = []
    for line in p.stdout:
        out.append(line)
        if on_line:
            on_line(line.rstrip("\n"))
        if cancel and cancel():
            p.kill()
            break
    rc = p.wait()
    cubes = sorted((f for f in glob.glob(os.path.join(cwd, "*.cube")) if os.path.getmtime(f) >= t0),
                   key=lambda f: ("eddb" not in f.lower(), f))
    return rc, "".join(out), cubes


class _Bridge(QObject):
    line = Signal(str)
    done = Signal(object)


class EddbDialog(QDialog):
    def __init__(self, main):
        super().__init__(main)
        self.main, self.st = main, main.st
        self.setWindowTitle("EDDB on this PC (runEDDB)")
        self.resize(760, 640)
        self._cancel = False
        lay = QVBoxLayout(self)
        intro = QLabel("Electron density of delocalized bonds – computed here on your PC with <b>runEDDB</b> "
                       "(Szczepanik group). It takes seconds; no cluster needed. Please cite the EDDB papers "
                       "listed by runEDDB.")
        intro.setWordWrap(True)
        lay.addWidget(intro)
        row = QHBoxLayout()
        self.exe = QLineEdit(find(self.st))
        self.exe.setPlaceholderText("runEDDB not found – download it (free for academic use) and run its installer")
        b = QPushButton("Browse…")
        b.clicked.connect(self._browse)
        self.b_inst = QPushButton("Update runEDDB" if self.exe.text() else "Download and install")
        self.b_inst.setToolTip(f"Downloads {package_name()} from the EDDB website and puts runEDDB into "
                               "~/runEDDB – no administrator rights, no browsing")
        if not self.exe.text():
            self.b_inst.setStyleSheet("font-weight:bold")
        self.b_inst.clicked.connect(self._install)
        dl = QPushButton("Website")
        dl.clicked.connect(lambda: QDesktopServices.openUrl(QUrl(URL)))
        row.addWidget(QLabel("runEDDB"))
        row.addWidget(self.exe, 1)
        row.addWidget(self.b_inst)
        row.addWidget(b)
        row.addWidget(dl)
        lay.addLayout(row)

        f = QFormLayout()
        self.src = QButtonGroup(self)
        cur = self._current_file()
        self.r_file = QRadioButton(f"the calculation shown now: {os.path.basename(cur)}" if cur else
                                   "the calculation shown now (open a .fchk / .molden / ORCA .json first)")
        self.r_file.setEnabled(bool(cur))
        self.cur = cur
        self.r_other = QRadioButton("another file…")
        self.other = ""
        self.r_xyz = QRadioButton("the structure on screen – runEDDB computes it with its built-in GFN2-xTB")
        self.r_xyz.setEnabled(main.mol is not None)
        for k, r in enumerate((self.r_file, self.r_other, self.r_xyz)):
            self.src.addButton(r, k)
        (self.r_file if cur else self.r_xyz if main.mol is not None else self.r_other).setChecked(True)
        self.r_other.toggled.connect(lambda on: on and not self.other and self._pick_other())
        box = QVBoxLayout()
        for r in (self.r_file, self.r_other, self.r_xyz):
            box.addWidget(r)
        f.addRow("Wavefunction", box)
        sel = list(getattr(main.view, "sel", []) or [])
        self.r_glob = QRadioButton("whole molecule (EDDB_G)")
        self.r_path = QRadioButton("one ring / pathway (EDDB_P):")
        self.ring = QLineEdit(" ".join(str(a + 1) for a in sel) if len(sel) >= 3 else "")
        self.ring.setPlaceholderText("atom numbers around the ring, 1-based – or click them in the 3D view first")
        (self.r_path if len(sel) >= 3 else self.r_glob).setChecked(True)
        g = QVBoxLayout()
        g.addWidget(self.r_glob)
        h = QHBoxLayout()
        h.addWidget(self.r_path)
        h.addWidget(self.ring, 1)
        g.addLayout(h)
        f.addRow("Scope", g)
        self.pi = QCheckBox("π electrons only (-a)")
        self.pi.setChecked(self.st.value("eddb/pi", True, type=bool))
        self.edlb = QCheckBox("also EDLB (localized bonds)")
        self.bdf = QCheckBox("also BDF (bond delocalization function)")
        self.cores = QSpinBox()
        self.cores.setRange(0, 256)
        self.cores.setSpecialValueText("all")
        self.cores.setValue(int(self.st.value("eddb/cores", 0)))
        o = QHBoxLayout()
        for w in (self.pi, self.edlb, self.bdf, QLabel("cores"), self.cores):
            o.addWidget(w)
        o.addStretch()
        f.addRow("Options", o)
        lay.addLayout(f)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        from .remote_window import mono
        self.log.setFont(mono(9))
        lay.addWidget(self.log, 1)
        row = QHBoxLayout()
        self.b_run = QPushButton("Run EDDB")
        self.b_run.setDefault(True)
        self.b_run.setStyleSheet("font-weight:bold")
        self.b_run.clicked.connect(self.start)
        self.b_folder = QPushButton("Show the files")
        self.b_folder.setEnabled(False)
        self.b_folder.clicked.connect(lambda: QDesktopServices.openUrl(QUrl.fromLocalFile(self.workdir)))
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        from .guide import guide_button
        row.addWidget(guide_button(self, "eddb"))
        row.addStretch()
        row.addWidget(self.b_folder)
        row.addWidget(self.b_run)
        row.addWidget(close)
        lay.addLayout(row)
        self.br = _Bridge()
        self.br.line.connect(self.log.appendPlainText)
        self.br.done.connect(self._done)
        self.workdir = ""

    def _current_file(self):
        m = self.main
        sp = getattr(m, "surface_panel", None)
        src = getattr(getattr(sp, "wf", None), "source", "") if sp is not None and sp.isVisible() else ""
        if src and os.path.isfile(src) and src.lower().endswith(INPUTS):
            return src
        cp = getattr(m, "calc_panel", None)
        r = getattr(cp, "r", None) if cp is not None else None
        if r is not None and getattr(r, "path", ""):
            base = os.path.splitext(r.path)[0]
            for ext in (".fchk", ".fch", ".json", ".molden.input", ".molden"):
                if os.path.isfile(base + ext):
                    return base + ext
        return ""

    def _install(self):
        if QMessageBox.question(self, "Download runEDDB", TERMS + "\n\nDownload and install runEDDB into "
                                f"{os.path.join(os.path.expanduser('~'), 'runEDDB')} now?",
                                QMessageBox.Yes | QMessageBox.No) != QMessageBox.Yes:
            return
        self.b_inst.setEnabled(False)
        self.b_run.setEnabled(False)
        self.log.clear()

        def work():
            try:
                path = install(on_line=self.br.line.emit)
                self.br.done.emit(("installed", path))
            except Exception as ex:  # noqa: BLE001
                self.br.done.emit(("install-failed", str(ex)))
        threading.Thread(target=work, daemon=True).start()

    def _browse(self):
        p, _ = QFileDialog.getOpenFileName(self, "runEDDB program", os.path.expanduser("~"),
                                           "runEDDB (runEDDB*);;All files (*)")
        if p:
            self.exe.setText(p)

    def _pick_other(self):
        p, _ = QFileDialog.getOpenFileName(self, "Wavefunction", self.st.value("lastdir", ""),
                                           "Wavefunctions (*.fchk *.fch *.json *.molden *.molden.input *.xyz "
                                           "*.49);;All files (*)")
        if p:
            self.other = p
            self.r_other.setText(f"another file: {os.path.basename(p)}")
        elif not self.other:
            (self.r_file if self.cur else self.r_xyz).setChecked(True)

    def start(self):
        exe = self.exe.text().strip().strip('"')
        if not exe or not os.path.isfile(exe):
            return QMessageBox.information(self, "EDDB", "runEDDB was not found.\n\nDownload it from the runEDDB "
                                           "page (free for academic use), run install.bat / install.sh, then "
                                           "click Run again – or choose runEDDB with Browse….")
        self.st.setValue("eddb/path", exe)
        self.st.setValue("eddb/pi", self.pi.isChecked())
        self.st.setValue("eddb/cores", self.cores.value())
        from . import core
        from .app import user_data_dir
        if self.r_xyz.isChecked():
            name = "".join(c if c.isalnum() or c in "._-" else "_"
                           for c in (getattr(self.main, "name_hint", "") or core.formula_and_mass(self.main.mol)[0]))
            self.workdir = os.path.join(user_data_dir(), "eddb", f"{name}_{time.strftime('%Y%m%d-%H%M%S')}")
            os.makedirs(self.workdir, exist_ok=True)
            inp = os.path.join(self.workdir, name + ".xyz")
            with open(inp, "w") as fh:
                fh.write(core.xyz_block(self.main.mol, self.main.view.conf_id, name))
        else:
            src = self.cur if self.r_file.isChecked() else self.other
            if not src:
                return QMessageBox.information(self, "EDDB", "Choose a wavefunction file first.")
            self.workdir = os.path.dirname(os.path.abspath(src))
            if not os.access(self.workdir, os.W_OK):
                self.workdir = os.path.join(user_data_dir(), "eddb", time.strftime("%Y%m%d-%H%M%S"))
                os.makedirs(self.workdir, exist_ok=True)
                shutil.copy(src, self.workdir)
            inp = os.path.join(self.workdir, os.path.basename(src))
        ring = None
        if self.r_path.isChecked():
            import re
            ring = [int(x) for x in re.findall(r"\d+", self.ring.text())]
            if len(ring) < 3:
                return QMessageBox.information(self, "EDDB", "Give at least three ring atoms (1-based), in order "
                                               "around the ring.")
        maps = ["eddb"] + (["edlb"] if self.edlb.isChecked() else []) + (["bdf"] if self.bdf.isChecked() else [])
        cmd = command(exe, os.path.basename(inp), "pathway" if ring else "global", ring, self.pi.isChecked(), maps,
                      self.cores.value())
        self.log.clear()
        self.log.appendPlainText("$ " + " ".join(cmd) + "\n")
        self.b_run.setEnabled(False)
        self.b_folder.setEnabled(True)

        def work():
            try:
                self.br.done.emit(run(cmd, self.workdir, self.br.line.emit, lambda: self._cancel))
            except Exception as ex:  # noqa: BLE001
                self.br.done.emit(ex)
        threading.Thread(target=work, daemon=True).start()

    def _done(self, r):
        self.b_run.setEnabled(True)
        if isinstance(r, tuple) and len(r) == 2 and r[0] in ("installed", "install-failed"):
            self.b_inst.setEnabled(True)
            if r[0] == "install-failed":
                self.log.appendPlainText(f"\nDownload failed: {r[1]}")
                return QMessageBox.warning(self, "runEDDB", f"Could not download runEDDB:\n{r[1]}\n\nUse Website to "
                                           "download it yourself, then Browse… to the program.")
            self.exe.setText(r[1])
            self.st.setValue("eddb/path", r[1])
            self.b_inst.setText("Update runEDDB")
            self.b_inst.setStyleSheet("")
            self.log.appendPlainText("\nReady – press Run EDDB.")
            return
        if isinstance(r, Exception):
            return QMessageBox.warning(self, "EDDB", f"runEDDB could not be started:\n{r}")
        rc, out, cubes = r
        if rc != 0:
            return QMessageBox.warning(self, "EDDB", f"runEDDB stopped with exit code {rc} – see the output.")
        if not cubes:
            self.log.appendPlainText("\n(no cube file was written)")
            return
        self.log.appendPlainText("\nWritten: " + ", ".join(os.path.basename(c) for c in cubes))
        from .surface_panel import open_volume
        panel = open_volume(self.main, cubes[0])
        if panel is not None and len(cubes) > 1:
            from . import volume as V
            for c in cubes[1:]:                    # EDLB / BDF as more fields of the same molecule
                try:
                    vol = V.read_cube(c)
                    panel.add_volume_fields(vol)
                except Exception:  # noqa: BLE001
                    pass

    def closeEvent(self, e):
        self._cancel = True
        super().closeEvent(e)


def open_eddb(main):
    d = main._eddb_dlg = EddbDialog(main)
    d.show()
    d.raise_()
    return d
