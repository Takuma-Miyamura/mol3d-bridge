"""StrainViz on the cluster – window of Mol3D Bridge (runs on the PC, talks to the cluster over SSH)."""
from __future__ import annotations

import datetime
import os
import queue
import re
import threading
import time

from PySide6.QtCore import QObject, QStandardPaths, Qt, QTimer, QUrl, Signal
from PySide6.QtGui import QColor, QDesktopServices, QFont, QKeySequence, QShortcut
from PySide6.QtWidgets import (QAbstractItemView, QCheckBox, QComboBox, QDialog, QDialogButtonBox, QFileDialog,
                               QFormLayout, QFrame, QGridLayout, QHBoxLayout, QHeaderView, QLabel, QLineEdit,
                               QListWidget, QListWidgetItem, QMainWindow, QMessageBox, QPlainTextEdit,
                               QProgressBar, QPushButton, QRadioButton, QSplitter, QTableWidget,
                               QTableWidgetItem, QTabWidget, QVBoxLayout, QWidget)

from . import cluster as C
from . import strain
from .app import MolView, user_data_dir
from .strain_panel import Legend

HOSTS = ["ramses1.itcc.uni-koeln.de", "ramses4.itcc.uni-koeln.de"]
OK_C, WARN_C, ERR_C = "#2e7d32", "#b26a00", "#c62828"
STATE_C = {"PENDING": "#6d6d6d", "RUNNING": "#1e88e5", "COMPLETED": OK_C, "FAILED": ERR_C, "CANCELLED": WARN_C,
           "CANCELLING": WARN_C, "TIMEOUT": ERR_C, "OUT_OF_MEMORY": ERR_C, "NODE_FAIL": ERR_C, "ENDED": "#555"}
SETTING_HELP = {
    "theory": "Gaussian route method/basis, e.g. M062X/6-31G(d) or B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ",
    "cores": "Cores on one node (ntasks-per-node). RAMSES standard nodes have 96.",
    "memory": "Memory for the job, e.g. 150gb",
    "time": "Wall-time limit, days-hours:minutes:seconds",
    "partition": "Leave empty for the default partition",
    "account": "Leave empty unless your group uses a SLURM account",
    "module": "Environment module that provides g16",
}


# ======================================================================================
# a background thread that does all cluster calls one after another
# ======================================================================================
class Worker(QObject):
    done = Signal(object, object, object)          # callback, result, error
    asked = Signal(str, str, bool, object)         # title, prompt, secret, box
    hostkey = Signal(str, str, object)
    busy = Signal(str)

    def __init__(self):
        super().__init__()
        self.q = queue.Queue()
        self.done.connect(self._deliver)
        threading.Thread(target=self._loop, daemon=True).start()
        self.pending = 0

    def call(self, label, fn, ok=None, err=None):
        self.pending += 1
        self.q.put((label, fn, ok, err))

    def _loop(self):
        while True:
            label, fn, ok, err = self.q.get()
            self.busy.emit(label or "")
            try:
                self.done.emit((ok, err), fn(), None)
            except Exception as ex:  # noqa: BLE001
                self.done.emit((ok, err), None, ex)

    def _deliver(self, cbs, result, error):
        self.pending -= 1
        if self.pending == 0:
            self.busy.emit("")
        ok, err = cbs
        if error is None:
            if ok:
                ok(result)
        elif err:
            err(error)

    # called from the worker thread, answered by a dialog in the GUI thread
    def ask_gui(self, title, prompt, secret, remember=None):
        """remember: None = no tick box; True/False = show 'Remember password' (ticked or not) and
        return (answer, ticked)."""
        box = {"ev": threading.Event(), "answer": None, "remember": remember}
        self.asked.emit(title, prompt, secret, box)
        box["ev"].wait()
        return box["answer"] if remember is None else (box["answer"], box["remember"])

    def confirm_host(self, host, fp):
        box = {"ev": threading.Event(), "answer": False}
        self.hostkey.emit(host, fp, box)
        box["ev"].wait()
        return box["answer"]


class PromptDialog(QDialog):
    """A login question from the cluster – e.g. Cisco Duo 'Passcode or option (1-3)'."""

    def __init__(self, parent, title, prompt, secret, remember=None):
        super().__init__(parent)
        self.setWindowTitle(title or "Login")
        self.answer = None
        lay = QVBoxLayout(self)
        lab = QLabel(prompt)
        lab.setWordWrap(True)
        lab.setTextInteractionFlags(Qt.TextSelectableByMouse)
        lay.addWidget(lab)
        options = re.findall(r"^\s*(\d+)\.\s*(.+)$", prompt, re.M)
        if options:
            row = QHBoxLayout()
            for num, text in options:
                b = QPushButton(text.strip()[:40])
                b.setToolTip(f"Answer {num}")
                b.clicked.connect(lambda _=False, n=num: self._done(n))
                row.addWidget(b)
            lay.addLayout(row)
            lay.addWidget(QLabel("…or type a passcode (e.g. from the Duo app):" if "passcode" in prompt.lower()
                                 else "…or type your answer:"))
        self.edit = QLineEdit()
        if secret:
            self.edit.setEchoMode(QLineEdit.Password)
        lay.addWidget(self.edit)
        self.remember = None
        if remember is not None:
            from . import passwords
            what = "passphrase" if "passphrase" in (title + prompt).lower() else "password"
            self.remember = QCheckBox(f"Remember {what}" + (f"  ({passwords.where()})" if passwords.where() else ""))
            self.remember.setChecked(bool(remember))
            self.remember.setToolTip("Next time the login fills it in for you – Duo still asks on your phone.\n"
                                     "Untick and log in to forget it again (also: Settings ▸ Forget remembered "
                                     "cluster passwords).")
            if not passwords.available():
                self.remember.setEnabled(False)
                self.remember.setToolTip("No secure password store on this computer.")
            lay.addWidget(self.remember)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(lambda: self._done(self.edit.text()))
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self.edit.setFocus()
        self.resize(460, 10)

    def _done(self, text):
        self.answer = text
        self.accept()

    @staticmethod
    def run(parent, title, prompt, secret, box):
        """Show the question for a worker's box and fill in the answer (and the Remember tick)."""
        d = PromptDialog(parent, title, prompt, secret, box.get("remember"))
        box["answer"] = d.answer if d.exec() else None
        if d.remember is not None:
            box["remember"] = d.remember.isChecked() if d.remember.isEnabled() else None
        return box["answer"]


class UploadDialog(QDialog):
    """Pick the base .xyz and the fragment .xyz files; checked here before anything is copied."""

    def __init__(self, parent, start_dir):
        super().__init__(parent)
        self.setWindowTitle("New molecule for StrainViz")
        self.start = start_dir
        self.base = ""
        self.frags = []
        lay = QVBoxLayout(self)
        intro = QLabel("StrainViz needs the whole molecule (one .xyz) and its fragments (several .xyz files, "
                       "each a piece of the molecule with the same coordinates, capped with H). "
                       "They are copied to <i>input/NAME.xyz</i> and <i>input/NAME/</i> on the cluster.")
        intro.setWordWrap(True)
        lay.addWidget(intro)
        g = QGridLayout()
        self.name = QLineEdit()
        self.name.setPlaceholderText("e.g. 5CPP_m062x  (no spaces)")
        self.name.textChanged.connect(self.check)
        self.base_lbl = QLabel("–")
        b1 = QPushButton("Choose…")
        b1.clicked.connect(self.pick_base)
        self.frag_list = QListWidget()
        self.frag_list.setMaximumHeight(130)
        b2 = QPushButton("Choose…")
        b2.clicked.connect(self.pick_frags)
        g.addWidget(QLabel("Name"), 0, 0)
        g.addWidget(self.name, 0, 1, 1, 2)
        g.addWidget(QLabel("Whole molecule"), 1, 0)
        g.addWidget(self.base_lbl, 1, 1)
        g.addWidget(b1, 1, 2)
        g.addWidget(QLabel("Fragments"), 2, 0, Qt.AlignTop)
        g.addWidget(self.frag_list, 2, 1)
        g.addWidget(b2, 2, 2, Qt.AlignTop)
        g.setColumnStretch(1, 1)
        lay.addLayout(g)
        self.checks = QLabel("")
        self.checks.setWordWrap(True)
        self.checks.setTextFormat(Qt.RichText)
        lay.addWidget(self.checks)
        self.bb = QDialogButtonBox(QDialogButtonBox.Cancel)
        self.up = self.bb.addButton("Upload to the cluster", QDialogButtonBox.AcceptRole)
        self.bb.accepted.connect(self.accept)
        self.bb.rejected.connect(self.reject)
        lay.addWidget(self.bb)
        self.resize(560, 420)
        self.check()

    def pick_base(self):
        f, _ = QFileDialog.getOpenFileName(self, "Whole molecule (.xyz)", self.start, "XYZ (*.xyz)")
        if not f:
            return
        self.base = f
        self.start = os.path.dirname(f)
        stem = os.path.splitext(os.path.basename(f))[0]
        self.base_lbl.setText(os.path.basename(f))
        if not self.name.text():
            self.name.setText(re.sub(r"[^A-Za-z0-9._+-]", "_", stem))
        sib = os.path.join(os.path.dirname(f), stem)            # the usual layout: NAME.xyz + NAME/
        if not self.frags and os.path.isdir(sib):
            self.set_frags(sorted(os.path.join(sib, x) for x in os.listdir(sib) if x.lower().endswith(".xyz")))
        self.check()

    def pick_frags(self):
        fs, _ = QFileDialog.getOpenFileNames(self, "Fragment .xyz files", self.start, "XYZ (*.xyz)")
        if fs:
            self.set_frags(fs)
            self.check()

    def set_frags(self, fs):
        self.frags = [f for f in fs if os.path.abspath(f) != os.path.abspath(self.base or "")]
        self.frag_list.clear()
        self.frag_list.addItems([os.path.basename(f) for f in self.frags])

    def check(self):
        msgs, ok = [], True
        name = self.name.text().strip()
        if not name or not C.NAME_RE.match(name):
            ok = False
            msgs.append(("error", "Enter a name without spaces or special characters."))
        if not self.base:
            ok = False
            msgs.append(("error", "Choose the whole-molecule .xyz."))
        if not self.frags:
            ok = False
            msgs.append(("error", "Choose the fragment .xyz files."))
        if self.base and self.frags:
            def rd(p):
                with open(p, encoding="utf-8", errors="replace") as fh:
                    return fh.read()
            m = C.check_molecule(name or "x", rd(self.base),
                                 [(os.path.splitext(os.path.basename(f))[0], rd(f)) for f in self.frags])
            msgs += [c for c in m.checks if "name must not" not in c[1]]
            ok = ok and m.ok
        self.checks.setText("<br>".join(_check_html(l, t) for l, t in msgs))
        self.up.setEnabled(ok)


class KeyDialog(QDialog):
    """The SSH key as Termius shows it: private key, public key, passphrase."""

    def __init__(self, parent, path="", data=None, passphrase=None):
        super().__init__(parent)
        self.setWindowTitle("SSH key for the cluster")
        self.result_path, self.result_data, self.result_passphrase = path, data, passphrase
        lay = QVBoxLayout(self)
        intro = QLabel("Choose your <b>private key</b> file, or paste the private key text (in Termius: "
                       "Keychain ▸ your key ▸ <i>Private key</i>). OpenSSH, PEM and PuTTY .ppk keys work. "
                       "The passphrase is kept only while Mol3D Bridge is open.")
        intro.setWordWrap(True)
        lay.addWidget(intro)
        self.r_file = QRadioButton("Key file")
        self.r_paste = QRadioButton("Paste the private key")
        row = QHBoxLayout()
        self.path = QLineEdit(path if not data else "")
        self.path.setPlaceholderText("e.g. C:\\Users\\you\\.ssh\\id_ed25519  or  ramses.ppk")
        self.path.textChanged.connect(lambda _: (self.r_file.setChecked(True), self.check()))
        b = QPushButton("Browse…")
        b.clicked.connect(self._browse)
        row.addWidget(self.r_file)
        row.addWidget(self.path, 1)
        row.addWidget(b)
        lay.addLayout(row)
        lay.addWidget(self.r_paste)
        self.text = QPlainTextEdit()
        self.text.setPlaceholderText("-----BEGIN OPENSSH PRIVATE KEY-----\n…\n-----END OPENSSH PRIVATE KEY-----")
        self.text.setMaximumHeight(120)
        f = QFont("Consolas" if os.name == "nt" else "Monospace")
        f.setStyleHint(QFont.Monospace)
        f.setPointSize(8)
        self.text.setFont(f)
        if data:
            self.text.setPlainText(data.decode("utf-8", "replace"))
        self.text.textChanged.connect(lambda: (self.r_paste.setChecked(True), self.check()))
        lay.addWidget(self.text)
        self.save = QCheckBox(f"Save the pasted key on this PC for next time "
                              f"({os.path.join('~', '.ssh', 'mol3d_cluster_key')})")
        self.save.setChecked(True)
        lay.addWidget(self.save)
        form = QFormLayout()
        self.pw = QLineEdit(passphrase or "")
        self.pw.setEchoMode(QLineEdit.Password)
        self.pw.setPlaceholderText("leave empty if the key has none – you will be asked if needed")
        self.pw.textChanged.connect(lambda _: self.check())
        self.pub = QLineEdit()
        self.pub.setPlaceholderText("optional: ssh-ed25519 AAAA… (only to check it is the right key)")
        self.pub.textChanged.connect(lambda _: self.check())
        form.addRow("Passphrase", self.pw)
        form.addRow("Public key", self.pub)
        lay.addLayout(form)
        self.status = QLabel("")
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.RichText)
        self.status.setTextInteractionFlags(Qt.TextSelectableByMouse)
        lay.addWidget(self.status)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self._ok)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        (self.r_paste if data else self.r_file).setChecked(True)
        self.resize(620, 10)
        self.check()

    def _browse(self):
        f, _ = QFileDialog.getOpenFileName(self, "SSH private key", os.path.expanduser("~/.ssh"),
                                           "All files (*);;PuTTY key (*.ppk)")
        if f:
            self.path.setText(f)

    def _data(self):
        if self.r_paste.isChecked():
            t = self.text.toPlainText().strip()
            return (t.encode("utf-8") if t else None), "the pasted key"
        p = os.path.expanduser(self.path.text().strip().strip('"'))
        if not p:
            return None, ""
        if p.lower().endswith(".pub") and os.path.isfile(p[:-4]):
            p = p[:-4]
        try:
            with open(p, "rb") as fh:
                return fh.read(), os.path.basename(p)
        except OSError as ex:
            return ex, p

    def check(self):
        from . import sshkeys
        data, name = self._data()
        self.save.setVisible(self.r_paste.isChecked())
        if data is None:
            self.status.setText("<span style='color:gray'>No key chosen – the connection will then try "
                                "ssh-agent / Pageant.</span>")
            return None
        if isinstance(data, Exception):
            self.status.setText(f"<span style='color:{ERR_C}'>✗ Cannot open {name}: {data}</span>")
            return None
        try:
            k = sshkeys.load(data, self.pw.text() or None)
        except sshkeys.NeedPassphrase:
            self.status.setText(f"<span style='color:{WARN_C}'>🔒 {name} is protected – enter its passphrase.</span>")
            return None
        except sshkeys.WrongPassphrase:
            self.status.setText(f"<span style='color:{ERR_C}'>✗ Wrong passphrase.</span>")
            return None
        except sshkeys.KeyError_ as ex:
            self.status.setText(f"<span style='color:{ERR_C}'>✗ {ex}</span>")
            return None
        match = sshkeys.public_matches(k, self.pub.text())
        txt = f"<span style='color:{OK_C}'>✓ {k.get_name()} key read · {sshkeys.fingerprint(k)}</span>"
        if match is True:
            txt += f"<br><span style='color:{OK_C}'>✓ matches the public key</span>"
        elif match is False:
            txt += (f"<br><span style='color:{ERR_C}'>✗ does NOT match the public key you entered – "
                    "this is a different key pair.</span>")
        self.status.setText(txt)
        return k

    def _ok(self):
        from . import sshkeys
        data, _ = self._data()
        if isinstance(data, Exception):
            return QMessageBox.warning(self, "SSH key", str(data))
        if data is not None:
            try:
                k = sshkeys.load(data, self.pw.text() or None)
            except sshkeys.NeedPassphrase:
                k = None                      # asked for at connect time
            except sshkeys.KeyError_ as ex:
                return QMessageBox.warning(self, "SSH key", str(ex))
            if k is not None and sshkeys.public_matches(k, self.pub.text()) is False:
                return QMessageBox.warning(self, "SSH key", "The private key does not belong to the public key "
                                           "you entered. Choose the matching private key.")
        self.result_passphrase = self.pw.text() or None
        if self.r_paste.isChecked() and data is not None:
            self.result_data, self.result_path = data, ""
            if self.save.isChecked():
                d = os.path.join(os.path.expanduser("~"), ".ssh")
                p = os.path.join(d, "mol3d_cluster_key")
                try:
                    os.makedirs(d, exist_ok=True)
                    fd = os.open(p, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
                    with os.fdopen(fd, "wb") as fh:
                        fh.write(data.replace(b"\r\n", b"\n").strip() + b"\n")
                    self.result_path, self.result_data = p, None
                except OSError as ex:
                    QMessageBox.warning(self, "SSH key", f"Could not save the key ({ex}); it is used for "
                                        "this session only.")
        else:
            self.result_data = None
            self.result_path = self.path.text().strip().strip('"')
        self.accept()


def _check_html(level, text):
    sym, col = {"ok": ("✓", OK_C), "warn": ("⚠", WARN_C), "error": ("✗", ERR_C)}[level]
    return f"<span style='color:{col}'>{sym}</span> {text}"


def _item(text, color=None, align=None, data=None):
    it = QTableWidgetItem(str(text))
    it.setFlags(it.flags() & ~Qt.ItemIsEditable)
    if color:
        it.setForeground(QColor(color))
    if align:
        it.setTextAlignment(align)
    if data is not None:
        it.setData(Qt.UserRole, data)
    return it


def _table(headers):
    t = QTableWidget(0, len(headers))
    t.setHorizontalHeaderLabels(headers)
    t.verticalHeader().setVisible(False)
    t.setSelectionBehavior(QAbstractItemView.SelectRows)
    t.setSelectionMode(QAbstractItemView.SingleSelection)
    t.setAlternatingRowColors(True)
    t.horizontalHeader().setStretchLastSection(True)
    return t


# ======================================================================================
class ClusterWindow(QMainWindow):
    def __init__(self, main):
        super().__init__(None)
        self.main, self.st = main, main.st
        self.setWindowTitle("StrainViz on the cluster – Mol3D Bridge")
        self.resize(1250, 800)
        self.w = Worker()
        self.w.asked.connect(self._ask)
        self.w.hostkey.connect(self._hostkey)
        self.w.busy.connect(self._busy)
        self.backend = None
        self.proj: C.Project | None = None
        self.mols: list[C.Molecule] = []
        self.jobs: list[dict] = []
        self.results: list[dict] = []
        self.res: strain.StrainResult | None = None
        self._log_job = None
        self._prog = {}
        self._want_result = None
        self._want_mol = None
        from .strainviz_prep import FragmentTab, PrepareTab, Settings
        self.settings_obj = Settings(self.st)

        central = QWidget()
        lay = QVBoxLayout(central)
        lay.addWidget(self._login_bar())
        self.tabs = QTabWidget()
        self.prep_tab = PrepareTab(self)
        self.frag_tab = FragmentTab(self)
        self.tabs.addTab(self.prep_tab, "1  Structure && optimization")
        self.tabs.addTab(self.frag_tab, "2  Fragments")
        self.tabs.addTab(self._molecules_tab(), "3  Submit StrainViz")
        self.tabs.addTab(self._jobs_tab(), "4  Jobs")
        self.tabs.addTab(self._results_tab(), "5  Results")
        self.tabs.currentChanged.connect(self._tab_changed)
        lay.addWidget(self.tabs, 1)
        self.setCentralWidget(central)
        self.busy_lbl = QLabel("")
        self.statusBar().addPermanentWidget(self.busy_lbl)
        self.timer = QTimer(self)
        self.timer.timeout.connect(self._tick)
        self.timer.start(15000)
        QShortcut(QKeySequence.Refresh, self, activated=self.refresh_all)
        self._set_connected(False)

    # ------------------------------------------------------------------ login bar
    def _login_bar(self):
        f = QFrame()
        f.setFrameShape(QFrame.StyledPanel)
        g = QHBoxLayout(f)
        self.host = QComboBox()
        self.host.setEditable(True)
        self.host.addItems(HOSTS)
        self.host.setCurrentText(self.st.value("cluster/host", HOSTS[0]))
        self.host.setMinimumWidth(220)
        self.user = QLineEdit(self.st.value("cluster/user", ""))
        self.user.setPlaceholderText("cluster user name")
        self.user.setMaximumWidth(130)
        self.key = QLineEdit(self.st.value("cluster/key", ""))
        self.key.setPlaceholderText("click 'SSH key…' (or leave empty for ssh-agent / Pageant)")
        self.key.setReadOnly(True)
        self._key_data = None            # pasted key, kept in memory only
        self._passphrase = None          # kept in memory for this session only
        kb = QPushButton("SSH key…")
        kb.setToolTip("Your private key (file or pasted text, e.g. from Termius), its passphrase, "
                      "and optionally the public key to check that they belong together")
        kb.clicked.connect(self._pick_key)
        self.key_btn = kb
        self.folder = QLineEdit(self.st.value("cluster/folder", ""))
        self.folder.setPlaceholderText("StrainViz folder (empty: ~/StrainViz-master – made for you if missing)")
        self.connect_btn = QPushButton("Connect")
        self.connect_btn.setDefault(True)
        self.connect_btn.clicked.connect(self.toggle_connect)
        self.conn_lbl = QLabel("")
        for w_, lab in ((self.host, "Host"), (self.user, "User"), (self.key, "Key")):
            g.addWidget(QLabel(lab))
            g.addWidget(w_, 1 if w_ is self.key else 0)
            if w_ is self.key:
                g.addWidget(kb)
        g.addWidget(QLabel("Folder"))
        g.addWidget(self.folder, 1)
        g.addWidget(self.connect_btn)
        self.b_setup = QPushButton("Set up StrainViz…")
        self.b_setup.setToolTip("Get the StrainViz code onto the cluster (for the Gaussian engine). Not needed for "
                                "ORCA. On first connect without a project, Mol3D Bridge offers this by itself.")
        self.b_setup.clicked.connect(self.setup_code)
        self.b_setup.setEnabled(False)
        g.addWidget(self.b_setup)
        g.addWidget(self.conn_lbl)
        return f

    def _pick_key(self):
        d = KeyDialog(self, self.key.text().strip(), self._key_data, self._passphrase)
        if d.exec():
            self.key.setText(d.result_path or ("(pasted key – this session only)" if d.result_data else ""))
            self._key_data = d.result_data
            self._passphrase = d.result_passphrase
            self.st.setValue("cluster/key", d.result_path or "")

    def _set_connected(self, on, text=""):
        for wdg in (self.host, self.user, self.key, self.key_btn, self.folder):
            wdg.setEnabled(not on)
        self.connect_btn.setText("Disconnect" if on else "Connect")
        self.conn_lbl.setText(text or ("<span style='color:%s'>● connected</span>" % OK_C if on
                                       else "<span style='color:gray'>● not connected</span>"))
        for b in (self.b_upload, self.b_refresh_m, self.b_cancel, self.b_refresh_j, self.b_refresh_r, self.b_setup,
                  self.b_remove):
            b.setEnabled(on)
        self._mol_selected()
        if hasattr(self, "frag_tab"):
            self.prep_tab.check()
            self.frag_tab._update()

    def _lost(self):
        """The cluster closed the connection: stay logged out (no automatic new login → no Duo request)."""
        b, self.backend, self.proj = self.backend, None, None
        C.audit(f"connection to {b.label} closed by the cluster or the network – staying logged out")
        C.pool_release(b)
        when = time.strftime("%H:%M")
        self._set_connected(False, f"<span style='color:{ERR_C}'>● logged out</span> at {when} (connection "
                                   "closed) – press Connect to log in again")

    def toggle_connect(self):
        if self.backend is not None:
            b, self.backend, self.proj = self.backend, None, None
            self.w.call("", lambda: C.pool_release(b))
            self._set_connected(False)
            return
        host, user = self.host.currentText().strip(), self.user.text().strip()
        if not host or not user:
            return self.error("Enter the host and your cluster user name.")
        for k, v in (("host", host), ("user", user), ("folder", self.folder.text().strip())):
            self.st.setValue("cluster/" + k, v)
        self.connect_btn.setEnabled(False)
        self.conn_lbl.setText("connecting…")
        key = "" if self._key_data else self.key.text().strip()
        key_data, pw = self._key_data, self._passphrase
        folder = self.folder.text().strip()
        known = os.path.join(user_data_dir(), "known_hosts")

        def go():
            if host in ("local", "localhost-test"):
                b = C.LocalBackend()
            else:
                h, _, port = host.partition(":")
                b = C.pool_get(h, port, user) or C.pool_put(
                    C.SSHBackend(h, user, key, port=int(port or 22), ask=self.w.ask_gui,
                                 confirm_host=self.w.confirm_host, known_hosts=known,
                                 key_data=key_data, passphrase=pw))
            root = C.Project.find_root(b, folder)
            return b, root

        def ok(r):
            self.connect_btn.setEnabled(True)
            if r[1] is None:                      # no project yet: offer to make one
                return self._offer_setup(r[0], folder)
            self.backend, root = r
            self.proj = C.Project(self.backend, root)
            self.folder.setText(root)
            self._set_connected(True, f"<span style='color:{OK_C}'>● {self.backend.label}</span>")
            self.refresh_all()
            pr = self.proj

            def check():
                return pr.has_code() and pr.code_outdated()
            self.w.call("", check, lambda old: old and not self.st.value("strainviz/skip_update_note", False,
                                                                           type=bool) and self._note_outdated())

        def err(ex):
            self.connect_btn.setEnabled(True)
            self._set_connected(False)
            msg = str(ex)
            if isinstance(ex, (OSError, EOFError)) and not isinstance(ex, C.ClusterError):
                msg = (f"Could not reach {host}: {ex}\n\nRAMSES can only be reached from the university network "
                       "– start the UzK VPN (vpngate.uni-koeln.de) first.")
            self.error(msg)

        self.w.call("Connecting…", go, ok, err)

    def _offer_setup(self, backend, folder, existing=False):
        """Make a StrainViz project folder on the cluster (with or without the StrainViz code)."""
        where = folder or "~/StrainViz-master"
        box = QMessageBox(self)
        box.setWindowTitle("Set up StrainViz on the cluster")
        box.setIcon(QMessageBox.Question)
        box.setText((f"Add the StrainViz code to <b>{where}</b>?" if existing else
                     f"No StrainViz project was found on the cluster. Set one up in <b>{where}</b>?"))
        box.setInformativeText(
            "<b>With the StrainViz code</b> – needed for the Gaussian engine. The original StrainViz "
            "(github.com/CurtisColwell/StrainViz, MIT licence) is fetched with git on the cluster – or downloaded "
            "here and uploaded if the cluster cannot reach GitHub – and StrainViz.bash is adapted (module from the "
            "job script, g16, python3).<br><br><b>Folder only</b> – enough for the ORCA engine: nothing is "
            "downloaded; Mol3D Bridge does the analysis.")
        b_code = box.addButton("With the StrainViz code", QMessageBox.AcceptRole)
        b_orca = None if existing else box.addButton("Folder only (ORCA)", QMessageBox.AcceptRole)
        box.addButton(QMessageBox.Cancel)
        box.exec()
        clicked = box.clickedButton()
        if clicked not in (b_code, b_orca) or clicked is None:
            if not existing:
                self.w.call("", lambda: C.pool_release(backend))
                self._set_connected(False)
            return
        with_code = clicked is b_code
        gauss = "g16"

        def go():
            return C.Project.setup(backend, folder, with_code, gauss)

        def ok(r):
            root, how = r
            self.backend, self.proj = backend, C.Project(backend, root)
            self.folder.setText(root)
            self.st.setValue("cluster/folder", root)
            self._set_connected(True, f"<span style='color:{OK_C}'>● {backend.label}</span>")
            self.refresh_all()
            QMessageBox.information(self, "StrainViz", f"StrainViz project ready in {root}:\n{how}.")

        def err(ex):
            if not existing:
                self.w.call("", lambda: C.pool_release(backend))
                self._set_connected(False)
            self.error(f"Setting up StrainViz failed: {ex}")

        self.w.call("Setting up StrainViz on the cluster…", go, ok, err)

    def setup_code(self):
        """'Set up StrainViz…' when connected: add the code to the current folder, or update it."""
        if self.proj is None:
            return
        if self.proj.has_code():
            if self.proj.code_outdated():
                return self.offer_update()
            return QMessageBox.information(self, "StrainViz", f"{self.proj.root} has the current StrainViz code.")
        self._offer_setup(self.backend, self.proj.root, existing=True)

    def _note_outdated(self):
        box = QMessageBox(self)
        box.setWindowTitle("StrainViz update available")
        box.setText("Your StrainViz scripts are from before the July 2026 trimming fix (issue #50).")
        box.setInformativeText("Update now? (Set up StrainViz… does it at any time.)")
        yes = box.addButton("Update…", QMessageBox.AcceptRole)
        box.addButton("Later", QMessageBox.RejectRole)
        never = box.addButton("Don't ask again", QMessageBox.DestructiveRole)
        box.exec()
        if box.clickedButton() is yes:
            self.offer_update()
        elif box.clickedButton() is never:
            self.st.setValue("strainviz/skip_update_note", True)

    def offer_update(self):
        r = QMessageBox.question(
            self, "Update StrainViz",
            "The StrainViz scripts in your folder are from before the July 2026 fix of the fragment-end "
            "trimming (StrainViz issue #50). Results differ slightly – e.g. [5]CPP: 107.0 (old) vs 109.1 kcal/mol "
            "(fixed).<br><br>Update scripts/ to the current StrainViz now? Your old scripts are kept as "
            "scripts.before-DATE; StrainViz.bash and your molecules are not touched.")
        if r != QMessageBox.Yes:
            return
        pr = self.proj
        self.w.call("Updating StrainViz on the cluster…", lambda: pr.update_code(),
                    lambda r_: QMessageBox.information(self, "StrainViz", f"Updated ({r_[1]}). The old scripts "
                                                       f"are in {r_[0]}."),
                    lambda ex: self.error(f"Update failed: {ex}"))

    def _ask(self, title, prompt, secret, box):
        PromptDialog.run(self, title, prompt, secret, box)
        if box["answer"] is not None and re.search(r"push|phone call", prompt, re.I) and box["answer"].strip() in "123":
            self.conn_lbl.setText("waiting for your approval on the phone…")
        box["ev"].set()

    def _hostkey(self, host, fp, box):
        r = QMessageBox.question(
            self, "New cluster",
            f"First connection to <b>{host}</b>.<br><br>Its key fingerprint is<br><tt>{fp}</tt><br><br>"
            "If this matches the fingerprint published by the cluster (or the one Termius showed you), "
            "click Yes. It is remembered for next time.")
        box["answer"] = r == QMessageBox.Yes
        box["ev"].set()

    def _busy(self, label):
        self.busy_lbl.setText(("⟳ " + label) if label else "")

    def error(self, msg):
        QMessageBox.warning(self, "StrainViz", str(msg))

    def _fail(self, ex):
        if self.backend is not None and hasattr(self.backend, "alive") and not self.backend.alive():
            self.backend, self.proj = None, None
            self._set_connected(False)
            return self.error("The connection to the cluster was lost (VPN, sleep or network change). "
                              "Click Connect to log in again.")
        self.error(ex)

    def call(self, label, fn, ok=None, err=None):
        if self.proj is None:
            return
        self.w.call(label, fn, ok, err or self._fail)

    def refresh_all(self):
        self.refresh_molecules()
        self.refresh_jobs()
        self.refresh_results()

    @property
    def settings(self):
        return self.settings_obj

    def _tab_changed(self, i):
        if self.proj is not None and i >= 2:
            (self.refresh_molecules, self.refresh_jobs, self.refresh_results)[i - 2]()

    def _tick(self):
        if self.backend is not None and hasattr(self.backend, "transport") and not self.backend.alive():
            return self._lost()
        if self.proj is None or self.w.pending:
            return
        active = any(self.proj.job_state(j)["state"] in C.ACTIVE for j in self.jobs)
        if active or self.tabs.currentIndex() == 3:
            self.refresh_jobs(quiet=True)

    # ------------------------------------------------------------------ 1: molecules
    def _molecules_tab(self):
        w = QWidget()
        h = QHBoxLayout(w)
        left = QVBoxLayout()
        self.mol_list = QListWidget()
        self.mol_list.currentRowChanged.connect(self._mol_selected)
        left.addWidget(QLabel("<b>Molecules</b> in input/"))
        left.addWidget(self.mol_list, 1)
        self.b_upload = QPushButton("New molecule…  (upload .xyz)")
        self.b_upload.clicked.connect(self.upload)
        self.b_refresh_m = QPushButton("Refresh")
        self.b_refresh_m.clicked.connect(self.refresh_molecules)
        left.addWidget(self.b_upload)
        left.addWidget(self.b_refresh_m)
        lw = QWidget()
        lw.setLayout(left)
        lw.setMaximumWidth(260)
        h.addWidget(lw)

        mid = QVBoxLayout()
        self.mview = MolView()
        self.mview.look_title = "StrainViz – structure"
        self.mview.setMinimumSize(380, 300)
        self.mview.empty_text = "Connect, then choose a molecule"
        self.mview.labels = "none"
        mid.addWidget(self.mview, 3)
        self.frag_tbl = _table(["Fragment", "Atoms", "Same as molecule", "Caps (H)"])
        self.frag_tbl.itemSelectionChanged.connect(self._frag_selected)
        self.frag_tbl.setMaximumHeight(170)
        mid.addWidget(QLabel("Fragments – click one to see its atoms in the molecule"))
        mid.addWidget(self.frag_tbl, 1)
        h.addLayout(mid, 1)

        right = QVBoxLayout()
        self.mol_title = QLabel("")
        self.mol_title.setTextFormat(Qt.RichText)
        self.mol_checks = QLabel("")
        self.mol_checks.setTextFormat(Qt.RichText)
        self.mol_checks.setWordWrap(True)
        right.addWidget(self.mol_title)
        right.addWidget(self.mol_checks)
        box, self.set_edits = self.settings_obj.box()
        right.addWidget(QLabel("<b>Job settings</b>"))
        self.inherit_note = QLabel("")
        self.inherit_note.setWordWrap(True)
        self.inherit_note.setStyleSheet("color:#1e6b3a")
        right.addWidget(self.inherit_note)
        right.addWidget(box)
        self.b_submit = QPushButton("Submit StrainViz job")
        self.b_submit.setMinimumHeight(38)
        self.b_submit.setStyleSheet("QPushButton:enabled { background:#1e88e5; color:white; font-weight:bold; }")
        self.b_submit.clicked.connect(self.submit)
        right.addWidget(self.b_submit)
        note = QLabel("Gaussian: the job runs StrainViz.bash exactly like strainviz_job.sh. ORCA: the same two "
                      "runs per fragment with ORCA; Mol3D Bridge then does the StrainViz analysis (same method, "
                      "same result files). Results appear in tab 5.")
        note.setWordWrap(True)
        note.setStyleSheet("color: gray")
        right.addWidget(note)
        right.addStretch(1)
        rw = QWidget()
        rw.setLayout(right)
        rw.setFixedWidth(330)
        h.addWidget(rw)
        return w

    def refresh_molecules(self):
        if self.proj is None:
            return
        keep = self._cur_mol().name if self._cur_mol() else None

        def ok(ms):
            self.mols = ms
            self.mol_list.blockSignals(True)
            self.mol_list.clear()
            row = 0
            for k, m in enumerate(ms):
                lvl = "error" if not m.ok else ("warn" if any(l == "warn" for l, _ in m.checks) else "ok")
                sym, col = {"ok": ("✓", OK_C), "warn": ("⚠", WARN_C), "error": ("✗", ERR_C)}[lvl]
                it = QListWidgetItem(f"{sym}  {m.name}   ({formula_or_n(m)})")
                it.setForeground(QColor(col))
                self.mol_list.addItem(it)
                if m.name == (self._want_mol or keep):
                    row = k
            self.mol_list.blockSignals(False)
            if any(m.name == self._want_mol for m in ms):
                self._want_mol = None
            if ms:
                self.mol_list.setCurrentRow(row)
            self._mol_selected()

        self.call("Reading molecules…", self.proj.molecules, ok)

    def _cur_mol(self):
        r = self.mol_list.currentRow() if hasattr(self, "mol_list") else -1
        return self.mols[r] if 0 <= r < len(self.mols) else None

    def _mol_selected(self, *_):
        if not hasattr(self, "b_submit"):
            return
        m = self._cur_mol()
        self.b_submit.setEnabled(bool(m and m.ok and self.proj))
        self.frag_tbl.setRowCount(0)
        if not m:
            self.mol_title.setText("")
            self.mol_checks.setText("")
            self.mview.set_molecule(None)
            return
        self.mol_title.setText(f"<span style='font-size:15px'><b>{m.name}</b></span><br>"
                               f"<span style='color:gray'>{len(m.atoms)} atoms · {C.formula(m.atoms)}</span>")
        self.mol_checks.setText("<br>".join(_check_html(l, t) for l, t in m.checks))
        self._inherit_opt_settings(m.name)
        mol = None
        try:
            mol = strain._mol_from_strainviz_xyz(m.xyz_text) if m.atoms else None
        except Exception:  # noqa: BLE001
            pass
        self.mview.set_molecule(mol)
        for f in m.fragments:
            r = self.frag_tbl.rowCount()
            self.frag_tbl.insertRow(r)
            self.frag_tbl.setItem(r, 0, _item(f["name"], data=f["name"]))
            self.frag_tbl.setItem(r, 1, _item(f["atoms"], align=Qt.AlignCenter))
            self.frag_tbl.setItem(r, 2, _item(f["matched"], ERR_C if not f["matched"] else None, Qt.AlignCenter))
            self.frag_tbl.setItem(r, 3, _item(f["caps"], WARN_C if f["odd_caps"] else None, Qt.AlignCenter))
        self.frag_tbl.resizeColumnsToContents()

    def opt_job_for(self, name):
        """The newest optimization job (tab 1) of this molecule, if any."""
        for j in getattr(self, "jobs", None) or []:
            if j.get("kind") == "opt" and j.get("molecule") == name:
                return j
        return None

    def _inherit_opt_settings(self, name):
        """Submit uses the program, method and resources of the molecule's optimization (once per molecule;
        your later changes stay)."""
        j = self.opt_job_for(name)
        done = self.__dict__.setdefault("_inherited", set())
        if not j:
            self.inherit_note.setText("")
            return
        if name not in done:
            done.add(name)
            vals = {"engine": "ORCA" if j.get("engine") == "ORCA" else "Gaussian"}
            th = str(j.get("theory", ""))
            if vals["engine"] == "ORCA":
                vals["orca_keywords"] = th[5:] if th.startswith("ORCA ") else th
            elif th:
                vals["theory"] = th
            for k in ("cores", "memory", "time", "partition"):
                if j.get(k) not in (None, ""):
                    vals[k] = str(j[k])
            edits = self.set_edits
            for k, v in vals.items():
                e = edits.get(k)
                if e is not None and e.text() != v:
                    e.setText(v)                     # → Settings._set: stored and shown in every box
        th = j.get("theory", "")
        self.inherit_note.setText(f"Same settings as the optimization of {name} (job {j['id']}: {th}).")

    def _frag_selected(self):
        m = self._cur_mol()
        rows = self.frag_tbl.selectionModel().selectedRows()
        if not m or not rows or self.mview.mol is None:
            return
        f = m.fragments[rows[0].row()]
        fat = set(C.parse_xyz(f["text"]))
        self.mview.sel = [i for i, a in enumerate(m.atoms) if a in fat]
        self.mview.update()

    def upload(self):
        d = UploadDialog(self, self.st.value("lastdir", os.path.expanduser("~")))
        if not d.exec():
            return
        self.st.setValue("lastdir", d.start)
        name = d.name.text().strip()
        if any(m.name == name for m in self.mols) and QMessageBox.question(
                self, "StrainViz", f"{name} already exists on the cluster. Replace its input files?") != QMessageBox.Yes:
            return
        base, frags = d.base, d.frags

        def ok(_):
            self._want_mol = name
            self.statusBar().showMessage(f"{name} uploaded.", 8000)
            self.refresh_molecules()
            QTimer.singleShot(1500, lambda: self._select_mol(name))

        self.call(f"Uploading {name}…", lambda: self.proj.upload_molecule(name, base, frags), ok)

    def _select_mol(self, name):
        for k, m in enumerate(self.mols):
            if m.name == name:
                self.mol_list.setCurrentRow(k)

    def submit(self):
        m = self._cur_mol()
        if not m or self.proj is None:
            return
        s = self.settings_obj.values()
        e = C.validate_settings(s)
        if e:
            return self.error(e)
        warn = [t for l, t in m.checks if l == "warn"]
        orca = s.get("engine") == "ORCA"
        if orca:
            cores = max(1, int(s["cores"]))
            per_core = C._mem_mb(s["memory"]) / cores / 1024
            if per_core < 2:
                good = f"{4 * cores}gb"
                r = QMessageBox.question(
                    self, "Memory",
                    f"{s['memory']} for {cores} cores is only {per_core:.1f} GB per core. ORCA fragments that run "
                    f"side by side can run out of memory (SLURM then stops them: 'signal 9 (Killed)').\n\n"
                    f"Use {good} (4 GB per core) instead?",
                    QMessageBox.Yes | QMessageBox.No | QMessageBox.Cancel)
                if r == QMessageBox.Cancel:
                    return
                if r == QMessageBox.Yes:
                    s["memory"] = good
                    ed = getattr(self, "set_edits", {}).get("memory")
                    if ed is not None:
                        ed.setText(good)
        text = (f"Submit StrainViz for <b>{m.name}</b>?<br><br>{len(m.fragments)} fragments → "
                f"{2 * len(m.fragments)} {'ORCA' if orca else 'Gaussian'} runs<br>"
                f"{('ORCA ' + s['orca_keywords']) if orca else s['theory']} · {s['cores']} cores · {s['memory']} · "
                f"max {s['time']}" + (f"<br><br>Results: output/{m.name}_ORCA (analysed by Mol3D Bridge when the "
                                      "job has finished)" if orca else ""))
        if warn:
            text += "<br><br>" + "<br>".join("⚠ " + t for t in warn)
        if QMessageBox.question(self, "Submit", text) != QMessageBox.Yes:
            return

        def ok(jobid):
            self.statusBar().showMessage(f"Job {jobid} submitted for {m.name}.", 10000)
            self._select_job = jobid
            self.tabs.setCurrentIndex(3)

        self.call("Submitting…", lambda: (self.proj.submit_orca if orca else self.proj.submit)(m, s), ok)

    # ------------------------------------------------------------------ 2: jobs
    def _jobs_tab(self):
        w = QWidget()
        v = QVBoxLayout(w)
        sp = QSplitter(Qt.Vertical)
        self.job_tbl = _table(["Job", "Molecule", "State", "Progress", "Step", "Run time", "Node / reason",
                               "Submitted", "Theory"])
        self.job_tbl.itemSelectionChanged.connect(self._job_selected)
        self.job_tbl.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        sp.addWidget(self.job_tbl)
        lw = QWidget()
        lv = QVBoxLayout(lw)
        lv.setContentsMargins(0, 0, 0, 0)
        row = QHBoxLayout()
        self.log_title = QLabel("")
        self.log_title.setTextFormat(Qt.RichText)
        self.r_log = QRadioButton("Job log")
        self.r_g16 = QRadioButton("Newest Gaussian / ORCA output")
        self.r_g16.setToolTip("The newest .out / .log the job wrote – Gaussian or ORCA, whichever the job runs")
        self.r_log.setChecked(True)
        self.r_log.toggled.connect(lambda _: self.load_log())
        row.addWidget(self.log_title, 1)
        row.addWidget(self.r_log)
        row.addWidget(self.r_g16)
        self.b_cancel = QPushButton("Cancel job")
        self.b_cancel.clicked.connect(self.cancel_job)
        self.b_show = QPushButton("Show result")
        self.b_show.clicked.connect(self._job_result)
        self.b_refresh_j = QPushButton("Refresh")
        self.b_refresh_j.clicked.connect(lambda: self.refresh_jobs())
        self.b_remove = QPushButton("Remove…")
        self.b_remove.setToolTip("Take the job off the list and move its files to the scratch space "
                                 "(/scratch/$USER/strainviz-removed-calculations) – frees your home folder")
        self.b_remove.clicked.connect(self.remove_job)
        for b in (self.b_show, self.b_cancel, self.b_remove, self.b_refresh_j):
            row.addWidget(b)
        lv.addLayout(row)
        self.job_msgs = QLabel("")
        self.job_msgs.setTextFormat(Qt.RichText)
        self.job_msgs.setWordWrap(True)
        lv.addWidget(self.job_msgs)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setLineWrapMode(QPlainTextEdit.NoWrap)
        f = QFont("Consolas" if os.name == "nt" else "Monospace")
        f.setStyleHint(QFont.Monospace)
        f.setPointSize(9)
        self.log.setFont(f)
        lv.addWidget(self.log, 1)
        sp.addWidget(lw)
        sp.setSizes([300, 450])
        v.addWidget(sp)
        hint = QLabel("States update every 15 s while a job is waiting or running (F5 = now). Jobs submitted with "
                      "svui in the terminal show up here too.")
        hint.setStyleSheet("color: gray")
        v.addWidget(hint)
        return w

    def refresh_jobs(self, quiet=False):
        if self.proj is None:
            return
        pr = self.proj

        def go():
            jobs = pr.jobs()
            pr.refresh_states(jobs)
            prog = {}
            for j in jobs[:40]:
                st = pr.job_state(j)["state"]
                if st == "PENDING":
                    continue
                prev = getattr(self, "_prog", {}).get(j["id"])
                if prev and st not in C.ACTIVE and prev.get("final"):
                    prog[j["id"]] = prev
                    continue
                p = pr.progress(j)
                if j.get("engine") == "ORCA" and j.get("kind") != "opt" and p.get("orca_done") \
                        and not p["finished"] and st not in C.ACTIVE:
                    try:                                  # ORCA StrainViz: the strain analysis runs here
                        pr.analyse_orca(j, os.path.join(user_data_dir(), "strainviz_orca"),
                                        trim=self.st.value("strainviz/trim", True, type=bool))
                        p = pr.progress(j)
                    except Exception as ex:  # noqa: BLE001
                        p["stage"] = f"strain analysis failed: {ex}"
                        p["failed"] = p.get("failed", []) + ["analysis"]
                p["final"] = st not in C.ACTIVE
                prog[j["id"]] = p
            return jobs, prog

        def ok(r):
            self.jobs, self._prog = r
            self._fill_jobs()
            self.load_log(quiet=True)
            m = self._cur_mol() if hasattr(self, "inherit_note") else None
            if m is not None:
                self._inherit_opt_settings(m.name)

        self.call("" if quiet else "Checking jobs…", go, ok)

    def _fill_jobs(self):
        if self.proj is None:
            return
        keep = getattr(self, "_select_job", None) or (self._cur_job()["id"] if self._cur_job() else self._log_job)
        self._select_job = None
        t = self.job_tbl
        t.blockSignals(True)
        t.setRowCount(0)
        sel = 0
        for k, j in enumerate(self.jobs[:40]):
            st = self.proj.job_state(j)
            p = self._prog.get(j["id"])
            state = st["state"]
            t.insertRow(k)
            t.setItem(k, 0, _item(j["id"], data=j["id"]))
            t.setItem(k, 1, _item(j["molecule"] + ("  · optimization" if j.get("kind") == "opt" else "")
                                  + ("  · ORCA" if j.get("engine") == "ORCA" else "")))
            t.setItem(k, 2, _item(state, STATE_C.get(state)))
            bar = QProgressBar()
            if j.get("kind") == "opt":                  # an optimization has no known number of steps
                running = state == "RUNNING" and not (p and p["finished"])
                bar.setRange(0, 0 if running else 1)
                bar.setValue(1 if (p and p["finished"]) else 0)
            else:
                n = max(1, (p or {}).get("steps") or 2 * (j.get("fragments") or 1))
                done = (p or {}).get("done_steps", 0)
                bar.setRange(0, n)
                bar.setValue(n if (p and p["finished"]) else min(done, n))
            bar.setFormat("%p%")
            if state in ("FAILED", "TIMEOUT", "CANCELLED", "OUT_OF_MEMORY", "NODE_FAIL") or (p and p["failed"]):
                bar.setStyleSheet("QProgressBar::chunk { background: #c62828; }")
            elif p and p["finished"]:
                bar.setStyleSheet("QProgressBar::chunk { background: #2e7d32; }")
            t.setCellWidget(k, 3, bar)
            stage = "waiting in the queue" if state == "PENDING" else (p or {}).get("stage", "")
            t.setItem(k, 4, _item(stage))
            t.setItem(k, 5, _item(st.get("elapsed", "")))
            t.setItem(k, 6, _item(st.get("node") or st.get("reason", "")))
            sub = datetime.datetime.fromtimestamp(j.get("submitted", 0)).strftime("%d.%m. %H:%M")
            t.setItem(k, 7, _item(sub))
            t.setItem(k, 8, _item(j.get("theory", "")))
            if j["id"] == keep:
                sel = k
        t.blockSignals(False)
        t.resizeColumnsToContents()
        t.setColumnWidth(3, 130)
        if self.jobs:
            t.selectRow(sel)
        self._job_selected()

    def _cur_job(self):
        rows = self.job_tbl.selectionModel().selectedRows() if hasattr(self, "job_tbl") else []
        if not rows:
            return None
        jid = self.job_tbl.item(rows[0].row(), 0).data(Qt.UserRole)
        return next((j for j in self.jobs if j["id"] == jid), None)

    def _job_selected(self):
        j = self._cur_job()
        on = self.proj is not None and j is not None
        state = self.proj.job_state(j)["state"] if on else ""
        self.b_cancel.setEnabled(on and state in C.ACTIVE)
        self.b_remove.setEnabled(on and state not in C.ACTIVE)
        p = self._prog.get(j["id"]) if on else None
        self.b_show.setEnabled(bool(p and p["finished"]))
        self.b_show.setText("Use optimized structure  →  2 Fragments" if j and j.get("kind") == "opt"
                            else "Show result")
        if not j:
            self.log_title.setText("")
            self.job_msgs.setText("")
            return
        self.log_title.setText(f"<b>{j['molecule']}</b> – job {j['id']}")
        msgs = []
        if p:
            if p.get("kind") == "opt":
                if p.get("error"):
                    msgs.append(("error", f"{C.Project.job_program(j)} stopped with an error – see the end of the "
                                          "log below."))
                if p.get("imag"):
                    msgs.append(("warn", f"{p['imag']} imaginary frequenc{'y' if p['imag'] == 1 else 'ies'}: "
                                         "not a minimum. Displace along the mode (open the .log in the main "
                                         "window) and optimize again."))
                if p.get("energy"):
                    msgs.append(("ok", f"last SCF energy {p['energy']} Eh"))
            elif p["failed"]:
                prog = C.Project.job_program(j)
                msgs.append(("error", f"{prog} failed for: " + ", ".join(p["failed"]) +
                             f" – choose 'Newest {prog} output' to see the error."))
            if p["negative"]:
                msgs.append(("warn", "Negative strain energies in: " + ", ".join(p["negative"]) +
                             " (StrainViz: the fragments may be too small)."))
            if p["not_covered"]:
                msgs.append(("warn", "The fragments do not cover the whole molecule."))
            if p["totals"]:
                msgs.append(("ok", "  ·  ".join(f"{k} {v:.2f}" for k, v in p["totals"].items()) + " kcal/mol"))
        if state == "PENDING":
            msgs.append(("ok", "Waiting for a free node" + (f" ({self.proj.job_state(j)['reason']})"
                                                             if self.proj.job_state(j).get("reason") else "") + "."))
        self.job_msgs.setText("<br>".join(_check_html(l, t) for l, t in msgs))
        if self._log_job != j["id"]:
            self._log_job = j["id"]
            self.log.setPlainText("")
            self.load_log()

    def load_log(self, quiet=False):
        j = self._cur_job()
        if not j or self.proj is None:
            return
        g16 = self.r_g16.isChecked()
        pr = self.proj
        prog = C.Project.job_program(j)
        self.r_g16.setText(f"Newest {prog} output")

        def go():
            if g16:
                return pr.newest_output(j)
            return None, pr.log(j, tail=200000)

        def ok(r):
            name, text = r
            if self._cur_job() is not j:
                return
            if g16 and not name:
                text = f"(no {prog} output from this job yet)"
            elif not text:
                text = "(the log is created when the job starts)"
            elif g16:
                text = f"=== {name} (end) ===\n" + text
            sb = self.log.verticalScrollBar()
            at_end = sb.value() >= sb.maximum() - 4
            if text != self.log.toPlainText():
                self.log.setPlainText(text)
                if at_end or not quiet:
                    sb.setValue(sb.maximum())

        self.call("" if quiet else "Reading log…", go, ok)

    def cancel_job(self):
        j = self._cur_job()
        if not j or QMessageBox.question(self, "Cancel", f"Cancel job {j['id']} ({j['molecule']})?\n"
                                         "Calculations that are not finished are lost.") != QMessageBox.Yes:
            return
        self.call("Cancelling…", lambda: self.proj.cancel(j), lambda _: self.refresh_jobs())

    def remove_job(self):
        j = self._cur_job()
        if not j or self.proj is None:
            return
        if self.proj.job_state(j).get("state") in C.ACTIVE:
            return self.error(f"Job {j['id']} is still running – cancel it first.")
        items, gdirs = self.proj.removal_plan(j)
        rel = lambda p: p[len(self.proj.root.rstrip("/")) + 1:] if p.startswith(self.proj.root) else p  # noqa: E731
        what = [rel(p) for p in items] + [rel(d) + "/  (Gaussian outputs – the fragment .xyz files stay)"
                                          for d in gdirs]
        text = (f"Remove job {j['id']} ({j['molecule']}) from the list?\n\nThese are moved to the scratch space\n"
                f"  {C.Project.REMOVED}/…_{j['molecule']}_{j['id']}/\n\n" +
                "\n".join("  • " + w for w in what) +
                "\n\nThey no longer count against your home folder. Scratch is not backed up and may be cleaned "
                "by the cluster after some time – copy anything you want to keep.")
        if QMessageBox.question(self, "Remove calculation", text) != QMessageBox.Yes:
            return

        def ok(r):
            dest, moved = r
            self.statusBar().showMessage(f"Job {j['id']} removed – {len(moved)} item(s) moved to {dest}", 15000)
            self.refresh_jobs()
            if hasattr(self, "refresh_results"):
                self.refresh_results()

        self.call("Moving the files to scratch…", lambda: self.proj.remove_job(j), ok)

    def _job_result(self):
        j = self._cur_job()
        if not j:
            return
        if j.get("kind") == "opt":
            return self.use_opt(j)
        self._want_result = j.get("result", j["molecule"])
        self.tabs.setCurrentIndex(4)

    def use_opt(self, j):
        """Optimized geometry (from the Gaussian log on the cluster) → fragment editor."""
        def ok(r):
            from .calc_panel import mol_for
            notes = []
            if not r.normal:
                notes.append(f"{'ORCA' if j.get('engine') == 'ORCA' else 'Gaussian'} did not terminate normally.")
            if not any(f.converged for f in r.frames):
                notes.append("The optimization did not converge.")
            if r.n_imag:
                notes.append(f"{r.n_imag} imaginary frequency – this is not a minimum.")
            if notes and QMessageBox.question(
                    self, "Optimized structure", "\n".join(notes) + "\n\nUse this geometry anyway?") != QMessageBox.Yes:
                return
            try:
                mol = mol_for(r)
            except Exception as ex:  # noqa: BLE001
                return self.error(str(ex))
            e = r.final_energy
            if self.frag_tab.set_structure(mol, j["molecule"], f"optimized, job {j['id']}" +
                                           (f", E = {e:.6f} Eh" if e is not None else "")):
                self.prep_tab.set_mol(mol, j["molecule"], f"optimization job {j['id']}")
                self.tabs.setCurrentIndex(1)

        self.call("Downloading the optimized structure…", lambda: self.proj.opt_result(j), ok)

    # ------------------------------------------------------------------ 3: results
    def _results_tab(self):
        w = QWidget()
        h = QHBoxLayout(w)
        left = QVBoxLayout()
        left.addWidget(QLabel("<b>Results</b> in output/"))
        self.res_list = QListWidget()
        self.res_list.currentRowChanged.connect(self._res_selected)
        left.addWidget(self.res_list, 1)
        self.b_refresh_r = QPushButton("Refresh")
        self.b_refresh_r.clicked.connect(self.refresh_results)
        left.addWidget(self.b_refresh_r)
        lw = QWidget()
        lw.setLayout(left)
        lw.setMaximumWidth(260)
        h.addWidget(lw)
        self.rview = MolView()
        self.rview.look_title = "StrainViz – results"
        self.rview.empty_text = "Choose a result"
        self.rview.labels = "none"
        self.rview.index_base = 1
        h.addWidget(self.rview, 1)
        right = QVBoxLayout()
        self.res_title = QLabel("")
        self.res_title.setTextFormat(Qt.RichText)
        self.res_title.setWordWrap(True)
        self.kind = QComboBox()
        self.kind.currentTextChanged.connect(self._show_kind)
        self.legend = Legend()
        from .strain_panel import ScaleBox
        self.scale = ScaleBox(self.st)
        self.scale.changed.connect(lambda: self._show_kind(self.kind.currentText()))
        self.res_tot = QLabel("")
        self.res_tot.setTextFormat(Qt.RichText)
        self.res_flags = QLabel("")
        self.res_flags.setWordWrap(True)
        self.res_flags.setStyleSheet(f"color: {WARN_C}")
        self.top = QListWidget()
        self.top.itemClicked.connect(self._pick_bond)
        self.b_main = QPushButton("Open in the main window")
        self.b_main.clicked.connect(self._open_main)
        self.b_folder = QPushButton("Show the downloaded files")
        self.b_folder.clicked.connect(lambda: self.res and QDesktopServices.openUrl(
            QUrl.fromLocalFile(self.res.source)))
        self.save_lbl = QLabel("")
        self.save_lbl.setWordWrap(True)
        self.save_lbl.setStyleSheet("color: gray")
        row = QHBoxLayout()
        row.addWidget(QLabel("Show"))
        row.addWidget(self.kind, 1)
        for x in (self.res_title, row, self.legend, self.scale, self.res_tot, self.res_flags, QLabel("Most strained bonds"),
                  self.top, self.b_main, self.b_folder, self.save_lbl):
            (right.addLayout if isinstance(x, QHBoxLayout) else right.addWidget)(x)
        right.setStretchFactor(self.top, 1)
        rw = QWidget()
        rw.setLayout(right)
        rw.setFixedWidth(300)
        h.addWidget(rw)
        self.b_main.setEnabled(False)
        self.b_folder.setEnabled(False)
        return w

    def results_root(self):
        d = os.path.join(QStandardPaths.writableLocation(QStandardPaths.DocumentsLocation) or os.path.expanduser("~"),
                         "Mol3D Bridge", "StrainViz results")
        return self.st.value("cluster/results_root", d) or d

    def refresh_results(self):
        if self.proj is None:
            return

        def ok(rs):
            keep = getattr(self, "_want_result", None) or (self.results[self.res_list.currentRow()]["name"]
                                                            if 0 <= self.res_list.currentRow() < len(self.results) else None)
            self._want_result = None
            self.results = sorted(rs, key=lambda r: -r["mtime"])
            self.res_list.blockSignals(True)
            self.res_list.clear()
            row = -1
            for k, r in enumerate(self.results):
                when = datetime.datetime.fromtimestamp(r["mtime"]).strftime("%d.%m.%Y %H:%M")
                self.res_list.addItem(f"{r['name']}\n   {when}")
                if r["name"] == keep:
                    row = k
            self.res_list.blockSignals(False)
            if row >= 0:
                self.res_list.setCurrentRow(row)

        self.call("Reading results…", self.proj.results, ok)

    def _res_selected(self, row):
        if not (0 <= row < len(self.results)) or self.proj is None:
            return
        r = self.results[row]
        dest = self.results_root()
        jobs = self.jobs

        def ok(local):
            try:
                res = strain.load(local)
            except Exception as ex:  # noqa: BLE001
                return self.error(f"Could not read the result {r['name']}:\n{ex}")
            self.res = res
            self.rview.set_molecule(res.mol)
            info = res.info or {}
            sub = " · ".join(x for x in (info.get("theory"), f"job {info['job_id']}" if info.get("job_id") else "") if x)
            self.res_title.setText(f"<span style='font-size:15px'><b>{res.name}</b></span><br>"
                                   f"<span style='color:gray'>{sub}</span>")
            self.kind.blockSignals(True)
            self.kind.clear()
            self.kind.addItems([k for k, _ in strain.KINDS if k in res.kinds])
            self.kind.blockSignals(False)
            rows = "".join(f"<tr><td>{k}</td><td align='right'>{res.totals[k]:.2f}</td><td>&nbsp;kcal/mol</td></tr>"
                           for k, _ in strain.KINDS if k in res.totals)
            self.res_tot.setText(f"<table cellspacing='2'>{rows}</table>")
            flags = info.get("flags") or []
            self.res_flags.setText("\n".join("⚠ " + f for f in flags))
            self.res_flags.setVisible(bool(flags))
            self.save_lbl.setText("Saved on this PC in " + local)
            self.b_main.setEnabled(True)
            self.b_folder.setEnabled(True)
            self._show_kind(self.kind.currentText())

        self.call(f"Downloading {r['name']}…", lambda: self.proj.download_result(r, dest, jobs), ok)

    def _show_kind(self, kind):
        if not self.res or not kind:
            return
        from .strain_panel import apply_scale
        lo, hi, span, cmap = apply_scale(self.rview, self.res, kind, self.scale, self.legend)
        self.top.clear()
        for (i, j), v in self.res.top(kind, 25):
            it = QListWidgetItem(f"{self.res.label(i)}–{self.res.label(j)}    {v:.3f} kcal/mol")
            it.setForeground(QColor.fromRgbF(*strain.cmap_rgb((v - lo) / span, cmap)).darker(150))
            it.setData(Qt.UserRole, (i, j))
            self.top.addItem(it)

    def _pick_bond(self, item):
        i, j = item.data(Qt.UserRole)
        self.rview.sel = [i, j]
        self.rview.update()
        self.rview.selectionChanged.emit(self.rview.measurement())

    def _open_main(self):
        if not self.res:
            return
        from .strain_panel import open_strain
        open_strain(self.main, self.res.source)
        self.main.show()
        self.main.raise_()
        self.main.activateWindow()

    def closeEvent(self, ev):
        super().closeEvent(ev)


def formula_or_n(m):
    return C.formula(m.atoms) if m.atoms else "?"


def open_cluster(main, take_structure=False):
    if getattr(main, "cluster_win", None) is None:
        main.cluster_win = ClusterWindow(main)
    if take_structure and main.mol is not None:
        main.cluster_win.prep_tab.take_from_main()
        main.cluster_win.tabs.setCurrentIndex(0)
    main.cluster_win.show()
    main.cluster_win.raise_()
    main.cluster_win.activateWindow()
    return main.cluster_win
