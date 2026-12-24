"""Cluster window, Termius-style: saved hosts, SSH terminals, SFTP file browser, Gaussian/ORCA jobs."""
from __future__ import annotations

import json
import os
import posixpath
import shlex
import shutil
import stat
import threading
import time

from PySide6.QtCore import QMimeData, QObject, Qt, QTimer, QUrl, Signal
from PySide6.QtGui import QColor, QDesktopServices, QFont, QKeySequence, QShortcut
from PySide6.QtWidgets import (QAbstractItemView, QApplication, QCheckBox, QComboBox, QDialog,
                               QDialogButtonBox, QFileDialog, QFormLayout, QFrame, QGridLayout, QHBoxLayout,
                               QHeaderView, QInputDialog, QLabel, QLineEdit, QListWidget, QListWidgetItem,
                               QMainWindow, QMenu, QMessageBox, QPlainTextEdit, QProgressBar, QPushButton,
                               QSpinBox, QSplitter, QStyle, QTableWidget, QTableWidgetItem, QTabWidget,
                               QToolButton, QTreeWidget, QTreeWidgetItem, QVBoxLayout, QWidget)

from . import calcjobs as J
from . import cluster as C
from .app import user_data_dir
from .cluster_window import ERR_C, OK_C, STATE_C, WARN_C, KeyDialog, PromptDialog, Worker

MIME = "application/x-mol3d-paths"
OPENABLE = (".xyz", ".mol", ".sdf", ".pdb", ".mol2", ".cube", ".cub", ".fchk", ".fch", ".molden", ".input",
            ".gjf", ".com", ".inp", ".out", ".log", ".zmat", ".cdx", ".cdxml", ".trj", ".coord")
TEXT_EXT = (".gjf", ".com", ".inp", ".out", ".log", ".sh", ".txt", ".xyz", ".slurm", ".py", ".json", ".csv",
            ".dat", ".bash", ".needs", ".zmat", ".coord", ".in", ".yaml", ".yml", ".cfg", ".md")
DEFAULT_HOSTS = [
    {"name": "RAMSES (login 1)", "host": "ramses1.itcc.uni-koeln.de", "port": 22, "user": "", "key": ""},
    {"name": "RAMSES (login 4)", "host": "ramses4.itcc.uni-koeln.de", "port": 22, "user": "", "key": ""},
]


def mono(size=9):
    import sys
    f = QFont("Consolas" if sys.platform.startswith("win") else "Menlo" if sys.platform == "darwin" else "Monospace")
    f.setStyleHint(QFont.Monospace)
    f.setPointSize(size)
    return f


def human(n):
    n = float(n or 0)
    for u in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024 or u == "TB":
            return f"{n:.0f} {u}" if u == "B" else f"{n:.1f} {u}"
        n /= 1024


def when(t):
    return time.strftime("%Y-%m-%d %H:%M", time.localtime(t)) if t else ""


# ======================================================================================
# saved hosts
# ======================================================================================
class HostDialog(QDialog):
    def __init__(self, parent, h):
        super().__init__(parent)
        self.setWindowTitle("Host")
        self.h = dict(h)
        self.key_data = None
        self.passphrase = None
        f = QFormLayout(self)
        self.name = QLineEdit(h.get("name", ""))
        self.host = QLineEdit(h.get("host", ""))
        self.host.setPlaceholderText("e.g. ramses1.itcc.uni-koeln.de")
        self.port = QSpinBox()
        self.port.setRange(1, 65535)
        self.port.setValue(int(h.get("port", 22) or 22))
        self.user = QLineEdit(h.get("user", ""))
        row = QHBoxLayout()
        self.key = QLineEdit(h.get("key", ""))
        self.key.setReadOnly(True)
        self.key.setPlaceholderText("none – ssh-agent / Pageant, or password")
        kb = QPushButton("SSH key…")
        kb.clicked.connect(self._key)
        row.addWidget(self.key, 1)
        row.addWidget(kb)
        self.start = QLineEdit(h.get("start", ""))
        self.start.setPlaceholderText("folder the file browser opens (empty: home)")
        f.addRow("Name", self.name)
        f.addRow("Host", self.host)
        f.addRow("Port", self.port)
        f.addRow("User", self.user)
        f.addRow("Key", row)
        f.addRow("Start folder", self.start)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self._ok)
        bb.rejected.connect(self.reject)
        f.addRow(bb)
        self.resize(520, 10)

    def _key(self):
        d = KeyDialog(self, self.key.text(), self.key_data, self.passphrase)
        if d.exec():
            self.key.setText(d.result_path or ("(pasted key – this session only)" if d.result_data else ""))
            self.key_data, self.passphrase = d.result_data, d.result_passphrase

    def _ok(self):
        if not self.host.text().strip() or not self.user.text().strip():
            return QMessageBox.warning(self, "Host", "Enter the host and the user name.")
        self.h.update(name=self.name.text().strip() or f"{self.user.text().strip()}@{self.host.text().strip()}",
                      host=self.host.text().strip(), port=self.port.value(), user=self.user.text().strip(),
                      key="" if self.key_data else self.key.text().strip(), start=self.start.text().strip())
        self.accept()


# ======================================================================================
# file systems for the two panes
# ======================================================================================
class LocalFS:
    remote = False
    sep = os.sep

    def home(self):
        return os.path.expanduser("~")

    def join(self, *a):
        return os.path.join(*a)

    def parent(self, p):
        return os.path.dirname(p.rstrip("\\/")) or p

    def norm(self, p):
        return os.path.abspath(os.path.expanduser(p))

    def listdir(self, p):
        out = []
        with os.scandir(p) as it:
            for e in it:
                try:
                    s = e.stat()
                    out.append((e.name, e.is_dir(), s.st_mtime, s.st_size))
                except OSError:
                    pass
        return out

    def mkdir(self, p):
        os.makedirs(p, exist_ok=True)

    def rename(self, a, b):
        os.rename(a, b)

    def remove(self, p):
        shutil.rmtree(p) if os.path.isdir(p) and not os.path.islink(p) else os.remove(p)

    def isdir(self, p):
        return os.path.isdir(p)


class RemoteFS:
    remote = True
    sep = "/"

    def __init__(self, backend):
        self.b = backend
        self.lock = threading.RLock()
        self._sftp = None
        self._home = None

    @property
    def sftp(self):
        if self._sftp is None:
            self._sftp = self.b.paramiko.SFTPClient.from_transport(self.b.transport)
        return self._sftp

    def home(self):
        if self._home is None:
            with self.lock:
                self._home = self.sftp.normalize(".")
        return self._home

    def join(self, *a):
        return posixpath.join(*a)

    def parent(self, p):
        return posixpath.dirname(p.rstrip("/")) or "/"

    def norm(self, p):
        p = p.strip() or "~"
        if p == "~" or p.startswith("~/"):
            p = posixpath.join(self.home(), p[2:])
        with self.lock:
            return self.sftp.normalize(p)

    def listdir(self, p):
        with self.lock:
            out = []
            for a in self.sftp.listdir_attr(p):
                isdir = stat.S_ISDIR(a.st_mode or 0)
                if stat.S_ISLNK(a.st_mode or 0):
                    try:
                        isdir = stat.S_ISDIR(self.sftp.stat(posixpath.join(p, a.filename)).st_mode)
                    except IOError:
                        pass
                out.append((a.filename, isdir, a.st_mtime or 0, a.st_size or 0))
            return out

    def mkdir(self, p):
        with self.lock:
            self.sftp.mkdir(p)

    def rename(self, a, b):
        with self.lock:
            self.sftp.rename(a, b)

    def remove(self, p):
        with self.lock:
            if self.isdir(p):
                for n, isdir, _, _ in self.listdir(p):
                    self.remove(posixpath.join(p, n))
                self.sftp.rmdir(p)
            else:
                self.sftp.remove(p)

    def isdir(self, p):
        with self.lock:
            try:
                return stat.S_ISDIR(self.sftp.stat(p).st_mode)
            except IOError:
                return False

    def read(self, p, limit=None):
        with self.lock:
            with self.sftp.open(p, "rb") as fh:
                return fh.read(limit) if limit else fh.read()

    def write(self, p, data):
        with self.lock:
            with self.sftp.open(p, "wb") as fh:
                fh.write(data)

    def close(self):
        try:
            if self._sftp:
                self._sftp.close()
        except Exception:  # noqa: BLE001
            pass


# ======================================================================================
# transfers (own thread + own SFTP channel so browsing stays responsive)
# ======================================================================================
def unique_name(name, taken):
    """frag1.out → frag1_2.out (or _3 …) – no spaces, so the copy is easy to use on the cluster."""
    stem, ext = name, ""
    for e in (".molden.input", ".tar.gz"):
        if name.lower().endswith(e):
            stem, ext = name[:-len(e)], name[-len(e):]
            break
    else:
        if "." in name[1:]:
            stem, ext = name.rsplit(".", 1)
            ext = "." + ext
    k = 2
    while f"{stem}_{k}{ext}" in taken:
        k += 1
    return f"{stem}_{k}{ext}"


class ConflictDialog(QMessageBox):
    """'frag1.out already exists there' → Overwrite / Keep both / Skip / Cancel (+ 'for the other n files')."""

    @staticmethod
    def ask(parent, name, folder, n_more):
        d = QMessageBox(parent)
        d.setIcon(QMessageBox.Question)
        d.setWindowTitle("File already exists")
        d.setText(f"<b>{name}</b> already exists in<br>{folder}")
        d.setInformativeText(f"Overwrite it, or keep both (the new one is saved as "
                             f"<b>{unique_name(name, {name})}</b>)?")
        b_over = d.addButton("Overwrite", QMessageBox.AcceptRole)
        b_both = d.addButton("Keep both", QMessageBox.AcceptRole)
        b_skip = d.addButton("Skip", QMessageBox.RejectRole)
        d.addButton(QMessageBox.Cancel)
        d.setDefaultButton(b_both)
        cb = None
        if n_more > 0:
            from PySide6.QtWidgets import QCheckBox
            cb = QCheckBox(f"Do the same for the other {n_more} file(s) with existing names")
            d.setCheckBox(cb)
        d.exec()
        c = d.clickedButton()
        act = {b_over: "over", b_both: "both", b_skip: "skip"}.get(c)
        if act is None:
            return None
        return (act, bool(cb and cb.isChecked()))


class Transfers(QObject):
    progress = Signal(str, int, int)          # label, done bytes, total bytes
    finished_one = Signal(str, str, str)      # direction, destination, error
    idle = Signal()

    def __init__(self, backend):
        super().__init__()
        self.b = backend
        self.q = []
        self.cv = threading.Condition()
        self.cancel = False
        self.busy = False
        threading.Thread(target=self._loop, daemon=True).start()

    def add(self, direction, src, dst_dir, name=None):
        """name: save under another name at the destination (Keep both)."""
        with self.cv:
            self.q.append((direction, src, dst_dir, name))
            self.cv.notify()

    def stop(self):
        with self.cv:
            self.q.clear()
            self.cancel = True

    def _loop(self):
        sftp = None
        while True:
            with self.cv:
                while not self.q:
                    if self.busy:
                        self.busy = False
                        self.idle.emit()
                    self.cv.wait()
                direction, src, dst_dir, new_name = self.q.pop(0)
                self.busy, self.cancel = True, False
            try:
                if sftp is None:
                    sftp = self.b.paramiko.SFTPClient.from_transport(self.b.transport)
                dst = self._one(sftp, direction, src, dst_dir, new_name)
                self.finished_one.emit(direction, dst, "")
            except Exception as ex:  # noqa: BLE001
                if sftp is not None and not self.b.alive():
                    sftp = None
                self.finished_one.emit(direction, src, "cancelled" if self.cancel else str(ex) or type(ex).__name__)

    def _one(self, sftp, direction, src, dst_dir, new_name=None):
        if direction == "up":
            name = new_name or os.path.basename(src.rstrip("\\/"))
            dst = posixpath.join(dst_dir, name)
            if os.path.isdir(src):
                self._mkdir(sftp, dst)
                for n in sorted(os.listdir(src)):
                    self._check()
                    self._one(sftp, "up", os.path.join(src, n), dst)
            else:
                size = os.path.getsize(src)
                sftp.put(src, dst, callback=lambda a, b, n=name: self._cb(n, a, b or size))
            return dst
        name = new_name or posixpath.basename(src.rstrip("/"))
        dst = os.path.join(dst_dir, name)
        st_ = sftp.stat(src)
        if stat.S_ISDIR(st_.st_mode):
            os.makedirs(dst, exist_ok=True)
            for a in sftp.listdir_attr(src):
                self._check()
                self._one(sftp, "down", posixpath.join(src, a.filename), dst)
        else:
            tmp = dst + ".part"
            sftp.get(src, tmp, callback=lambda a, b, n=name: self._cb(n, a, b))
            os.replace(tmp, dst)
        return dst

    def _mkdir(self, sftp, p):
        try:
            sftp.stat(p)
        except IOError:
            sftp.mkdir(p)

    def _check(self):
        if self.cancel:
            raise RuntimeError("cancelled")

    def _cb(self, name, done, total):
        self._check()
        self.progress.emit(name, int(done), int(total))


# ======================================================================================
# one pane of the file browser
# ======================================================================================
class LazyDownloadMime(QMimeData):
    """Cluster files being dragged: inside the window only names travel; Explorer / Finder asks for the files
    (text/uri-list) at the drop – only then they are downloaded (once)."""

    def __init__(self, browser, entries):
        super().__init__()
        self.browser, self.entries, self._urls = browser, list(entries), None

    def formats(self):
        f = list(super().formats())
        return f + ["text/uri-list"] if "text/uri-list" not in f else f

    def hasFormat(self, fmt):
        return fmt == "text/uri-list" or super().hasFormat(fmt)

    def retrieveData(self, fmt, typ):
        if fmt != "text/uri-list":
            return super().retrieveData(fmt, typ)
        if self._urls is None:
            QApplication.setOverrideCursor(Qt.WaitCursor)
            try:
                paths = self.browser.download_for_drag(self.entries, quiet=True)
            finally:
                QApplication.restoreOverrideCursor()
            self._urls = [QUrl.fromLocalFile(p) for p in paths]
        return list(self._urls)                    # QMimeData.urls() and the Windows / macOS drop both read this


class FileTree(QTreeWidget):
    dropped = Signal(object)            # dict(kind, ...)

    def __init__(self, pane):
        super().__init__()
        self.pane = pane
        self.setHeaderLabels(["Name", "Size", "Modified"])
        self.setRootIsDecorated(False)
        self.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.setDragEnabled(True)
        self.setAcceptDrops(True)
        self.setDropIndicatorShown(False)   # drops go into the open folder, not onto a row
        self.setDragDropMode(QAbstractItemView.DragDrop)
        self.setSortingEnabled(False)
        self.header().setSectionResizeMode(0, QHeaderView.Stretch)
        self.header().setSectionResizeMode(1, QHeaderView.ResizeToContents)
        self.header().setSectionResizeMode(2, QHeaderView.ResizeToContents)
        self.setUniformRowHeights(True)
        hd = self.header()
        hd.setSectionsClickable(True)
        hd.setSortIndicatorShown(True)
        hd.setSortIndicator(0, Qt.AscendingOrder)
        hd.sectionClicked.connect(self._sort_clicked)

    def _sort_clicked(self, col):
        """Name / Size / Modified: click to sort, click again to invert (folders stay on top)."""
        p = self.pane
        p.sort_desc = (not p.sort_desc) if p.sort_col == col else (col != 0)
        p.sort_col = col
        self.header().setSortIndicator(col, Qt.DescendingOrder if p.sort_desc else Qt.AscendingOrder)
        p._fill(p._entries)

    def startDrag(self, actions):
        """Cluster files dragged out of the window (to Explorer / Finder) are downloaded first."""
        items = [it for it in self.selectedItems() if it.data(0, Qt.UserRole) and it.text(0) != ".."]
        if not items:
            return
        from PySide6.QtGui import QDrag
        md = self.mimeData(items)
        if self.pane.fs.remote:
            # no download before the drag (a progress window in the middle of a drag broke multi-file drags);
            # the files are fetched only if they are dropped outside the window (Explorer / Finder)
            lazy = LazyDownloadMime(self.pane.browser, [it.data(0, Qt.UserRole) for it in items])
            lazy.setData(MIME, md.data(MIME))
            md = lazy
        drag = QDrag(self)
        drag.setMimeData(md)
        drag.exec(Qt.CopyAction)

    def mimeData(self, items):
        md = QMimeData()
        names = [it.data(0, Qt.UserRole)[0] for it in items if it.data(0, Qt.UserRole) and it.text(0) != ".."]
        md.setData(MIME, json.dumps({"remote": self.pane.fs.remote, "dir": self.pane.cwd, "names": names,
                                     "pane": id(self.pane)}).encode())
        if not self.pane.fs.remote:
            md.setUrls([QUrl.fromLocalFile(os.path.join(self.pane.cwd, n)) for n in names])
        return md

    def mimeTypes(self):
        return [MIME, "text/uri-list"]

    def supportedDropActions(self):
        return Qt.CopyAction

    def _same_pane(self, md):
        try:
            return md.hasFormat(MIME) and json.loads(bytes(md.data(MIME)).decode())["pane"] == id(self.pane)
        except (ValueError, KeyError):
            return False

    def dragEnterEvent(self, e):
        md = e.mimeData()
        if (md.hasFormat(MIME) or md.hasUrls()) and not self._same_pane(md):
            e.setDropAction(Qt.CopyAction)
            e.accept()
        else:
            e.ignore()

    def dragMoveEvent(self, e):
        self.dragEnterEvent(e)

    def dropEvent(self, e):
        # always into the folder that is open in this pane – never into a folder row under the mouse
        md = e.mimeData()
        sub = None
        if md.hasFormat(MIME):
            d = json.loads(bytes(md.data(MIME)).decode())
            if d["pane"] == id(self.pane):
                return e.ignore()
            self.dropped.emit(dict(d, kind="pane", sub=sub))
        elif md.hasUrls():
            self.dropped.emit({"kind": "urls", "paths": [u.toLocalFile() for u in md.urls() if u.isLocalFile()],
                               "sub": sub})
        e.setDropAction(Qt.CopyAction)
        e.accept()


class Pane(QWidget):
    def __init__(self, browser, fs, title):
        super().__init__()
        self.browser, self.fs = browser, fs
        self.cwd = ""
        v = QVBoxLayout(self)
        v.setContentsMargins(0, 0, 0, 0)
        top = QHBoxLayout()
        lab = QLabel(f"<b>{title}</b>")
        top.addWidget(lab)
        st = self.style()
        for icon, tip, fn in ((QStyle.SP_FileDialogToParent, "Up one folder", self.up),
                              (QStyle.SP_DirHomeIcon, "Home folder", self.home),
                              (QStyle.SP_BrowserReload, "Refresh (F5)", self.refresh),
                              (QStyle.SP_FileDialogNewFolder, "New folder", self.new_folder)):
            b = QToolButton()
            b.setIcon(st.standardIcon(icon))
            b.setToolTip(tip)
            b.clicked.connect(fn)
            top.addWidget(b)
        self.path = QLineEdit()
        self.path.returnPressed.connect(lambda: self.go(self.path.text()))
        top.addWidget(self.path, 1)
        v.addLayout(top)
        self.filter = QLineEdit()
        self.filter.setPlaceholderText("filter, e.g. *.log  or  name")
        self.filter.setClearButtonEnabled(True)
        self.filter.textChanged.connect(lambda _: self._fill(self._entries))
        v.addWidget(self.filter)
        self.tree = FileTree(self)
        self.tree.itemDoubleClicked.connect(self._double)
        self.tree.setContextMenuPolicy(Qt.CustomContextMenu)
        self.tree.customContextMenuRequested.connect(self._menu)
        self.tree.dropped.connect(lambda d: self.browser.dropped(self, d))
        v.addWidget(self.tree, 1)
        self._entries = []
        self.sort_col, self.sort_desc = 0, False
        self.dir_icon = st.standardIcon(QStyle.SP_DirIcon)
        self.file_icon = st.standardIcon(QStyle.SP_FileIcon)

    # navigation (remote calls go through the browser's worker)
    def go(self, path):
        def work():
            p = self.fs.norm(path)
            return p, self.fs.listdir(p)

        def ok(r):
            self.cwd, ents = r
            self.path.setText(self.cwd)
            self._fill(ents)

        self.browser.run(work, ok, f"Listing {path}")

    def refresh(self):
        if self.cwd:
            self.go(self.cwd)

    def up(self):
        if self.cwd:
            self.go(self.fs.parent(self.cwd))

    def home(self):
        self.go("~" if self.fs.remote else self.fs.home())

    def _fill(self, ents):
        self._entries = ents
        flt = self.filter.text().strip()
        import fnmatch
        self.tree.clear()
        up = QTreeWidgetItem(["..", "", ""])
        up.setIcon(0, self.dir_icon)
        up.setData(0, Qt.UserRole, ("..", True))
        self.tree.addTopLevelItem(up)
        col, desc = self.sort_col, self.sort_desc
        keyf = [lambda e: e[0].lower(), lambda e: (e[3], e[0].lower()), lambda e: (e[2], e[0].lower())][col]
        rows = sorted(ents, key=keyf, reverse=desc)
        rows = [e for e in rows if e[1]] + [e for e in rows if not e[1]]          # folders first
        for name, isdir, mt, size in rows:
            if flt and not isdir and not (fnmatch.fnmatch(name.lower(), flt.lower()) if any(c in flt for c in "*?[")
                                          else flt.lower() in name.lower()):
                continue
            it = QTreeWidgetItem([name, "" if isdir else human(size), when(mt)])
            it.setIcon(0, self.dir_icon if isdir else self.file_icon)
            it.setData(0, Qt.UserRole, (name, isdir))
            it.setTextAlignment(1, Qt.AlignRight | Qt.AlignVCenter)
            self.tree.addTopLevelItem(it)

    def selected(self):
        return [it.data(0, Qt.UserRole) for it in self.tree.selectedItems()
                if it.data(0, Qt.UserRole) and it.text(0) != ".."]

    def full(self, name):
        return self.fs.join(self.cwd, name)

    def _double(self, it, _col):
        name, isdir = it.data(0, Qt.UserRole)
        if name == "..":
            return self.up()
        if isdir:
            return self.go(self.full(name))
        self.browser.open_file(self, name)

    def new_folder(self):
        name, ok = QInputDialog.getText(self, "New folder", "Name:")
        if ok and name.strip():
            p = self.full(name.strip())
            self.browser.run(lambda: self.fs.mkdir(p), lambda _: self.refresh(), "Creating folder")

    def rename(self):
        sel = self.selected()
        if len(sel) != 1:
            return
        name, ok = QInputDialog.getText(self, "Rename", "New name:", text=sel[0][0])
        if ok and name.strip() and name != sel[0][0]:
            a, b = self.full(sel[0][0]), self.full(name.strip())
            self.browser.run(lambda: self.fs.rename(a, b), lambda _: self.refresh(), "Renaming")

    def delete(self):
        sel = self.selected()
        if not sel:
            return
        what = sel[0][0] if len(sel) == 1 else f"{len(sel)} items"
        dirs = any(d for _, d in sel)
        if QMessageBox.question(self, "Delete", f"Delete {what}{' (folders with everything inside)' if dirs else ''}"
                                f" {'on the cluster' if self.fs.remote else 'on this PC'}?\nThis cannot be undone.") \
                != QMessageBox.Yes:
            return
        paths = [self.full(n) for n, _ in sel]

        def work():
            for p in paths:
                self.fs.remove(p)

        self.browser.run(work, lambda _: self.refresh(), "Deleting")

    def _menu(self, pos):
        sel = self.selected()
        m = QMenu(self)
        other = "upload to the cluster" if not self.fs.remote else "download to this PC"
        if sel:
            files = [n for n, d in sel if not d]
            if len(sel) == 1 and not sel[0][1]:
                n = sel[0][0]
                if n.lower().endswith(OPENABLE):
                    m.addAction("Open in Mol3D Bridge", lambda: self.browser.open_file(self, n))
                m.addAction("Edit as text", lambda: self.browser.edit_file(self, n))
                if self.fs.remote and n.lower().endswith((".gjf", ".com", ".inp")):
                    m.addAction("Submit this input as a job…", lambda: self.browser.submit_remote(self, n))
                if not self.fs.remote:
                    m.addAction("Open with the default program",
                                lambda: QDesktopServices.openUrl(QUrl.fromLocalFile(self.full(n))))
                    if n.lower().endswith((".gjf", ".com", ".inp")):
                        m.addAction("Submit this input as a job…", lambda: self.browser.submit_local(self.full(n)))
            m.addAction(other.capitalize(), lambda: self.browser.transfer(self, [n for n, _ in sel]))
            m.addSeparator()
            m.addAction("Rename…", self.rename).setEnabled(len(sel) == 1)
            m.addAction("Delete…", self.delete)
            m.addSeparator()
            m.addAction("Copy path", lambda: QApplication.clipboard().setText(
                "\n".join(self.full(n) for n, _ in sel)))
            if files:
                pass
        m.addAction("New folder…", self.new_folder)
        m.addAction("Refresh", self.refresh)
        if self.fs.remote:
            m.addAction("Open a terminal here", lambda: self.browser.session.terminal_in(self.cwd))
        m.exec(self.tree.viewport().mapToGlobal(pos))


class FileBrowser(QWidget):
    """Two panes: this PC ↔ cluster, with drag & drop and a transfer queue."""

    def __init__(self, session):
        super().__init__()
        self.session = session
        self.main = session.main
        self.rfs = RemoteFS(session.backend)
        self.worker = Worker()
        self.worker.asked.connect(session.win._ask)
        self.local = Pane(self, LocalFS(), "This PC")
        self.remote = Pane(self, self.rfs, f"Cluster – {session.backend.label}")
        sp = QSplitter()
        mid = QWidget()
        mv = QVBoxLayout(mid)
        mv.addStretch()
        b_up = QPushButton("→")
        b_up.setToolTip("Upload the selection to the cluster folder")
        b_up.clicked.connect(lambda: self.transfer(self.local, [n for n, _ in self.local.selected()]))
        b_dn = QPushButton("←")
        b_dn.setToolTip("Download the selection to this PC")
        b_dn.clicked.connect(lambda: self.transfer(self.remote, [n for n, _ in self.remote.selected()]))
        for b in (b_up, b_dn):
            b.setFixedWidth(40)
            mv.addWidget(b)
        mv.addStretch()
        sp.addWidget(self.local)
        sp.addWidget(mid)
        sp.addWidget(self.remote)
        sp.setStretchFactor(0, 1)
        sp.setStretchFactor(2, 1)
        lay = QVBoxLayout(self)
        lay.addWidget(sp, 1)
        bar = QHBoxLayout()
        self.prog = QProgressBar()
        self.prog.setTextVisible(True)
        self.prog.setFormat("")
        self.prog_lbl = QLabel("Drag files between the two sides (or from Explorer onto the cluster side). "
                               "Double-click a structure or output to open it.")
        self.prog_lbl.setStyleSheet("color:#666")
        self.b_stop = QPushButton("Stop")
        self.b_stop.setEnabled(False)
        bar.addWidget(self.prog_lbl, 1)
        bar.addWidget(self.prog, 1)
        bar.addWidget(self.b_stop)
        lay.addLayout(bar)
        self.tx = Transfers(session.backend)
        self.tx.progress.connect(self._progress)
        self.tx.finished_one.connect(self._done)
        self.tx.idle.connect(self._idle)
        self.b_stop.clicked.connect(self.tx.stop)
        self.errors = []
        self._pending_open = {}
        self.local.go(self.main.st.value("remote/localdir", os.path.expanduser("~")))
        self.remote.go(session.host.get("start") or "~")
        QShortcut(QKeySequence.Refresh, self, activated=lambda: (self.local.refresh(), self.remote.refresh()))

    def run(self, fn, ok=None, label=""):
        self.worker.call(label, fn, ok, lambda ex: QMessageBox.warning(self, "Files", str(ex)))

    # ------------------------------------------------------------------ transfers
    def transfer(self, pane, names, dst=None):
        if not names:
            return
        if pane is self.local:
            self.queue("up", [self.local.full(n) for n in names], dst or self.remote.cwd)
        else:
            self.queue("down", [self.remote.full(n) for n in names], dst or self.local.cwd)

    # ---- same name at the destination: ask (overwrite / keep both / skip)
    def _existing(self, side, folder):
        try:
            if side == "remote":
                return {e[0] for e in self.rfs.listdir(folder)}
            return set(os.listdir(folder))
        except (IOError, OSError):
            return set()

    def resolve_names(self, srcs, dst_dir, side):
        """[(src, new name or None)] – asks for every name that already exists in dst_dir. None: cancelled."""
        have = self._existing(side, dst_dir)
        names = [p.replace("\\", "/").rstrip("/").rsplit("/", 1)[-1] for p in srcs]
        clash = [n for n in names if n in have]
        out, rule, left = [], None, len(clash)
        taken = set(have) | set(names)
        for p, n in zip(srcs, names):
            if n not in have:
                out.append((p, None))
                continue
            left -= 1
            act = rule or ConflictDialog.ask(self, n, dst_dir, left)
            if act is None:
                return None
            if isinstance(act, tuple):                 # (action, apply to the rest)
                act, rest = act
                if rest:
                    rule = act
            if act == "skip":
                continue
            if act == "both":
                new = unique_name(n, taken)
                taken.add(new)
                out.append((p, new))
            else:
                out.append((p, None))
        return out

    def queue(self, direction, srcs, dst_dir):
        plan = self.resolve_names(srcs, dst_dir, "remote" if direction == "up" else "local")
        if not plan:
            self.prog_lbl.setText("Nothing transferred." if plan is not None else "Cancelled.")
            return
        self._n_total = getattr(self, "_n_total", 0) + len(plan)
        self._n_done = getattr(self, "_n_done", 0)
        self.prog_lbl.setText(f"{self._n_done} / {self._n_total} done…")
        self.b_stop.setEnabled(True)
        for src, new in plan:
            self.tx.add(direction, src, dst_dir, new)

    def dropped(self, pane, d):
        if d["kind"] == "urls":
            if pane is self.remote:
                dst = self.remote.full(d["sub"]) if d["sub"] else self.remote.cwd
                self.queue("up", list(d["paths"]), dst)
            else:
                folder = self.local.full(d["sub"]) if d["sub"] else self.local.cwd
                srcs = [p for p in d["paths"]
                        if os.path.abspath(p) != os.path.abspath(os.path.join(folder, os.path.basename(p)))]
                for p, new in self.resolve_names(srcs, folder, "local") or []:
                    tgt = os.path.join(folder, new or os.path.basename(p))
                    if os.path.isdir(p):
                        shutil.copytree(p, tgt, dirs_exist_ok=True)
                    else:
                        shutil.copy2(p, tgt)
                self.local.refresh()
            return
        src_pane = self.remote if d["remote"] else self.local
        if src_pane is pane:                      # moved into a sub folder of the same side
            dst = pane.full(d["sub"])
            fs = pane.fs
            folder = d["dir"]
            plan = self.resolve_names([fs.join(folder, n) for n in d["names"]], dst,
                                      "remote" if pane is self.remote else "local")
            if not plan:
                return

            existing = self._existing("remote" if pane is self.remote else "local", dst)

            def move():
                for p, new in plan:
                    n = new or p.replace("\\", "/").rstrip("/").rsplit("/", 1)[-1]
                    tgt = fs.join(dst, n)
                    if new is None and n in existing:      # Overwrite
                        fs.remove(tgt)
                    fs.rename(p, tgt)
            self.run(move, lambda _: pane.refresh(), "Moving")
            return
        dst = pane.full(d["sub"]) if d["sub"] else pane.cwd
        direction = "down" if d["remote"] else "up"
        self.queue(direction, [src_pane.fs.join(d["dir"], n) for n in d["names"]], dst)

    def _progress(self, name, done, total):
        self.prog.setMaximum(max(1, total // 1024))
        self.prog.setValue(done // 1024)
        self.prog.setFormat(f"{name}  {human(done)} / {human(total)}")

    def _done(self, direction, dst, err):
        self._n_done = getattr(self, "_n_done", 0) + 1
        if getattr(self, "_n_total", 0):
            self.prog_lbl.setText(f"{self._n_done} / {self._n_total} done…")
        if err:
            self.errors.append(f"{os.path.basename(dst)}: {err}")
        cb = self._pending_open.pop(dst, None)
        if cb and not err:
            cb(dst)

    def _idle(self):
        n = getattr(self, "_n_done", 0)
        self._n_total = self._n_done = 0
        self.b_stop.setEnabled(False)
        self.prog.setValue(self.prog.maximum())
        self.prog.setFormat("done")
        self.local.refresh()
        self.remote.refresh()
        if self.errors:
            self.prog_lbl.setText(f"<span style='color:{ERR_C}'>{len(self.errors)} problem(s)</span>")
            QMessageBox.warning(self, "Transfer", "\n".join(self.errors[:20]))
            self.errors = []
        else:
            self.prog_lbl.setText(f"Transfers finished ({n} item(s)).")

    DRAG_LIMIT = 500e6

    def download_for_drag(self, entries, quiet=False):
        """Download cluster files/folders to a temporary folder (with a progress window) so that they
        can be dropped into Explorer. Returns the local paths, or [] (too big / cancelled)."""
        from PySide6.QtWidgets import QProgressDialog
        rfs, folder = self.rfs, self.remote.cwd
        files, total = [], 0

        def walk(rel):
            nonlocal total
            for n, isdir, _, size in rfs.listdir(posixpath.join(folder, rel)):
                r = posixpath.join(rel, n)
                if isdir:
                    walk(r)
                else:
                    files.append((r, size))
                    total += size
        try:
            for name, isdir in entries:
                if isdir:
                    walk(name)
                else:
                    sz = next((e[3] for e in self.remote._entries if e[0] == name), 0)
                    files.append((name, sz))
                    total += sz
        except IOError as ex:
            self.prog_lbl.setText(f"<span style='color:{ERR_C}'>{ex}</span>")
            return []
        if total > self.DRAG_LIMIT:
            self.prog_lbl.setText(f"<span style='color:{WARN_C}'>{human(total)} is a lot to drag out – drop it on "
                                  "the left side (or use ←), that runs in the background.</span>")
            return []
        dest = os.path.join(user_data_dir(), "remote", "drag", time.strftime("%Y%m%d-%H%M%S"))
        os.makedirs(dest, exist_ok=True)
        if quiet:                                  # asked for by Explorer during the drop: no window
            class _NoDialog:
                def setValue(self, v): pass
                def wasCanceled(self): return False
                def close(self): pass
            dlg = _NoDialog()
        else:
            dlg = QProgressDialog("Downloading for the drop…", "Cancel", 0, max(1, int(total // 1024)), self)
            dlg.setWindowModality(Qt.WindowModal)
            dlg.setMinimumDuration(400)
        done = [0]
        try:
            for rel, size in files:
                out = os.path.join(dest, *rel.split("/"))
                os.makedirs(os.path.dirname(out), exist_ok=True)
                base = done[0]

                def cb(a, b, base=base):
                    dlg.setValue(int((base + a) // 1024))
                    if not quiet:
                        QApplication.processEvents()
                    if dlg.wasCanceled():
                        raise RuntimeError("cancelled")
                with rfs.lock:
                    rfs.sftp.get(posixpath.join(folder, rel), out, callback=cb)
                done[0] += size
        except Exception as ex:  # noqa: BLE001
            dlg.close()
            self.prog_lbl.setText(f"<span style='color:{ERR_C}'>drag cancelled: {ex}</span>")
            return []
        dlg.close()
        return [os.path.join(dest, name) for name, _ in entries]

    # ------------------------------------------------------------------ open / edit
    def cache_dir(self):
        b = self.session.backend
        d = os.path.join(user_data_dir(), "remote", f"{b.user}@{b.host}")
        os.makedirs(d, exist_ok=True)
        return d

    def open_file(self, pane, name):
        if not pane.fs.remote:
            p = pane.full(name)
            if name.lower().endswith(OPENABLE):
                return self.main.load_path(p) or self._front()
            if name.lower().endswith(TEXT_EXT):
                return self.edit_file(pane, name)
            return QDesktopServices.openUrl(QUrl.fromLocalFile(p))
        if not name.lower().endswith(OPENABLE):
            return self.edit_file(pane, name)
        self.fetch_and_open(pane.full(name))

    def fetch_and_open(self, rpath, siblings=True):
        """Download a cluster file (and its .fchk / .molden next to it) to the cache, open it in the main window."""
        d = os.path.join(self.cache_dir(), hashpath(posixpath.dirname(rpath)))
        os.makedirs(d, exist_ok=True)
        stem = posixpath.basename(rpath).split(".")[0]
        want = [rpath]
        if siblings and rpath.lower().endswith((".log", ".out")):
            folder = posixpath.dirname(rpath)

            def find():
                names = {n: (isdir, size) for n, isdir, _, size in self.rfs.listdir(folder)}
                return [posixpath.join(folder, n) for n in names
                        if n.startswith(stem + ".") and n.lower().endswith((".fchk", ".molden.input", ".molden"))
                        and names[n][1] < 800e6]
            self.run(find, lambda extra: self._fetch(want + extra, d, rpath), "Looking for orbitals")
        else:
            self._fetch(want, d, rpath)

    def _fetch(self, paths, d, main_path):
        dst = os.path.join(d, posixpath.basename(main_path))
        self._pending_open[dst] = self._open_local
        self.prog_lbl.setText(f"Downloading {posixpath.basename(main_path)}…")
        self.b_stop.setEnabled(True)
        for p in reversed(paths):                 # siblings first, the file to open last
            self.tx.add("down", p, d)

    def _open_local(self, p):
        self.main.load_path(p)
        self._front()

    def _front(self):
        self.main.show()
        self.main.raise_()
        self.main.activateWindow()

    def edit_file(self, pane, name):
        p = pane.full(name)
        if pane.fs.remote:
            def ok(data):
                if len(data) > 4_000_000:
                    return QMessageBox.information(self, "Edit", "The file is larger than 4 MB – download it instead.")
                TextEditor(self, p, data, lambda b: self.run(lambda: self.rfs.write(p, b), lambda _: pane.refresh(),
                                                             "Saving")).show()
            self.run(lambda: self.rfs.read(p, 4_000_001), ok, "Reading")
        else:
            with open(p, "rb") as fh:
                data = fh.read(4_000_001)

            def save(b):
                with open(p, "wb") as fh:
                    fh.write(b)
                pane.refresh()
            TextEditor(self, p, data, save).show()

    def submit_remote(self, pane, name):
        p = pane.full(name)
        self.run(lambda: self.rfs.read(p, 2_000_000),
                 lambda data: self.session.jobs.load_input(data.decode("utf-8", "replace"), name, pane.cwd,
                                                           in_place=True))

    def submit_local(self, path):
        with open(path, encoding="utf-8", errors="replace") as fh:
            self.session.jobs.load_input(fh.read(), os.path.basename(path), None, local_dir=os.path.dirname(path))

    def close(self):
        self.tx.stop()
        self.rfs.close()
        self.main.st.setValue("remote/localdir", self.local.cwd)


def hashpath(p):
    import hashlib
    return hashlib.sha1(p.encode()).hexdigest()[:10]


class TextEditor(QDialog):
    def __init__(self, parent, path, data, save):
        super().__init__(parent)
        self.setWindowTitle(path)
        self.save_fn = save
        self.resize(900, 700)
        v = QVBoxLayout(self)
        self.ed = QPlainTextEdit()
        self.ed.setFont(mono(10))
        self.ed.setLineWrapMode(QPlainTextEdit.NoWrap)
        self.ed.setPlainText(data.decode("utf-8", "replace"))
        v.addWidget(self.ed, 1)
        bb = QDialogButtonBox(QDialogButtonBox.Save | QDialogButtonBox.Close)
        bb.accepted.connect(self._save)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        QShortcut(QKeySequence.Save, self, activated=self._save)

    def _save(self):
        t = self.ed.toPlainText()
        self.save_fn(t.encode("utf-8"))
        self.ed.document().setModified(False)
        self.setWindowTitle(self.windowTitle().rstrip(" (saved)") + " (saved)")


# ======================================================================================
# Gaussian / ORCA jobs
# ======================================================================================
class JobsPanel(QWidget):
    KEYS = ("cores", "memory", "time", "partition", "account", "modules", "workdir", "scratch", "command")

    def __init__(self, session):
        super().__init__()
        self.session = session
        self.main, self.st = session.main, session.main.st
        self.calcs = J.Calcs(session.backend)
        self.jobs = []
        self.prog = {}
        self.extra_files = []          # (name, bytes) uploaded with the input
        self.in_place = None           # remote folder of an input that is already on the cluster
        self.batch = []                # several inputs from "Several structures…"
        sp = QSplitter()
        sp.addWidget(self._form())
        sp.addWidget(self._table())
        sp.setStretchFactor(1, 1)
        sp.setSizes([480, 900])
        lay = QVBoxLayout(self)
        lay.addWidget(sp)
        self.timer = QTimer(self)
        self.timer.timeout.connect(self._tick)
        self.timer.start(20000)
        self._load_settings("Gaussian")
        QTimer.singleShot(200, self.refresh)

    # ------------------------------------------------------------------ the form
    def _form(self):
        w = QWidget()
        v = QVBoxLayout(w)
        v.setContentsMargins(0, 0, 0, 0)
        top = QHBoxLayout()
        self.program = QComboBox()
        self.program.addItems(J.PROGRAMS)
        self.program.currentTextChanged.connect(self._program_changed)
        b_mol = QPushButton("From the structure on screen")
        b_mol.setToolTip("Write an input for the molecule shown in the main window (route/keywords as last used)")
        b_mol.clicked.connect(self.from_structure)
        b_file = QPushButton("Open input…")
        b_file.clicked.connect(self.open_input)
        top.addWidget(QLabel("Program"))
        top.addWidget(self.program)
        top.addWidget(b_mol)
        top.addWidget(b_file)
        v.addLayout(top)
        self.input = QPlainTextEdit()
        self.input.setFont(mono(9))
        self.input.setLineWrapMode(QPlainTextEdit.NoWrap)
        self.input.setPlaceholderText("The Gaussian (.gjf) or ORCA (.inp) input. %NProcShared / %Mem or %pal / "
                                      "%maxcore are set from the cores and memory below when you submit.")
        v.addWidget(self.input, 1)
        self.files_lbl = QLabel("")
        self.files_lbl.setStyleSheet("color:#666")
        v.addWidget(self.files_lbl)
        f = QFormLayout()
        self.name = QLineEdit()
        self.name.setPlaceholderText("job name = file name, e.g. TS1_b3lyp")
        self.ed = {}
        for k, lab, tip in (("workdir", "Cluster folder", "The input goes here; at the end the job moves NAME.* "
                                                         "into NAME/ (like rungjf / runorca600)"),
                            ("cores", "Cores", "ntasks-per-node; also %NProcShared / %pal nprocs"),
                            ("memory", "Memory", "SLURM --mem, e.g. 150gb; Gaussian gets 90 %, ORCA %maxcore 75 % per core"),
                            ("time", "Time limit", "days-hours:minutes:seconds"),
                            ("partition", "Partition", "empty = default"),
                            ("account", "Account", "empty unless your group uses one"),
                            ("scratch", "Scratch folder", "ORCA runs here; only .out, .molden.input, .json, .inp and the slurm "
                                                          "file go to NAME/, the rest (.gbw, .hess …; Gaussian: .chk) "
                                                          "stays here. Empty = /scratch/${USER}/${SLURM_JOB_ID}"),
                            ("command", "Program command", "Gaussian: g16. ORCA: empty = ${ORCADIR}/bin/orca from "
                                                           "the module, or e.g. $HOME/orca_6_1_0_avx2/orca")):
            e = QLineEdit()
            e.setToolTip(tip)
            self.ed[k] = e
            f.addRow(lab, e)
        self.ed["modules"] = QPlainTextEdit()
        self.ed["modules"].setMaximumHeight(52)
        self.ed["modules"].setToolTip("module load …, one per line")
        f.insertRow(0, "Job name", self.name)
        f.addRow("Modules", self.ed["modules"])
        v.addLayout(f)
        self.overwrite = QCheckBox("Overwrite a job of the same name in that folder")
        v.addWidget(self.overwrite)
        row = QHBoxLayout()
        b_script = QPushButton("Show job script")
        b_script.clicked.connect(self.show_script)
        b_def = QPushButton("Defaults")
        b_def.setToolTip("Your defaults from Settings ▸ Calculation defaults… (first: rungjf.sh / runorca600.sh)")
        b_def.clicked.connect(self._defaults)
        self.b_submit = QPushButton("Submit")
        self.b_submit.setDefault(True)
        self.b_submit.setStyleSheet("font-weight:bold")
        self.b_submit.clicked.connect(self.submit)
        row.addWidget(b_def)
        row.addWidget(b_script)
        row.addStretch()
        row.addWidget(self.b_submit)
        v.addLayout(row)
        return w

    def _settings(self):
        s = {k: (self.ed[k].toPlainText() if k == "modules" else self.ed[k].text()).strip() for k in self.KEYS}
        return s

    def _load_settings(self, prog):
        from .defaults import calc_default
        for k in self.KEYS:
            val = self.st.value(f"calc/{prog}/{k}", None)
            if val is None:
                val = calc_default(self.st, prog, k)
            (self.ed[k].setPlainText if k == "modules" else self.ed[k].setText)(str(val))

    def _save_settings(self, prog):
        for k, v in self._settings().items():
            self.st.setValue(f"calc/{prog}/{k}", v)

    def _defaults(self):
        prog = self.program.currentText()
        for k in self.KEYS:
            self.st.remove(f"calc/{prog}/{k}")
        self._load_settings(prog)

    def _program_changed(self, prog):
        prev = getattr(self, "_prog_cur", "Gaussian")
        if prev != prog:
            self._save_settings(prev)
        self._load_settings(prog)
        self._prog_cur = prog

    def set_program(self, prog):
        if prog and prog != self.program.currentText():
            self.program.setCurrentText(prog)

    def from_structure(self):
        m = self.main
        if m.mol is None:
            return QMessageBox.information(self, "Job", "There is no structure in the main window.")
        from . import core
        meta = getattr(m, "calc_meta", None) or {}
        ch, mu = core.default_charge_mult(m.mol)
        ch, mu = meta.get("charge", ch), meta.get("mult", mu)
        prog = self.program.currentText()
        name = (getattr(m, "name_hint", "") or core.formula_and_mass(m.mol)[0])
        name = "".join(c if c.isalnum() or c in "._+-" else "_" for c in os.path.splitext(name)[0])[:40] or "job"
        if prog == "Gaussian":
            route = self.st.value("g16/route", core.GAUSSIAN_PRESETS[0][1])
            if not route.lstrip().startswith("#"):
                route = "#p " + route
            txt = core.gaussian_input(m.mol, m.view.conf_id, route, ch, mu, 1, "", "", name,
                                      self.st.value("g16/extra", ""))
        else:
            txt = core.orca_input(m.mol, m.view.conf_id, self.st.value("orca/keywords", core.ORCA_PRESETS[0][1]),
                                  ch, mu, 0, 0, self.st.value("orca/extra", ""), name)
        self.load_input(txt, name + J.EXT[prog], None, program=prog)

    def open_input(self):
        p, _ = QFileDialog.getOpenFileName(self, "Gaussian / ORCA input", self.st.value("lastdir", ""),
                                           "Inputs (*.gjf *.com *.inp);;All files (*)")
        if p:
            with open(p, encoding="utf-8", errors="replace") as fh:
                self.load_input(fh.read(), os.path.basename(p), None, local_dir=os.path.dirname(p))

    def load_input(self, text, filename, remote_dir, in_place=False, local_dir=None, program=None):
        """Put an input into the form (from the main window's dialogs, a local file or a cluster file)."""
        prog = program or J.program_of(filename, text) or self.program.currentText()
        if prog == "ORCA" and J.program_of("x.inp", text) == "ORCA 5":
            prog = "ORCA 5"                       # EPR (%eprnmr) runs with ORCA 5
        self.set_program(prog)
        self.batch = []
        self.input.setReadOnly(False)
        self.name.setEnabled(True)
        self.input.setPlainText(text)
        self.name.setText(os.path.splitext(filename)[0])
        self.in_place = remote_dir if in_place else None
        if remote_dir:
            self.ed["workdir"].setText(remote_dir)
        self.extra_files = []
        missing = []
        for f in J.needed_files(text, prog):
            if in_place:
                continue
            p = os.path.join(local_dir, f) if local_dir else ""
            if p and os.path.isfile(p):
                with open(p, "rb") as fh:
                    self.extra_files.append((f, fh.read()))
            else:
                missing.append(f)
        if self.in_place:
            self.overwrite.setChecked(True)
        msg = []
        if self.extra_files:
            msg.append("uploaded with it: " + ", ".join(n for n, _ in self.extra_files))
        if missing:
            msg.append(f"<span style='color:{ERR_C}'>the input needs {', '.join(missing)} – put it in the cluster "
                       "folder (Files tab) before submitting</span>")
        if self.in_place:
            msg.append(f"input already on the cluster ({remote_dir}) – it is updated in place")
        if prog == "ORCA 5":
            msg.append("EPR → ORCA 5.0.4 (module and command as in runorca504.sh)")
        self.files_lbl.setText(" · ".join(msg))
        self.session.tabs.setCurrentWidget(self)
        self.session.win.raise_()

    def load_batch(self, items, program):
        """Many inputs, one job each, all with the settings below (from 'Several structures…')."""
        self.set_program(program)
        self.batch = list(items)
        self.in_place = None
        self.extra_files = []
        self.input.setPlainText(items[0][1])
        self.input.setReadOnly(True)
        self.name.setText(items[0][0].split(".")[0])
        self.name.setEnabled(False)
        names = [n.split(".")[0] for n, _ in items]
        self.files_lbl.setText(f"<b>{len(items)} inputs</b>, one job each ({', '.join(names[:5])}"
                               f"{' …' if len(names) > 5 else ''}) – the first is shown. Submit sends all of them.")
        self.session.tabs.setCurrentWidget(self)
        self.session.win.raise_()

    def show_script(self):
        prog = self.program.currentText()
        name = self.name.text().strip() or "NAME"
        d = QDialog(self)
        d.setWindowTitle(f"Job script – {name}.sh")
        v = QVBoxLayout(d)
        t = QPlainTextEdit(J.job_script(name, self._settings(), prog))
        t.setReadOnly(True)
        t.setFont(mono(9))
        v.addWidget(t)
        try:
            fitted, notes = J.fit_input(self.input.toPlainText(), prog, name, self._settings()["cores"] or "1",
                                        self._settings()["memory"] or "1gb")
            v.addWidget(QLabel("Input as it will be uploaded:"))
            t2 = QPlainTextEdit(fitted)
            t2.setReadOnly(True)
            t2.setFont(mono(9))
            v.addWidget(t2)
        except Exception as ex:  # noqa: BLE001
            v.addWidget(QLabel(f"<span style='color:{ERR_C}'>{ex}</span>"))
        d.resize(820, 760)
        d.exec()

    def submit(self):
        if getattr(self, "batch", None):
            return self.submit_batch()
        prog = self.program.currentText()
        s = self._settings()
        name = self.name.text().strip()
        text = self.input.toPlainText()
        if not text.strip():
            return QMessageBox.information(self, "Job", "Write or load an input first.")
        if prog == "ORCA" and not s["scratch"]:
            pass
        err = J.validate(s, prog)
        if err:
            return QMessageBox.warning(self, "Job", err)
        try:
            J.fit_input(text, prog, name or "x", s["cores"], s["memory"])
        except C.ClusterError as ex:
            return QMessageBox.warning(self, "Job", str(ex))
        self._save_settings(prog)
        workdir = self.in_place or s["workdir"]
        extra, over = list(self.extra_files), self.overwrite.isChecked()
        self.b_submit.setEnabled(False)

        def ok(r):
            self.b_submit.setEnabled(True)
            jobid, notes = r
            self.session.status(f"Submitted {name} as job {jobid}")
            self._select = jobid
            self.refresh()
            QMessageBox.information(self, "Submitted", f"<b>{name}</b> is job <b>{jobid}</b>.<br><br>"
                                    + "<br>".join("• " + n for n in notes))

        def err_(ex):
            self.b_submit.setEnabled(True)
            QMessageBox.warning(self, "Job", str(ex))

        self.session.call("Submitting…", lambda: self.calcs.submit(name, prog, text, s, workdir, extra, over,
                                                                     self.session.status_threadsafe), ok, err_)

    def submit_batch(self):
        prog = self.program.currentText()
        s = self._settings()
        err = J.validate(s, prog)
        if err:
            return QMessageBox.warning(self, "Job", err)
        items, over = list(self.batch), self.overwrite.isChecked()
        if QMessageBox.question(self, "Submit", f"Submit {len(items)} {prog} jobs to {s['workdir']} with "
                                f"{s['cores']} cores, {s['memory']}, max {s['time']} each?") != QMessageBox.Yes:
            return
        self._save_settings(prog)
        self.b_submit.setEnabled(False)

        def go():
            done, bad = [], []
            for fname, text in items:
                nm = fname.split(".")[0]
                try:
                    self.session.status_threadsafe(f"Submitting {nm} ({len(done) + len(bad) + 1}/{len(items)})")
                    done.append((nm, self.calcs.submit(nm, prog, text, s, s["workdir"], (), over)[0]))
                except Exception as ex:  # noqa: BLE001
                    bad.append(f"{nm}: {ex}")
            return done, bad

        def ok(r):
            done, bad = r
            self.b_submit.setEnabled(True)
            self.batch = []
            self.input.setReadOnly(False)
            self.name.setEnabled(True)
            self.files_lbl.setText("")
            self.refresh()
            QMessageBox.information(self, "Submitted", f"{len(done)} jobs submitted: " +
                                    ", ".join(f"{n} ({j})" for n, j in done) +
                                    ("<br><br>Not submitted:<br>" + "<br>".join(bad) if bad else ""))

        def err_(ex):
            self.b_submit.setEnabled(True)
            QMessageBox.warning(self, "Job", str(ex))

        self.session.call("Submitting…", go, ok, err_)

    # ------------------------------------------------------------------ the job table
    def _table(self):
        w = QWidget()
        v = QVBoxLayout(w)
        v.setContentsMargins(0, 0, 0, 0)
        self.tbl = QTableWidget(0, 8)
        self.tbl.setHorizontalHeaderLabels(["Job", "Name", "Program", "State", "Time", "Progress", "Energy / Eh",
                                            "Folder"])
        self.tbl.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.tbl.setSelectionMode(QAbstractItemView.SingleSelection)
        self.tbl.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.tbl.verticalHeader().setVisible(False)
        hh = self.tbl.horizontalHeader()
        for i in range(8):
            hh.setSectionResizeMode(i, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(5, QHeaderView.Stretch)
        self.tbl.itemSelectionChanged.connect(self._selected)
        self.tbl.itemDoubleClicked.connect(lambda *_: self.open_result())
        v.addWidget(self.tbl, 2)
        row = QHBoxLayout()
        self.b = {}
        for key, lab, fn in (("refresh", "Refresh", self.refresh), ("open", "Open result in Mol3D", self.open_result),
                             ("log", "Show output", self.show_log), ("files", "Show folder", self.show_folder),
                             ("term", "Terminal there", self.terminal_there), ("cancel", "Cancel job", self.cancel),
                             ("forget", "Remove from list", self.forget)):
            b = QPushButton(lab)
            b.clicked.connect(fn)
            row.addWidget(b)
            self.b[key] = b
        row.addStretch()
        v.addLayout(row)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setFont(mono(9))
        self.log.setLineWrapMode(QPlainTextEdit.NoWrap)
        self.log.setPlaceholderText("Output of the selected job (last 200 kB)")
        v.addWidget(self.log, 1)
        self._select = None
        self._selected()
        return w

    def refresh(self, quiet=False):
        def go():
            jobs = self.calcs.jobs()
            self.calcs.refresh(jobs)
            prog = {}
            for j in jobs[:30]:
                st = self.calcs.job_state(j)["state"]
                if st in C.ACTIVE and st != "PENDING" or (j["id"] not in self.prog and st not in ("PENDING", "?")) \
                        or (self.prog.get(j["id"], {}).get("finished") is False and st not in ("PENDING",)):
                    try:
                        prog[j["id"]] = self.calcs.progress(j)
                    except Exception:  # noqa: BLE001
                        pass
            return jobs, prog

        def ok(r):
            self.jobs, prog = r
            self.prog.update(prog)
            self._fill()

        self.session.call("" if quiet else "Refreshing jobs…", go, ok, None if not quiet else (lambda ex: None))

    def _tick(self):
        if self.session.backend.alive() and not self.session.w.pending and \
                any(self.calcs.job_state(j)["state"] in C.ACTIVE for j in self.jobs):
            self.refresh(quiet=True)

    def _fill(self):
        cur = self._cur()
        keep = self._select or (cur["id"] if cur else None)
        self._select = None
        self.tbl.setRowCount(len(self.jobs))
        sel_row = -1
        for r, j in enumerate(self.jobs):
            st = self.calcs.job_state(j)
            p = self.prog.get(j["id"], {})
            state = st["state"]
            shown = state
            if state in ("COMPLETED", "ENDED") and p:
                shown = "FAILED" if p.get("error") else "DONE" if p.get("finished") else state
            stage = p.get("stage", "")
            if st.get("reason"):
                stage = f"waiting: {st['reason']}"
            if p.get("error") and p.get("message"):
                stage += f" – {p['message'][:90]}"
            vals = [j["id"], j["name"], j["program"], shown, st.get("elapsed", ""), stage, p.get("energy", ""),
                    j["dir"]]
            for c, val in enumerate(vals):
                it = QTableWidgetItem(str(val))
                if c == 3:
                    col = {"DONE": OK_C}.get(shown, STATE_C.get(shown))
                    if col:
                        it.setForeground(QColor(col))
                    it.setFont(QFont(it.font().family(), -1, QFont.Bold))
                if c == 5 and (p.get("error") or p.get("imag")):
                    it.setForeground(QColor(ERR_C if p.get("error") else WARN_C))
                it.setToolTip(str(val) if c in (5, 7) else j.get("route", ""))
                self.tbl.setItem(r, c, it)
            if j["id"] == keep:
                sel_row = r
        if sel_row >= 0:
            self.tbl.selectRow(sel_row)
        j = self._cur()
        if j is not None:
            sig = (self.calcs.job_state(j)["state"], self.prog.get(j["id"], {}).get("stage"))
            if sig != getattr(self, "_log_sig", None) or sig[0] in C.ACTIVE:
                self._log_for = None              # reload the output of the selected job
            self._log_sig = sig
        self._selected()

    def _cur(self):
        r = self.tbl.currentRow()
        return self.jobs[r] if 0 <= r < len(self.jobs) and self.tbl.selectedItems() else None

    def _selected(self):
        j = self._cur()
        for k, b in self.b.items():
            b.setEnabled(k == "refresh" or j is not None)
        if j is not None:
            self.b["cancel"].setEnabled(self.calcs.job_state(j)["state"] in C.ACTIVE)
            if getattr(self, "_log_for", None) != j["id"]:
                self.show_log(quiet=True)

    def show_log(self, quiet=False):
        j = self._cur()
        if not j:
            return
        self._log_for = j["id"]

        def ok(r):
            path, text = r
            if self._cur() is not j:
                return
            self.log.setPlainText(text or f"(no output yet: {path})")
            self.log.verticalScrollBar().setValue(self.log.verticalScrollBar().maximum())

        self.session.call("" if quiet else "Reading output…", lambda: self.calcs.tail(j), ok)

    def open_result(self):
        j = self._cur()
        if not j:
            return
        self.session.call("Locating output…", lambda: self.calcs.output_path(j),
                          lambda p: self.session.files.fetch_and_open(p))

    def show_folder(self):
        j = self._cur()
        if j:
            def go():
                d = posixpath.join(j["dir"], j["name"])
                return d if self.session.files.rfs.isdir(d) else j["dir"]
            self.session.call("", go, lambda d: (self.session.files.remote.go(d),
                                                 self.session.tabs.setCurrentWidget(self.session.files)))

    def terminal_there(self):
        j = self._cur()
        if j:
            self.session.terminal_in(j["dir"])

    def cancel(self):
        j = self._cur()
        if j and QMessageBox.question(self, "Cancel", f"Cancel job {j['id']} ({j['name']})?") == QMessageBox.Yes:
            self.session.call("Cancelling…", lambda: self.calcs.cancel(j), lambda _: self.refresh())

    def forget(self):
        j = self._cur()
        if j:
            self.session.call("", lambda: self.calcs.forget(j), lambda _: self.refresh())


# ======================================================================================
# a connected host: terminals + files + jobs
# ======================================================================================
class Session(QWidget):
    def __init__(self, win, host, backend):
        super().__init__()
        self.win, self.main, self.host, self.backend = win, win.main, host, backend
        self.w = Worker()
        self.w.asked.connect(win._ask)
        self.w.busy.connect(lambda t: win.statusBar().showMessage(("⟳ " + t) if t else "", 0 if t else 1))
        v = QVBoxLayout(self)
        v.setContentsMargins(2, 2, 2, 2)
        bar = QHBoxLayout()
        for lab, fn, tip in (("+ Terminal", lambda: self.new_terminal(), "Another shell on the same login (Ctrl+Shift+T) – "
                                                                         "no new Duo push"),
                             ("Files", lambda: self.tabs.setCurrentWidget(self.files), "Two-pane file transfer"),
                             ("Jobs", lambda: self.tabs.setCurrentWidget(self.jobs), "Gaussian / ORCA jobs")):
            b = QPushButton(lab)
            b.setToolTip(tip)
            b.clicked.connect(fn)
            bar.addWidget(b)
        bar.addStretch()
        self.info = QLabel(f"<span style='color:{OK_C}'>●</span> {backend.label}")
        bar.addWidget(self.info)
        v.addLayout(bar)
        self.tabs = QTabWidget()
        self.tabs.setTabsClosable(True)
        self.tabs.tabCloseRequested.connect(self._close_tab)
        v.addWidget(self.tabs, 1)
        self.files = FileBrowser(self)
        self.jobs = JobsPanel(self)
        self.tabs.addTab(self.files, "Files")
        self.tabs.addTab(self.jobs, "Jobs")
        for i in range(2):
            self.tabs.tabBar().setTabButton(i, self.tabs.tabBar().ButtonPosition.RightSide, None)
        self.n_term = 0
        self.new_terminal()
        QShortcut(QKeySequence("Ctrl+Shift+T"), self, activated=self.new_terminal)
        self.lost = False
        self.watch = QTimer(self)                    # notices when the cluster closes the connection
        self.watch.timeout.connect(self._check_alive)
        self.watch.start(15000)

    def _check_alive(self):
        """Connection gone (cluster timeout, VPN, sleep): stay logged out – never log in again by itself,
        so no Duo request can come from Mol3D Bridge without you clicking."""
        if self.lost or self.backend.alive():
            return
        self.lost = True
        self.watch.stop()
        try:
            self.jobs.timer.stop()
        except Exception:  # noqa: BLE001
            pass
        when = time.strftime("%H:%M")
        self.info.setText(f"<span style='color:{ERR_C}'>● logged out</span> at {when} – the connection was closed. "
                          "Double-click the host to log in again.")
        self.info.setToolTip("Mol3D Bridge never logs in again by itself (no Duo request without your click).")
        C.audit(f"connection to {self.backend.label} closed by the cluster or the network – staying logged out")
        C.pool_release(self.backend)
        i = self.win.sessions.indexOf(self)
        if i >= 0 and "logged out" not in self.win.sessions.tabText(i):
            self.win.sessions.setTabText(i, self.win.sessions.tabText(i) + " (logged out)")
        self.win.statusBar().showMessage(f"{self.backend.label}: logged out at {when} (connection closed). "
                                         "Not logging in again automatically.", 0)

    def call(self, label, fn, ok=None, err=None):
        self.w.call(label, fn, ok, err or self._fail)

    def _fail(self, ex):
        if not self.backend.alive():
            first = not self.lost
            self._check_alive()
            if first:
                QMessageBox.warning(self, "Connection", "The connection was closed (cluster time-out, VPN, sleep or "
                                    "network change). You are logged out – Mol3D Bridge does not log in again by "
                                    "itself.\n\nDouble-click the host to log in again.")
            return
        QMessageBox.warning(self, "Cluster", str(ex))

    def status(self, text):
        self.win.statusBar().showMessage(text, 8000)

    def status_threadsafe(self, text):
        self.w.busy.emit(text)

    def new_terminal(self, cd=None):
        from .terminal import TerminalWidget
        try:
            t = TerminalWidget(self.backend.transport, int(self.main.st.value("remote/fontsize", 10)))
        except Exception as ex:  # noqa: BLE001
            return self._fail(ex)
        self.n_term += 1
        i = self.tabs.addTab(t, f"Terminal {self.n_term}")
        t.title_changed.connect(lambda s, t=t: self._retitle(t, s))
        t.copied.connect(lambda n: self.win.statusBar().showMessage(
            f"Copied {n} characters – right-click pastes (Shift+right-click: menu)", 4000))
        self.tabs.setCurrentIndex(i)
        t.setFocus()
        if cd:
            QTimer.singleShot(400, lambda: t.send(f"cd {shlex.quote(cd)}\r".encode()))
        return t

    def terminal_in(self, folder):
        self.new_terminal(cd=folder)

    def _retitle(self, t, s):
        i = self.tabs.indexOf(t)
        if i >= 0:
            self.tabs.setTabText(i, s[:28])
            self.tabs.setTabToolTip(i, s)

    def _close_tab(self, i):
        w = self.tabs.widget(i)
        if w in (self.files, self.jobs):
            return
        w.close_shell()
        self.tabs.removeTab(i)
        w.deleteLater()

    def shutdown(self):
        for i in range(self.tabs.count()):
            w = self.tabs.widget(i)
            if hasattr(w, "close_shell"):
                w.close_shell()
        self.files.close()
        self.jobs.timer.stop()
        C.pool_release(self.backend)


class RemoteWindow(QMainWindow):
    def __init__(self, main):
        super().__init__(None)
        self.main, self.st = main, main.st
        self.setWindowTitle("Cluster – terminal, files & jobs – Mol3D Bridge")
        self.resize(1400, 850)
        self.w = Worker()
        self.w.asked.connect(self._ask)
        self.w.hostkey.connect(self._hostkey)
        self.w.busy.connect(lambda t: self.statusBar().showMessage(("⟳ " + t) if t else "", 0 if t else 1))
        self.secrets = {}                      # host name → (key_data, passphrase), memory only
        sp = QSplitter()
        left = QWidget()
        lv = QVBoxLayout(left)
        lv.setContentsMargins(4, 4, 4, 4)
        lv.addWidget(QLabel("<b>Hosts</b>"))
        self.hosts = QListWidget()
        self.hosts.itemDoubleClicked.connect(lambda *_: self.connect())
        lv.addWidget(self.hosts, 1)
        g = QGridLayout()
        for k, (lab, fn) in enumerate((("Connect", self.connect), ("New…", self.add_host),
                                       ("Edit…", self.edit_host), ("Remove", self.remove_host))):
            b = QPushButton(lab)
            b.clicked.connect(fn)
            g.addWidget(b, k // 2, k % 2)
        lv.addLayout(g)
        hint = QLabel("Your key and Duo are asked once per login; every terminal, the file browser, the jobs "
                      "and the StrainViz window share it.")
        hint.setWordWrap(True)
        hint.setStyleSheet("color:#666")
        lv.addWidget(hint)
        sp.addWidget(left)
        self.sessions = QTabWidget()
        self.sessions.setTabsClosable(True)
        self.sessions.tabCloseRequested.connect(self.disconnect)
        self.empty = QLabel("Double-click a host to log in.\n\nRAMSES is only reachable from the university network "
                            "(UzK VPN).")
        self.empty.setAlignment(Qt.AlignCenter)
        self.empty.setStyleSheet("color:#777; font-size:13px")
        self.sessions.addTab(self.empty, "Start")
        self.sessions.tabBar().setTabButton(0, self.sessions.tabBar().ButtonPosition.RightSide, None)
        sp.addWidget(self.sessions)
        sp.setStretchFactor(1, 1)
        sp.setSizes([230, 1170])
        self.setCentralWidget(sp)
        self._load_hosts()

    # ------------------------------------------------------------------ hosts
    def _load_hosts(self):
        try:
            hosts = json.loads(self.st.value("remote/hosts", "") or "[]")
        except ValueError:
            hosts = []
        if not hosts:
            user, key = self.st.value("cluster/user", ""), self.st.value("cluster/key", "")
            hosts = [dict(h, user=user, key=key) for h in DEFAULT_HOSTS]
        self.host_list = hosts
        self.hosts.clear()
        for h in hosts:
            it = QListWidgetItem(f"{h['name']}\n   {h.get('user') or '?'}@{h['host']}"
                                 + (f":{h['port']}" if int(h.get("port", 22)) != 22 else ""))
            self.hosts.addItem(it)
        if hosts:
            self.hosts.setCurrentRow(0)

    def _save_hosts(self):
        self.st.setValue("remote/hosts", json.dumps(self.host_list))
        self._load_hosts()

    def _cur_host(self):
        r = self.hosts.currentRow()
        return self.host_list[r] if 0 <= r < len(self.host_list) else None

    def add_host(self):
        d = HostDialog(self, {"port": 22})
        if d.exec():
            self.host_list.append(d.h)
            if d.key_data or d.passphrase:
                self.secrets[d.h["name"]] = (d.key_data, d.passphrase)
            self._save_hosts()

    def edit_host(self):
        h = self._cur_host()
        if not h:
            return
        d = HostDialog(self, h)
        if d.exec():
            self.host_list[self.hosts.currentRow()] = d.h
            if d.key_data or d.passphrase:
                self.secrets[d.h["name"]] = (d.key_data, d.passphrase)
            self._save_hosts()

    def remove_host(self):
        h = self._cur_host()
        if h and QMessageBox.question(self, "Remove", f"Remove {h['name']} from the list?") == QMessageBox.Yes:
            self.host_list.remove(h)
            self._save_hosts()

    # ------------------------------------------------------------------ connect
    def connect(self, host=None):
        h = host or self._cur_host()
        if not h:
            return
        if not h.get("user"):
            return self.edit_host()
        for i in range(self.sessions.count()):
            s = self.sessions.widget(i)
            if isinstance(s, Session) and s.host is h and s.backend.alive():
                self.sessions.setCurrentIndex(i)
                return s.new_terminal()
        key_data, pw = self.secrets.get(h["name"], (None, None))
        key = "" if key_data else h.get("key", "")
        known = os.path.join(user_data_dir(), "known_hosts")
        self.statusBar().showMessage(f"Connecting to {h['host']}…")

        def go():
            b = C.pool_get(h["host"], h.get("port", 22), h["user"])
            if b is None:
                b = C.pool_put(C.SSHBackend(h["host"], h["user"], key, port=int(h.get("port", 22)),
                                            ask=self.w.ask_gui, confirm_host=self.w.confirm_host,
                                            known_hosts=known, key_data=key_data, passphrase=pw))
            return b

        def ok(b):
            self.secrets[h["name"]] = (key_data, getattr(b, "passphrase", None) or pw)
            s = Session(self, h, b)
            i = self.sessions.addTab(s, h["name"])
            self.sessions.setCurrentIndex(i)
            self.statusBar().showMessage(f"Logged in to {b.label}", 5000)
            if self.sessions.indexOf(self.empty) >= 0:
                self.sessions.removeTab(self.sessions.indexOf(self.empty))
            tab, self._pending_tab = getattr(self, "_pending_tab", None), None
            if tab:
                show_tab(s, tab)

        def err(ex):
            self.statusBar().clearMessage()
            msg = str(ex)
            if isinstance(ex, (OSError, EOFError)) and not isinstance(ex, C.ClusterError):
                msg = (f"Could not reach {h['host']}: {ex}\n\nRAMSES can only be reached from the university "
                       "network – start the UzK VPN first.")
            QMessageBox.warning(self, "Login", msg)

        self.w.call(f"Connecting to {h['host']}…", go, ok, err)

    def disconnect(self, i):
        s = self.sessions.widget(i)
        if not isinstance(s, Session):
            return
        self.sessions.removeTab(i)
        s.shutdown()
        s.deleteLater()

    def session(self):
        """The current logged-in session (a logged-out one does not count)."""
        s = self.sessions.currentWidget()
        if isinstance(s, Session) and not s.lost:
            return s
        for i in range(self.sessions.count()):
            w = self.sessions.widget(i)
            if isinstance(w, Session) and not w.lost:
                return w
        return None

    def _ask(self, title, prompt, secret, box):
        PromptDialog.run(self, title, prompt, secret, box)
        if box["answer"] and box["answer"].strip() in ("1", "2", "3"):
            self.statusBar().showMessage("Waiting for your approval on the phone…")
        box["ev"].set()

    def _hostkey(self, host, fp, box):
        r = QMessageBox.question(self, "New host",
                                 f"First connection to <b>{host}</b>.<br><br>Its key fingerprint is<br><tt>{fp}</tt>"
                                 "<br><br>If this matches the fingerprint published by the cluster (or the one Termius "
                                 "showed you), click Yes. It is remembered for next time.")
        box["answer"] = r == QMessageBox.Yes
        box["ev"].set()

    def closeEvent(self, ev):
        for i in reversed(range(self.sessions.count())):
            self.disconnect(i)
        super().closeEvent(ev)


def show_tab(s, tab):
    """Bring the Files / Jobs / Terminal tab of a session to the front."""
    if tab == "files":
        s.tabs.setCurrentWidget(s.files)
    elif tab == "jobs":
        s.tabs.setCurrentWidget(s.jobs)
    elif tab == "terminal":
        from .terminal import TerminalWidget
        for i in range(s.tabs.count()):
            if isinstance(s.tabs.widget(i), TerminalWidget):
                s.tabs.setCurrentIndex(i)
                s.tabs.widget(i).setFocus()
                return
        s.new_terminal()


def open_remote(main, job=None, tab=None):
    """Open the window. job = dict(text, filename, program) puts an input into the Jobs form;
    tab = "terminal" / "files" / "jobs" brings that tab forward (after login, if not logged in yet)."""
    if getattr(main, "remote_win", None) is None:
        main.remote_win = RemoteWindow(main)
    w = main.remote_win
    if w.isMinimized():
        w.showNormal()
    w.show()
    w.raise_()
    w.activateWindow()
    if tab and not job:
        s = w.session()
        if s is None:
            w._pending_tab = tab
            w.statusBar().showMessage("Double-click a host to log in.", 8000)
        else:
            show_tab(s, tab)
    if job:
        s = w.session()
        if s is None:
            w._pending_job = job
            QMessageBox.information(w, "Submit", "Log in to the cluster first (double-click a host); the input is "
                                    "then put into the Jobs tab.")
            _arm_pending(w)
        else:
            _give(s, job)
    return w


def _give(s, job):
    if job.get("batch"):
        s.jobs.load_batch(job["batch"], job.get("program") or "Gaussian")
    else:
        s.jobs.load_input(job["text"], job["filename"], None, program=job.get("program"),
                          local_dir=job.get("local_dir"))


def _arm_pending(w):
    def check(*_):
        s = w.session()
        job = getattr(w, "_pending_job", None)
        if s is not None and job:
            w._pending_job = None
            _give(s, job)
            try:
                w.sessions.currentChanged.disconnect(check)
            except Exception:  # noqa: BLE001
                pass
    w.sessions.currentChanged.connect(check)
