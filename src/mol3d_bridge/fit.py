"""Every window fits on the screen (laptops: 1366×768, 1920×1080 at 150 % = 1280×720 …).

Installed once on the application: when a window or dialog is shown for the first time it is shrunk to the free
screen area and moved onto it. If its content cannot become that small, the content is put into a scroll area,
so every button can still be reached (by scrolling); buttons along the bottom of a dialog stay outside the scroll
area, always visible."""
from __future__ import annotations

from PySide6.QtCore import QEvent, QObject, Qt, QTimer
from PySide6.QtWidgets import (QApplication, QDialogButtonBox, QFileDialog, QFrame, QMainWindow, QMenu,
                               QMessageBox, QScrollArea, QWidget)

MARGIN = 12                     # keep a little space around a window
_DONE = "_mol3d_fitted"


def available(w):
    scr = w.screen() or QApplication.primaryScreen()
    return scr.availableGeometry()


def _frame_extra(w):
    fg, g = QWidget.frameGeometry(w), QWidget.geometry(w)
    dx, dy = fg.width() - g.width(), fg.height() - g.height()
    return (dx if 0 <= dx < 60 else 16), (dy if 0 <= dy < 80 else 40)


def make_scrollable(w, maxw=10 ** 6):
    """Put the content of a dialog / window into a scroll area (bottom button row stays outside)."""
    if isinstance(w, QMainWindow):
        c = w.centralWidget()
        if c is None or isinstance(c, QScrollArea):
            return False
        w.takeCentralWidget()
        sa = QScrollArea()
        sa.setWidgetResizable(True)
        sa.setFrameShape(QFrame.NoFrame)
        sa.setWidget(c)
        w.setCentralWidget(sa)
        return True
    lay = QWidget.layout(w)
    if lay is None or getattr(w, "_mol3d_scrolled", False):
        return False
    keep = None                                    # the button box at the bottom stays visible
    if lay.count():
        last = lay.itemAt(lay.count() - 1)
        if last.widget() is not None and isinstance(last.widget(), QDialogButtonBox):
            keep = lay.takeAt(lay.count() - 1).widget()
    inner = QWidget()
    inner.setLayout(lay)                           # moves the whole layout (and its widgets) over
    sa = QScrollArea(w)
    sa.setWidgetResizable(True)
    sa.setFrameShape(QFrame.NoFrame)
    sa.setWidget(inner)
    sa.setMinimumWidth(min(maxw - 4, inner.minimumSizeHint().width() + sa.verticalScrollBar().sizeHint().width() + 6))
    from PySide6.QtWidgets import QVBoxLayout
    outer = QVBoxLayout(w)
    outer.setContentsMargins(0, 0, 0, 0)
    outer.addWidget(sa, 1)
    if keep is not None:
        m = lay.contentsMargins()
        box = QWidget()
        bl = QVBoxLayout(box)
        bl.setContentsMargins(m.left(), 4, m.right(), m.bottom())
        bl.addWidget(keep)
        outer.addWidget(box)
    w._mol3d_scrolled = True
    return True


def _shrink_minimums(w, maxw, maxh):
    """Large fixed minimum sizes (set for big screens) must not keep a window bigger than the screen."""
    for c in [w] + w.findChildren(QWidget):
        mw, mh = QWidget.minimumWidth(c), QWidget.minimumHeight(c)
        if mw > maxw or mh > maxh:
            QWidget.setMinimumSize(c, min(mw, int(maxw * 0.9)), min(mh, int(maxh * 0.9)))


def fit(w, force=False):
    """Make a top-level window fit on its screen. Safe to call more than once."""
    if w is None or not w.isWindow():
        return
    if not force and getattr(w, _DONE, False):
        return
    setattr(w, _DONE, True)
    av = available(w)
    ex, ey = _frame_extra(w)
    maxw, maxh = av.width() - ex - 2 * MARGIN, av.height() - ey - 2 * MARGIN
    if maxw < 200 or maxh < 200:
        return
    _shrink_minimums(w, maxw, maxh)
    hint = QWidget.minimumSizeHint(w)
    if hint.height() > maxh or hint.width() > maxw:
        if make_scrollable(w, maxw):
            QWidget.layout(w) and QWidget.layout(w).activate()
    if QWidget.minimumHeight(w) > maxh or QWidget.minimumWidth(w) > maxw:
        QWidget.setMinimumSize(w, min(QWidget.minimumWidth(w), maxw), min(QWidget.minimumHeight(w), maxh))
    if QWidget.isMaximized(w) or QWidget.isFullScreen(w):
        return
    nw, nh = min(QWidget.width(w), maxw), min(QWidget.height(w), maxh)
    if (nw, nh) != (QWidget.width(w), QWidget.height(w)):
        QWidget.resize(w, nw, nh)
    # keep the whole frame on the screen
    fg = QWidget.frameGeometry(w)
    x = min(max(fg.x(), av.x() + MARGIN // 2), av.right() - fg.width() - MARGIN // 2)
    y = min(max(fg.y(), av.y() + MARGIN // 2), av.bottom() - fg.height() - MARGIN // 2)
    x, y = max(x, av.x()), max(y, av.y())
    if (x, y) != (fg.x(), fg.y()):
        QWidget.move(w, x, y)


class _Fitter(QObject):
    def eventFilter(self, obj, ev):
        if ev.type() == QEvent.Show and isinstance(obj, QWidget) and obj.isWindow() and \
                not isinstance(obj, (QMenu, QMessageBox, QFileDialog)) and \
                not (obj.windowFlags() & (Qt.ToolTip | Qt.Popup) == Qt.Popup) and \
                obj.windowType() in (Qt.Window, Qt.Dialog, Qt.Tool, Qt.Sheet):
            if not getattr(obj, _DONE, False):
                fit(obj)
                QTimer.singleShot(0, lambda o=obj: _again(o))     # once more after the window manager placed it
        return False


def _again(w):
    try:
        if w.isVisible():
            fit(w, force=True)
    except RuntimeError:                           # deleted meanwhile
        pass


_installed = None


def install(app=None):
    """Call once after creating the QApplication."""
    global _installed
    app = app or QApplication.instance()
    if app is None or _installed is not None:
        return
    _installed = _Fitter(app)
    app.installEventFilter(_installed)
