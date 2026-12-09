"""Terminal: selecting copies, right-click pastes (PuTTY / Termius), Shift+right-click opens the menu."""
import os
import threading

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QPoint, Qt  # noqa: E402
from PySide6.QtGui import QGuiApplication  # noqa: E402
from PySide6.QtTest import QTest  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402


class Chan:
    def __init__(self):
        self.sent = []
        self.ev = threading.Event()

    def get_pty(self, *a):
        pass

    def invoke_shell(self):
        pass

    def recv(self, n):
        self.ev.wait()
        return b""

    def send(self, b):
        self.sent.append(b)

    def resize_pty(self, *a, **k):
        pass

    def close(self):
        self.ev.set()


class Transport:
    def __init__(self):
        self.chan = Chan()

    def open_session(self, timeout=None):
        return self.chan


@pytest.fixture
def term():
    app = QApplication.instance() or QApplication([])  # noqa: F841
    from mol3d_bridge.terminal import TerminalWidget
    tr = Transport()
    t = TerminalWidget(tr)
    t.resize(700, 300)
    t.show()
    t.stream.feed(b"[me@ramses ~]$ squeue -u me\r\n  12345  smp  job1\r\n")
    yield t, tr.chan
    tr.chan.close()


def _pos(t, row, col):
    return QPoint(int(4 + (col + 0.5) * t.cw), int(4 + (row + 0.5) * t.ch))


def test_select_copies_and_right_click_pastes(term):
    t, chan = term
    copied = []
    t.copied.connect(copied.append)
    QTest.mousePress(t, Qt.LeftButton, Qt.NoModifier, _pos(t, 1, 2))
    QTest.mouseMove(t, _pos(t, 1, 6))
    QTest.mouseRelease(t, Qt.LeftButton, Qt.NoModifier, _pos(t, 1, 6))
    assert QGuiApplication.clipboard().text() == "12345" and copied == [5]
    chan.sent.clear()
    QTest.mouseClick(t, Qt.RightButton, Qt.NoModifier, _pos(t, 0, 0))
    assert b"".join(chan.sent).endswith(b"12345") or b"12345" in b"".join(chan.sent)


def test_double_click_word_copies(term):
    t, _ = term
    QTest.mouseDClick(t, Qt.LeftButton, Qt.NoModifier, _pos(t, 0, 17))
    assert QGuiApplication.clipboard().text() == "squeue"


def test_middle_click_without_selection_clipboard(term, monkeypatch):
    t, chan = term
    QGuiApplication.clipboard().setText("ls\n")
    chan.sent.clear()
    QTest.mouseClick(t, Qt.MiddleButton, Qt.NoModifier, _pos(t, 0, 0))   # must not raise (Windows had no .Selection)
