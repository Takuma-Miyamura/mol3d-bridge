"""xterm-style terminal widget on an SSH channel (paramiko) – the VT parser is pyte."""
from __future__ import annotations

import threading

from PySide6.QtCore import QObject, QPointF, QRectF, Qt, QTimer, Signal
from PySide6.QtGui import QClipboard, QColor, QFont, QFontMetricsF, QGuiApplication, QKeySequence, QPainter
from PySide6.QtWidgets import QMenu, QWidget

PALETTE = {
    "black": "#2e3436", "red": "#cc3333", "green": "#4e9a06", "brown": "#c4a000", "yellow": "#c4a000",
    "blue": "#3465a4", "magenta": "#75507b", "cyan": "#06989a", "white": "#d3d7cf",
    "brightblack": "#555753", "brightred": "#ef2929", "brightgreen": "#8ae234", "brightbrown": "#fce94f",
    "brightyellow": "#fce94f", "brightblue": "#729fcf", "brightmagenta": "#ad7fa8", "brightcyan": "#34e2e2",
    "brightwhite": "#eeeeec",
}
FG, BG = QColor("#e8e8e8"), QColor("#1e1f22")
DECCKM = 1 << 5            # pyte keeps private modes shifted by 5
BRACKETED_PASTE = 2004 << 5
ALT = (47, 1047, 1049)


def _screen_class():
    import pyte

    class TermScreen(pyte.HistoryScreen):
        """pyte screen + a few sequences pyte lacks (REP, SU/SD) + answers to terminal queries."""

        def __init__(self, cols, rows, send):
            super().__init__(cols, rows, history=5000, ratio=0.5)
            self._send = send
            self._last = " "
            self._alt = None

        def draw(self, data):
            if data:
                self._last = data[-1]
            super().draw(data)

        def repeat_last(self, n=1, *a, **k):
            self.draw(self._last * max(1, n))

        def _scroll(self, n, down):
            top = self.margins.top if self.margins else 0
            y, x = self.cursor.y, self.cursor.x
            self.cursor.y = top
            (self.insert_lines if down else self.delete_lines)(max(1, n))
            self.cursor.y, self.cursor.x = y, x

        def scroll_up(self, n=1, *a, **k):         # CSI n S
            self._scroll(n, False)

        def scroll_down(self, n=1, *a, **k):       # CSI n T
            self._scroll(n, True)

        # alternate screen (vim, less, top …): pyte has none – keep the normal screen aside meanwhile
        def set_mode(self, *modes, **kw):
            if kw.get("private") and any(m in ALT for m in modes):
                if self._alt is None:
                    import copy
                    self._alt = ({y: copy.copy(l) for y, l in self.buffer.items()}, copy.copy(self.cursor),
                                 len(self.history.top))
                    self.buffer.clear()
                    self.dirty.update(range(self.lines))
                modes = tuple(m for m in modes if m not in ALT)
            if modes:
                super().set_mode(*modes, **kw)

        def reset_mode(self, *modes, **kw):
            if kw.get("private") and any(m in ALT for m in modes):
                if self._alt is not None:
                    buf, cur, nhist = self._alt
                    self._alt = None
                    self.buffer.clear()
                    self.buffer.update(buf)
                    self.cursor = cur
                    while len(self.history.top) > nhist:      # what the full-screen program scrolled away
                        self.history.top.pop()
                    self.dirty.update(range(self.lines))
                modes = tuple(m for m in modes if m not in ALT)
            if modes:
                super().reset_mode(*modes, **kw)

        def write_process_input(self, data):
            self._send(data.encode() if isinstance(data, str) else data)

    return TermScreen


def _stream(screen):
    import pyte
    st = pyte.ByteStream(screen)
    try:                                         # sequences pyte does not know
        st.csi["b"] = "repeat_last"
        st.csi["S"] = "scroll_up"
        st.csi["T"] = "scroll_down"
    except Exception:  # noqa: BLE001
        pass
    return st


class _Reader(QObject):
    data = Signal(bytes)
    closed = Signal()


class TerminalWidget(QWidget):
    """One interactive shell. `transport` is an authenticated paramiko Transport."""
    title_changed = Signal(str)
    finished = Signal()
    copied = Signal(int)          # characters copied by selecting

    def __init__(self, transport, font_size=10):
        super().__init__()
        self.setFocusPolicy(Qt.StrongFocus)
        self.setAttribute(Qt.WA_InputMethodEnabled, True)
        import sys
        self.font_ = QFont("Consolas" if sys.platform.startswith("win") else "Menlo" if sys.platform == "darwin"
                           else "DejaVu Sans Mono")
        self.font_.setStyleHint(QFont.Monospace)
        self.font_.setFixedPitch(True)
        self.font_.setPointSize(font_size)
        fm = QFontMetricsF(self.font_)
        self.cw, self.ch = fm.horizontalAdvance("M"), fm.height()
        self.ascent = fm.ascent()
        self.cols, self.rows = 100, 30
        self.screen = _screen_class()(self.cols, self.rows, self.send)
        self.stream = _stream(self.screen)
        self.scroll = 0                          # lines scrolled back into the history
        self.sel = None                          # ((row, col), (row, col)) in absolute line numbers
        self._drag = None
        self.alive = True
        self.chan = transport.open_session(timeout=20)
        self.chan.get_pty("xterm-256color", self.cols, self.rows)
        self.chan.invoke_shell()
        self.reader = _Reader()
        self._pending = bytearray()
        self._plock = threading.Lock()
        self.reader.data.connect(self._drain)
        self.reader.closed.connect(self._closed)
        threading.Thread(target=self._read_loop, daemon=True).start()
        self.blink = True
        self._t = QTimer(self)
        self._t.timeout.connect(self._blink)
        self._t.start(550)
        self.setMinimumSize(300, 160)
        self.setContextMenuPolicy(Qt.NoContextMenu)   # right-click pastes (PuTTY / Termius); Shift+right: menu

    # ------------------------------------------------------------------ channel
    def _read_loop(self):
        try:
            while True:
                d = self.chan.recv(65536)
                if not d:
                    break
                with self._plock:
                    wake = not self._pending
                    self._pending += d
                if wake:
                    self.reader.data.emit(b"")
        except Exception:  # noqa: BLE001
            pass
        self.reader.closed.emit()

    def send(self, b: bytes):
        if self.alive:
            try:
                self.chan.send(b)
            except Exception:  # noqa: BLE001
                pass

    SLICE = 48 * 1024          # parsed per event-loop turn (keeps the window responsive)
    FLOOD = 768 * 1024         # a backlog this large (cat of a big file) is cut down to its tail

    def _drain(self, _=b""):
        with self._plock:
            buf = self._pending
            if len(buf) > self.FLOOD and self.screen._alt is None:
                keep = self.rows * self.cols * 6
                cut = buf.find(b"\n", len(buf) - keep)
                if cut > 0:
                    skipped = cut + 1
                    buf = bytearray(b"\x1b[0m\r\n\x1b[2m[... %.1f MB of output skipped to keep up ...]\x1b[0m\r\n"
                                    % (skipped / 1e6)) + buf[skipped:]
            chunk, self._pending = bytes(buf[:self.SLICE]), bytearray(buf[self.SLICE:])
            more = bool(self._pending)
        if chunk:
            self._feed(chunk)
        if more:
            QTimer.singleShot(0, self._drain)

    def _feed(self, d):
        self.stream.feed(d)
        if self.screen.title and self.screen.title != getattr(self, "_title", None):
            self._title = self.screen.title
            self.title_changed.emit(self.screen.title)
        self.update()

    def _closed(self):
        self.alive = False
        self.stream.feed(b"\r\n\x1b[33m[connection closed]\x1b[0m\r\n")
        self.update()
        self.finished.emit()

    def close_shell(self):
        self.alive = False
        try:
            self.chan.close()
        except Exception:  # noqa: BLE001
            pass

    def _blink(self):
        self.blink = not self.blink
        self.update(self._cursor_rect().toAlignedRect().adjusted(-2, -2, 2, 2))

    # ------------------------------------------------------------------ geometry
    def resizeEvent(self, e):
        cols = max(20, int((self.width() - 8) / self.cw))
        rows = max(5, int((self.height() - 8) / self.ch))
        if (cols, rows) != (self.cols, self.rows):
            self.cols, self.rows = cols, rows
            self.screen.resize(rows, cols)
            try:
                self.chan.resize_pty(cols, rows)
            except Exception:  # noqa: BLE001
                pass
        super().resizeEvent(e)

    def _lines(self):
        """The visible lines (history scrolled in when scrolled back)."""
        top = list(self.screen.history.top)
        n = self.scroll
        rows = [self.screen.buffer[y] for y in range(self.screen.lines)]
        if n:
            hist = top[-n:] if n <= len(top) else top
            rows = hist + rows[:self.screen.lines - len(hist)]
        return rows

    def _cursor_rect(self):
        c = self.screen.cursor
        return QRectF(4 + c.x * self.cw, 4 + (c.y + self.scroll) * self.ch, self.cw, self.ch)

    # ------------------------------------------------------------------ painting
    def paintEvent(self, _):
        p = QPainter(self)
        p.fillRect(self.rect(), BG)
        p.setFont(self.font_)
        rows = self._lines()
        sel = self._sel_norm()
        for y, line in enumerate(rows):
            absy = y - self.scroll
            run_x, run_txt, run_style = 0, "", None
            for x in range(self.screen.columns):
                ch = line[x] if x in line else self.screen.default_char
                style = (ch.fg, ch.bg, ch.bold, ch.reverse, ch.underscore,
                         sel is not None and _in_sel(sel, absy, x))
                if style != run_style and run_txt:
                    self._draw_run(p, run_x, y, run_txt, run_style)
                    run_x, run_txt = x, ""
                if not run_txt:
                    run_x = x
                run_style = style
                run_txt += ch.data or " "
            if run_txt:
                self._draw_run(p, run_x, y, run_txt, run_style)
        if self.scroll == 0 and not self.screen.cursor.hidden and self.hasFocus() and self.blink:
            r = self._cursor_rect()
            p.fillRect(r, QColor(230, 230, 230, 170))
        elif self.scroll == 0 and not self.hasFocus():
            p.setPen(QColor(200, 200, 200))
            p.drawRect(self._cursor_rect().adjusted(0, 0, -1, -1))
        if self.scroll:
            p.setPen(QColor(255, 200, 80))
            p.drawText(QRectF(0, 2, self.width() - 6, self.ch), Qt.AlignRight,
                       f"↑ {self.scroll} lines (type or press End to return)")

    def _draw_run(self, p, x, y, txt, style):
        fg, bg, bold, rev, under, selected = style
        cf = _color(fg, FG, bold)
        cb = _color(bg, BG, False)
        if rev:
            cf, cb = cb, cf
        if selected:
            cb = QColor("#3d6fb4")
            cf = QColor("#ffffff")
        r = QRectF(4 + x * self.cw, 4 + y * self.ch, len(txt) * self.cw, self.ch)
        if cb != BG:
            p.fillRect(r, cb)
        if txt.strip():
            f = self.font_
            if bold != f.bold():
                f = QFont(self.font_)
                f.setBold(bold)
                p.setFont(f)
            p.setPen(cf)
            p.drawText(QPointF(r.x(), r.y() + self.ascent), txt)
            if under:
                p.drawLine(QPointF(r.x(), r.bottom() - 1), QPointF(r.right(), r.bottom() - 1))
            if bold:
                p.setFont(self.font_)

    # ------------------------------------------------------------------ keyboard
    def keyPressEvent(self, e):
        k, mod, txt = e.key(), e.modifiers(), e.text()
        ctrl = bool(mod & Qt.ControlModifier)
        shift = bool(mod & Qt.ShiftModifier)
        if ctrl and shift and k == Qt.Key_C:
            return self.copy()
        if (ctrl and shift and k == Qt.Key_V) or (shift and k == Qt.Key_Insert):
            return self.paste()
        if shift and k in (Qt.Key_PageUp, Qt.Key_PageDown):
            step = self.rows - 2
            self.scroll = max(0, min(len(self.screen.history.top),
                                     self.scroll + (step if k == Qt.Key_PageUp else -step)))
            return self.update()
        app = DECCKM in self.screen.mode
        seq = {
            Qt.Key_Up: b"\x1bOA" if app else b"\x1b[A", Qt.Key_Down: b"\x1bOB" if app else b"\x1b[B",
            Qt.Key_Right: b"\x1bOC" if app else b"\x1b[C", Qt.Key_Left: b"\x1bOD" if app else b"\x1b[D",
            Qt.Key_Home: b"\x1b[H", Qt.Key_End: b"\x1b[F", Qt.Key_PageUp: b"\x1b[5~",
            Qt.Key_PageDown: b"\x1b[6~", Qt.Key_Insert: b"\x1b[2~", Qt.Key_Delete: b"\x1b[3~",
            Qt.Key_Backspace: b"\x7f", Qt.Key_Tab: b"\t", Qt.Key_Backtab: b"\x1b[Z",
            Qt.Key_Escape: b"\x1b", Qt.Key_Return: b"\r", Qt.Key_Enter: b"\r",
            Qt.Key_F1: b"\x1bOP", Qt.Key_F2: b"\x1bOQ", Qt.Key_F3: b"\x1bOR", Qt.Key_F4: b"\x1bOS",
            Qt.Key_F5: b"\x1b[15~", Qt.Key_F6: b"\x1b[17~", Qt.Key_F7: b"\x1b[18~", Qt.Key_F8: b"\x1b[19~",
            Qt.Key_F9: b"\x1b[20~", Qt.Key_F10: b"\x1b[21~", Qt.Key_F11: b"\x1b[23~", Qt.Key_F12: b"\x1b[24~",
        }.get(k)
        if seq is None and ctrl and Qt.Key_A <= k <= Qt.Key_Z:
            seq = bytes([k - Qt.Key_A + 1])
        elif seq is None and ctrl and k in (Qt.Key_BracketLeft, Qt.Key_Backslash, Qt.Key_BracketRight):
            seq = bytes([{Qt.Key_BracketLeft: 27, Qt.Key_Backslash: 28, Qt.Key_BracketRight: 29}[k]])
        elif seq is None and txt:
            seq = txt.encode("utf-8")
        if seq is None:
            return super().keyPressEvent(e)
        if mod & Qt.AltModifier and txt and not ctrl:
            seq = b"\x1b" + seq
        self.sel = None
        self.scroll = 0
        self.send(seq)

    def inputMethodEvent(self, e):
        if e.commitString():
            self.send(e.commitString().encode("utf-8"))

    def focusNextPrevChild(self, nxt):
        return False                             # Tab goes to the shell

    # ------------------------------------------------------------------ mouse: selection / scrolling
    def _cell(self, pos):
        x = int((pos.x() - 4) / self.cw)
        y = int((pos.y() - 4) / self.ch)
        return (max(0, min(self.rows - 1, y)) - self.scroll, max(0, min(self.cols - 1, x)))

    def mousePressEvent(self, e):
        self.setFocus()
        if e.button() == Qt.LeftButton:
            c = self._cell(e.position())
            self._drag = c
            self.sel = None
            self.update()
        elif e.button() == Qt.RightButton:
            if e.modifiers() & (Qt.ShiftModifier | Qt.ControlModifier):
                self._menu(e.position().toPoint())
            else:
                self.paste()                     # like PuTTY / Termius: right-click pastes
        elif e.button() == Qt.MiddleButton:
            cb = QGuiApplication.clipboard()
            sel = cb.text(QClipboard.Mode.Selection) if cb.supportsSelection() else ""
            self.paste(sel or None)

    def mouseMoveEvent(self, e):
        if self._drag is not None:
            self.sel = (self._drag, self._cell(e.position()))
            self.update()

    def mouseReleaseEvent(self, e):
        if e.button() != Qt.LeftButton:
            return
        self._drag = None
        if self.sel and self.sel[0] != self.sel[1]:
            self._copy_selection()

    def _copy_selection(self):
        """Selecting copies (PuTTY / Termius); right-click then pastes."""
        t = self.selected_text()
        if not t:
            return
        cb = QGuiApplication.clipboard()
        cb.setText(t)
        if cb.supportsSelection():
            cb.setText(t, QClipboard.Mode.Selection)
        self.copied.emit(len(t))

    def mouseDoubleClickEvent(self, e):
        y, x = self._cell(e.position())
        line = self._abs_line(y)
        txt = "".join((line[i].data if i in line else " ") for i in range(self.cols))
        a = b = x
        while a > 0 and not txt[a - 1].isspace():
            a -= 1
        while b < len(txt) - 1 and not txt[b + 1].isspace():
            b += 1
        self.sel = ((y, a), (y, b))
        self.update()
        self._copy_selection()

    def wheelEvent(self, e):
        n = int(-e.angleDelta().y() / 40)
        self.scroll = max(0, min(len(self.screen.history.top), self.scroll - n))
        self.update()

    def _abs_line(self, y):
        if y >= 0:
            return self.screen.buffer[y]
        top = list(self.screen.history.top)
        return top[y] if -y <= len(top) else {}

    def _sel_norm(self):
        if not self.sel:
            return None
        a, b = sorted(self.sel)
        return a, b

    def selected_text(self):
        s = self._sel_norm()
        if not s:
            return ""
        (y0, x0), (y1, x1) = s
        out = []
        for y in range(y0, y1 + 1):
            line = self._abs_line(y)
            a = x0 if y == y0 else 0
            b = x1 if y == y1 else self.cols - 1
            out.append("".join((line[i].data if i in line else " ") for i in range(a, b + 1)).rstrip())
        return "\n".join(out)

    def copy(self):
        t = self.selected_text()
        if t:
            QGuiApplication.clipboard().setText(t)

    def paste(self, text=None):
        t = text if text is not None else QGuiApplication.clipboard().text()
        if t:
            t = t.replace("\r\n", "\n").replace("\n", "\r")
            b = t.encode("utf-8")
            self.send(b"\x1b[200~" + b + b"\x1b[201~" if BRACKETED_PASTE in self.screen.mode else b)

    def _menu(self, pos):
        m = QMenu(self)
        a = m.addAction("Copy", self.copy)
        a.setShortcut(QKeySequence("Ctrl+Shift+C"))
        a.setEnabled(bool(self.sel))
        b = m.addAction("Paste", self.paste)
        b.setShortcut(QKeySequence("Ctrl+Shift+V"))
        m.addSeparator()
        m.addAction("Clear scrollback", self._clear)
        m.exec(self.mapToGlobal(pos))

    def _clear(self):
        self.screen.history.top.clear()
        self.scroll = 0
        self.update()


def _in_sel(sel, y, x):
    (y0, x0), (y1, x1) = sel
    if y < y0 or y > y1:
        return False
    if y0 == y1:
        return x0 <= x <= x1
    if y == y0:
        return x >= x0
    if y == y1:
        return x <= x1
    return True


def _color(c, default, bold):
    if c in ("default", None, ""):
        return default
    if bold and c in PALETTE and "bright" + c in PALETTE:
        c = "bright" + c
    if c in PALETTE:
        return QColor(PALETTE[c])
    if len(c) == 6:
        try:
            return QColor("#" + c)
        except Exception:  # noqa: BLE001
            return default
    return default
