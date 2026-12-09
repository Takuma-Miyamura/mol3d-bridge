"""Small QPainter plot widget (no matplotlib): lines, sticks, points, two y axes, click picking, export."""
from __future__ import annotations

import math

import numpy as np
from PySide6.QtCore import QPointF, QRectF, QSize, Qt, Signal
from PySide6.QtGui import QAction, QColor, QFont, QGuiApplication, QImage, QPainter, QPainterPath, QPen
from PySide6.QtWidgets import QFileDialog, QMenu, QWidget


def nice_ticks(lo, hi, n=6):
    if not math.isfinite(lo) or not math.isfinite(hi):
        return []
    if hi == lo:
        hi = lo + 1
    raw = (hi - lo) / max(1, n)
    mag = 10 ** math.floor(math.log10(raw))
    step = min((s * mag for s in (1, 2, 2.5, 5, 10)), key=lambda s: abs(s - raw))
    t = math.ceil(lo / step - 1e-9) * step
    out = []
    while t <= hi + step * 1e-6:
        out.append(0.0 if abs(t) < step * 1e-9 else t)
        t += step
    return out


def _fmt(v, step):
    if step >= 1 or step == 0:
        return f"{v:.0f}"
    d = max(0, -int(math.floor(math.log10(step))))
    return f"{v:.{min(d, 6)}f}"


class Plot(QWidget):
    clicked = Signal(float, float)        # data coordinates of a left click

    def __init__(self):
        super().__init__()
        self.series = []
        self.xlabel = self.ylabel = self.y2label = self.title = ""
        self.xrange = None
        self.yrange = None
        self.y2range = None
        self.xrev = False
        self.zero = False
        self.marker_x = None
        self.empty = "No data"
        self.setMinimumSize(260, 160)
        self.setContextMenuPolicy(Qt.CustomContextMenu)
        self.customContextMenuRequested.connect(self._menu)
        self._map = None

    def sizeHint(self):
        return QSize(480, 260)

    def set(self, series, xlabel="", ylabel="", y2label="", title="", xrange=None, yrange=None,
            y2range=None, xrev=False, zero=False):
        self.series = [s for s in series if s is not None and len(s["x"])]
        self.xlabel, self.ylabel, self.y2label, self.title = xlabel, ylabel, y2label, title
        self.xrange, self.yrange, self.y2range, self.xrev, self.zero = xrange, yrange, y2range, xrev, zero
        self.update()

    # ------------------------------------------------------------------ ranges
    def _ranges(self):
        xs = np.concatenate([np.asarray(s["x"], float) for s in self.series])
        x0, x1 = self.xrange or (float(np.nanmin(xs)), float(np.nanmax(xs)))
        if x0 == x1:
            x0, x1 = x0 - 1, x1 + 1

        def yr(axis, fixed):
            ss = [s for s in self.series if s.get("axis", "left") == axis]
            if not ss:
                return None
            if fixed:
                return fixed
            vals = []
            for s in ss:
                x, y = np.asarray(s["x"], float), np.asarray(s["y"], float)
                m = (x >= min(x0, x1)) & (x <= max(x0, x1))
                vals.append(y[m] if m.any() else y)
                if s.get("kind") == "sticks":
                    vals.append(np.array([0.0]))
            v = np.concatenate(vals)
            v = v[np.isfinite(v)]
            if not len(v):
                return (0.0, 1.0)
            lo, hi = float(v.min()), float(v.max())
            if self.zero or any(s.get("kind") == "sticks" for s in ss):
                lo, hi = min(lo, 0.0), max(hi, 0.0)
            if lo == hi:
                lo, hi = lo - 1, hi + 1
            pad = 0.06 * (hi - lo)
            if lo < 0 < hi and self.zero:                    # symmetric for CD-type data
                m = max(-lo, hi) + pad
                return (-m, m)
            return (lo - (pad if lo != 0 else 0), hi + pad)

        return (x0, x1), yr("left", self.yrange), yr("right", self.y2range)

    # ------------------------------------------------------------------ painting
    def paintEvent(self, _):
        p = QPainter(self)
        self.render_to(p, self.width(), self.height())

    def render_to(self, p, W, H, scale=1.0):
        p.setRenderHint(QPainter.Antialiasing)
        pal = self.palette()
        fg = pal.text().color()
        p.fillRect(QRectF(0, 0, W, H), pal.base().color())
        f = QFont()
        f.setPointSizeF(8.5 * scale)
        p.setFont(f)
        fm = p.fontMetrics()
        if not self.series:
            p.setPen(QColor(140, 140, 140))
            p.drawText(QRectF(0, 0, W, H), Qt.AlignCenter, self.empty)
            self._map = None
            return
        (x0, x1), yl, yr = self._ranges()
        yt = nice_ticks(*yl) if yl else []
        y2t = nice_ticks(*yr) if yr else []
        ystep = yt[1] - yt[0] if len(yt) > 1 else 1
        y2step = y2t[1] - y2t[0] if len(y2t) > 1 else 1
        lw = max([fm.horizontalAdvance(_fmt(v, ystep)) for v in yt] + [10])
        rw = max([fm.horizontalAdvance(_fmt(v, y2step)) for v in y2t] + [0])
        L = lw + (22 if self.ylabel else 8) * scale + 6
        R = W - (rw + (22 if self.y2label else 8) * scale + 6 if yr else 14 * scale)
        T = (22 if self.title else 10) * scale
        B = H - (fm.height() * 2 + 10 * scale if self.xlabel else fm.height() + 8 * scale)
        if R - L < 20 or B - T < 20:
            return

        def X(x):
            fx = (x - x0) / (x1 - x0)
            return R - fx * (R - L) if self.xrev else L + fx * (R - L)

        def Y(y, rng):
            return B - (y - rng[0]) / (rng[1] - rng[0]) * (B - T)

        self._map = (x0, x1, L, R, T, B)
        grid = QColor(fg)
        grid.setAlpha(28)
        axis = QColor(fg)
        axis.setAlpha(160)
        # ticks + grid
        xt = nice_ticks(min(x0, x1), max(x0, x1), max(3, int((R - L) / (70 * scale))))
        xstep = xt[1] - xt[0] if len(xt) > 1 else 1
        for v in xt:
            x = X(v)
            p.setPen(QPen(grid, 1))
            p.drawLine(QPointF(x, T), QPointF(x, B))
            p.setPen(axis)
            s = _fmt(v, xstep)
            p.drawText(QRectF(x - 40, B + 3 * scale, 80, fm.height()), Qt.AlignHCenter | Qt.AlignTop, s)
        for v in yt:
            y = Y(v, yl)
            p.setPen(QPen(grid, 1))
            p.drawLine(QPointF(L, y), QPointF(R, y))
            p.setPen(axis)
            p.drawText(QRectF(0, y - fm.height() / 2, L - 5 * scale, fm.height()), Qt.AlignRight | Qt.AlignVCenter,
                       _fmt(v, ystep))
        for v in y2t:
            y = Y(v, yr)
            p.setPen(axis)
            p.drawText(QRectF(R + 5 * scale, y - fm.height() / 2, rw + 4, fm.height()), Qt.AlignLeft | Qt.AlignVCenter,
                       _fmt(v, y2step))
        p.setPen(QPen(axis, 1))
        p.drawRect(QRectF(L, T, R - L, B - T))
        if yl and yl[0] < 0 < yl[1]:
            p.setPen(QPen(axis, 0.8))
            p.drawLine(QPointF(L, Y(0, yl)), QPointF(R, Y(0, yl)))
        # labels
        p.setPen(fg)
        if self.xlabel:
            p.drawText(QRectF(L, H - fm.height() - 4 * scale, R - L, fm.height()), Qt.AlignCenter, self.xlabel)
        if self.title:
            bf = QFont(f)
            bf.setBold(True)
            p.setFont(bf)
            p.drawText(QRectF(L, 2 * scale, R - L, T - 4 * scale), Qt.AlignLeft | Qt.AlignVCenter, self.title)
            p.setFont(f)
        for lab, x, rng in ((self.ylabel, 4 * scale, yl), (self.y2label, W - fm.height() - 2 * scale, yr)):
            if lab and rng:
                p.save()
                p.translate(x + fm.height() / 2, (T + B) / 2)
                p.rotate(-90)
                p.drawText(QRectF(-(B - T) / 2, -fm.height() / 2, B - T, fm.height()), Qt.AlignCenter, lab)
                p.restore()
        # data
        p.setClipRect(QRectF(L, T, R - L, B - T))
        for s in self.series:
            rng = yr if s.get("axis") == "right" else yl
            if rng is None:
                continue
            col = QColor(s.get("color", "#1e88e5"))
            x, y = np.asarray(s["x"], float), np.asarray(s["y"], float)
            kind = s.get("kind", "line")
            w = s.get("width", 1.6) * scale
            if kind == "line":
                path = QPainterPath()
                first = True
                for a, b in zip(x, y):
                    if not (math.isfinite(a) and math.isfinite(b)):
                        first = True
                        continue
                    pt = QPointF(X(a), Y(b, rng))
                    if first:
                        path.moveTo(pt)
                        first = False
                    else:
                        path.lineTo(pt)
                pen = QPen(col, w)
                if s.get("dash"):
                    pen.setStyle(Qt.DashLine)
                p.setPen(pen)
                p.setBrush(Qt.NoBrush)
                p.drawPath(path)
            if kind == "sticks":
                p.setPen(QPen(col, w))
                y0 = Y(max(rng[0], min(0.0, rng[1])), rng)
                for a, b in zip(x, y):
                    p.drawLine(QPointF(X(a), y0), QPointF(X(a), Y(b, rng)))
            if kind == "points" or s.get("points"):
                p.setPen(QPen(col.darker(130), 1))
                p.setBrush(col)
                r = s.get("size", 3.2) * scale
                for a, b in zip(x, y):
                    if math.isfinite(a) and math.isfinite(b):
                        p.drawEllipse(QPointF(X(a), Y(b, rng)), r, r)
            hl = s.get("highlight")
            if hl is not None and 0 <= hl < len(x):
                p.setPen(QPen(QColor("#e53935"), 2 * scale))
                p.setBrush(Qt.NoBrush)
                p.drawEllipse(QPointF(X(x[hl]), Y(y[hl], rng)), 6 * scale, 6 * scale)
        if self.marker_x is not None:
            p.setPen(QPen(QColor("#e53935"), 1.2 * scale, Qt.DashLine))
            p.drawLine(QPointF(X(self.marker_x), T), QPointF(X(self.marker_x), B))
        p.setClipping(False)
        # legend
        named = [s for s in self.series if s.get("name")]
        if len(named) > 1:
            y = T + 6 * scale
            for s in named:
                tw = fm.horizontalAdvance(s["name"])
                x = R - tw - 30 * scale
                p.setPen(QPen(QColor(s.get("color", "#1e88e5")), 2 * scale))
                p.drawLine(QPointF(x, y + fm.height() / 2), QPointF(x + 16 * scale, y + fm.height() / 2))
                p.setPen(fg)
                p.drawText(QPointF(x + 20 * scale, y + fm.ascent()), s["name"])
                y += fm.height() + 2 * scale

    # ------------------------------------------------------------------ interaction / export
    def mousePressEvent(self, ev):
        if ev.button() == Qt.LeftButton and self._map:
            x0, x1, L, R, T, B = self._map
            px = ev.position().x()
            if L <= px <= R:
                fx = (px - L) / (R - L)
                if self.xrev:
                    fx = 1 - fx
                self.clicked.emit(x0 + fx * (x1 - x0), ev.position().y())

    def image(self, w=1600, h=900):
        img = QImage(w, h, QImage.Format_ARGB32)
        img.fill(Qt.white)
        p = QPainter(img)
        self.render_to(p, w, h, scale=w / max(1, self.width()) if self.width() > 50 else 2.0)
        p.end()
        return img

    def _menu(self, pos):
        m = QMenu(self)
        a1 = QAction("Copy picture", m)
        a1.triggered.connect(lambda: QGuiApplication.clipboard().setImage(self.image(self.width() * 3, self.height() * 3)))
        a2 = QAction("Save picture… (PNG / SVG)", m)
        a2.triggered.connect(self.save_picture)
        a3 = QAction("Copy data (tab-separated)", m)
        a3.triggered.connect(lambda: QGuiApplication.clipboard().setText(self.data_text()))
        for a in (a1, a2, a3):
            m.addAction(a)
        m.exec(self.mapToGlobal(pos))

    def save_picture(self, path=None):
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, "Save picture", (self.title or "plot") + ".png",
                                                  "PNG (*.png);;SVG (*.svg)")
            if not path:
                return
        if path.lower().endswith(".svg"):
            from PySide6.QtSvg import QSvgGenerator
            g = QSvgGenerator()
            g.setFileName(path)
            g.setSize(QSize(self.width(), self.height()))
            g.setViewBox(QRectF(0, 0, self.width(), self.height()))
            p = QPainter(g)
            self.render_to(p, self.width(), self.height())
            p.end()
        else:
            self.image(self.width() * 3, self.height() * 3).save(path)

    def data_text(self):
        out = []
        for s in self.series:
            out.append(f"# {s.get('name') or self.title or 'series'}\t{self.xlabel}\t{s.get('ylabel', self.ylabel)}")
            out += [f"{a:.6g}\t{b:.6g}" for a, b in zip(s["x"], s["y"])]
        return "\n".join(out) + "\n"
