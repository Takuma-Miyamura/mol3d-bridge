"""Publication pictures of a 3D view: cropped to the molecule, any size / DPI, PNG / TIFF / SVG / PDF."""
from __future__ import annotations

import math
import os

from PySide6.QtCore import QMarginsF, QPointF, QRectF, QSize, QSizeF, Qt
from PySide6.QtGui import (QColor, QFont, QGuiApplication, QImage, QLinearGradient, QPageLayout, QPageSize,
                           QPainter, QPdfWriter, QPen, QPixmap)
from PySide6.QtWidgets import (QCheckBox, QComboBox, QDialog, QDialogButtonBox, QDoubleSpinBox, QFileDialog,
                               QFormLayout, QHBoxLayout, QLabel, QSpinBox, QVBoxLayout)

CM_PER_INCH = 2.54
PRESETS = [("Single column (8.5 cm)", 8.5), ("1.5 column (12 cm)", 12.0), ("Double column (17.5 cm)", 17.5),
           ("Slide (25 cm)", 25.0), ("TOC graphic (8.25 cm)", 8.25)]


def _options(view, bg=True, outline=True, fog=False, labels=True, orders=True):
    return {"bg": QColor(255, 255, 255) if bg else None, "outline": outline, "fog": fog, "labels": labels,
            "orders": orders}


def crop_box(view, ex, margin=0.06):
    """Bounding box (widget coordinates) of what is drawn, plus room for the color bar."""
    if view.mol is None:
        raise ValueError("There is no structure to draw.")
    W, H = max(view.width(), 200), max(view.height(), 200)
    img = QImage(8, 8, QImage.Format_ARGB32_Premultiplied)    # dry run to get the screen coordinates
    p = QPainter(img)
    view._paint(p, W, H, None)
    p.end()
    sx, sy, _, s = view._screen
    xs0, xs1, ys0, ys1 = [], [], [], []
    syms = [a.GetSymbol() for a in view.mol.GetAtoms()]
    for a in range(len(syms)):
        if not view.visible(a):
            continue
        r = max(view.atom_radius(syms[a]) * s, 0.14 * s) + (0.06 * s if ex.get("outline") else 0)
        if ex.get("labels", True) and view.labels != "none":
            r = max(r, 0.35 * s)
        xs0.append(sx[a] - r)
        xs1.append(sx[a] + r)
        ys0.append(sy[a] - r)
        ys1.append(sy[a] + r)
    for sf in view.surfaces:                       # isosurfaces may reach beyond the atoms
        T = sf["tris"]
        if len(T):
            pv = (T.reshape(-1, 3) - view.center) @ view.R.T
            cx = sx[0] - ((view.positions()[0] - view.center) @ view.R.T)[0] * s
            cy = sy[0] + ((view.positions()[0] - view.center) @ view.R.T)[1] * s
            px, py = cx + pv[:, 0] * s, cy - pv[:, 1] * s
            xs0.append(float(px.min()))
            xs1.append(float(px.max()))
            ys0.append(float(py.min()))
            ys1.append(float(py.max()))
    box = QRectF(QPointF(min(xs0), min(ys0)), QPointF(max(xs1), max(ys1)))
    m = margin * max(box.width(), box.height())
    box = box.adjusted(-m, -m, m, m)
    if view.legend:
        box.setHeight(box.height() + 0.22 * box.width())
    return box, (W, H)


def paint(view, p, target: QRectF, ex):
    """Paint the cropped view into target (device coordinates of painter p)."""
    box, (W, H) = crop_box(view, ex)
    k = min(target.width() / box.width(), target.height() / box.height())
    p.save()
    if ex.get("bg") is not None:
        p.fillRect(target, ex["bg"])
    p.translate(target.x() + (target.width() - box.width() * k) / 2,
                target.y() + (target.height() - box.height() * k) / 2)
    p.scale(k, k)
    p.translate(-box.x(), -box.y())
    view._paint(p, W, H, dict(ex, box=box))
    if view.legend:
        _legend(p, view.legend, box)
    p.restore()


def _legend(p, legend, box):
    lo, hi, title = legend[:3]
    cmap = legend[3] if len(legend) > 3 else None
    from . import strain
    w = box.width()
    bar = QRectF(box.x() + 0.15 * w, box.bottom() - 0.15 * w, 0.70 * w, 0.035 * w)
    g = QLinearGradient(bar.topLeft(), bar.topRight())
    for k in range(11):
        g.setColorAt(k / 10, QColor.fromRgbF(*strain.cmap_rgb(k / 10, cmap)))
    p.setPen(QPen(QColor(40, 40, 40), 0.003 * w))
    p.setBrush(g)
    p.drawRect(bar)
    f = QFont("Arial")
    f.setPixelSize(max(1, int(0.032 * w)))
    p.setFont(f)
    p.setPen(QColor(20, 20, 20))
    th = 0.05 * w
    p.drawText(QRectF(bar.x() - 0.15 * w, bar.bottom() + 0.008 * w, 0.30 * w, th), Qt.AlignHCenter | Qt.AlignTop,
               f"{lo:.2f}")
    p.drawText(QRectF(bar.right() - 0.15 * w, bar.bottom() + 0.008 * w, 0.30 * w, th), Qt.AlignHCenter | Qt.AlignTop,
               f"{hi:.2f}")
    p.drawText(QRectF(bar.x(), bar.y() - th - 0.006 * w, bar.width(), th), Qt.AlignHCenter | Qt.AlignBottom, title)


def size_px(view, ex, width_cm, dpi):
    box, _ = crop_box(view, ex)
    w = max(16, int(round(width_cm / CM_PER_INCH * dpi)))
    return w, max(16, int(round(w * box.height() / box.width())))


def image(view, ex, width_px, height_px=None):
    box, _ = crop_box(view, ex)
    h = height_px or max(16, int(round(width_px * box.height() / box.width())))
    img = QImage(width_px, h, QImage.Format_ARGB32_Premultiplied)
    img.fill(Qt.transparent)
    p = QPainter(img)
    paint(view, p, QRectF(0, 0, width_px, h), ex)
    p.end()
    return img


def save(view, path, ex, width_cm=8.5, dpi=600):
    ext = os.path.splitext(path)[1].lower()
    box, _ = crop_box(view, ex)
    h_cm = width_cm * box.height() / box.width()
    if ext in (".svg", ".pdf") and not view.surfaces:
        ex = dict(ex, vector=True)                 # true vector drawing (atoms and bonds as shapes)
    if ext == ".svg":
        from PySide6.QtSvg import QSvgGenerator
        g = QSvgGenerator()
        g.setFileName(path)
        g.setResolution(int(dpi))
        w, h = size_px(view, ex, width_cm, dpi)
        g.setSize(QSize(w, h))
        g.setViewBox(QRectF(0, 0, w, h))
        g.setTitle("Mol3D Bridge")
        p = QPainter(g)
        paint(view, p, QRectF(0, 0, w, h), ex)
        p.end()
    elif ext == ".pdf":
        pw = QPdfWriter(path)
        pw.setResolution(int(dpi))
        pw.setPageLayout(QPageLayout(QPageSize(QSizeF(width_cm * 10, h_cm * 10), QPageSize.Millimeter),
                                     QPageLayout.Portrait, QMarginsF(0, 0, 0, 0)))
        pw.setCreator("Mol3D Bridge")
        p = QPainter(pw)
        r = pw.pageLayout().paintRectPixels(int(dpi))
        paint(view, p, QRectF(r), ex)
        p.end()
    else:
        w, h = size_px(view, ex, width_cm, dpi)
        img = image(view, ex, w, h)
        if ext in (".jpg", ".jpeg", ".bmp") or ex.get("bg") is not None:
            flat = QImage(img.size(), QImage.Format_RGB32)
            flat.fill(ex.get("bg") or QColor(255, 255, 255))
            q = QPainter(flat)
            q.drawImage(0, 0, img)
            q.end()
            img = flat
        dpm = int(round(dpi / 0.0254))
        img.setDotsPerMeterX(dpm)
        img.setDotsPerMeterY(dpm)
        if not img.save(path, None, 100 if ext in (".jpg", ".jpeg") else -1):
            raise OSError(f"Could not write {path} (format not available?)")
    return path


def copy(view, ex, width_cm=12.0, dpi=300):
    w, h = size_px(view, ex, width_cm, dpi)
    img = image(view, ex, w, h)
    dpm = int(round(dpi / 0.0254))
    img.setDotsPerMeterX(dpm)
    img.setDotsPerMeterY(dpm)
    QGuiApplication.clipboard().setImage(img)
    return w, h


class PictureDialog(QDialog):
    """Save / copy a publication picture of a 3D view."""

    def __init__(self, parent, view, settings=None, name="molecule"):
        super().__init__(parent)
        self.view, self.st, self.name = view, settings, name
        self.setWindowTitle("Save picture")
        lay = QHBoxLayout(self)
        left = QVBoxLayout()
        form = QFormLayout()
        g = (lambda k, d, t=str: self.st.value("picture/" + k, d, type=t)) if self.st else (lambda k, d, t=str: d)
        self.preset = QComboBox()
        self.preset.addItems([p for p, _ in PRESETS] + ["Custom"])
        self.width = QDoubleSpinBox()
        self.width.setRange(1.0, 100.0)
        self.width.setDecimals(2)
        self.width.setSuffix(" cm")
        self.width.setValue(g("width", 8.5, float))
        self.dpi = QSpinBox()
        self.dpi.setRange(72, 2400)
        self.dpi.setSingleStep(100)
        self.dpi.setValue(g("dpi", 600, int))
        self.fmt = QComboBox()
        self.fmt.addItems(["PNG (pixels)", "TIFF (pixels)", "SVG (vector)", "PDF (vector)"])
        self.fmt.setCurrentIndex(g("fmt", 0, int))
        self.bg = QComboBox()
        self.bg.addItems(["White", "Transparent"])
        self.bg.setCurrentIndex(g("bg", 0, int))
        self.outline = QCheckBox("Black outlines (CYLview-like)")
        self.outline.setChecked(g("outline", True, bool))
        self.fog = QCheckBox("Depth fog (far atoms paler)")
        self.fog.setChecked(g("fog", False, bool))
        self.labels = QCheckBox("Atom labels as shown on screen")
        self.labels.setChecked(g("labels", False, bool))
        self.orders = QCheckBox("Double / triple bonds (off: one cylinder per bond, like CYLview)")
        self.orders.setChecked(g("orders", True, bool))
        form.addRow("Size", self.preset)
        form.addRow("Width", self.width)
        form.addRow("Resolution", self.dpi)
        form.addRow("Format", self.fmt)
        form.addRow("Background", self.bg)
        left.addLayout(form)
        for w in (self.outline, self.orders, self.fog, self.labels):
            left.addWidget(w)
        self.info = QLabel()
        self.info.setStyleSheet("color: gray")
        self.info.setWordWrap(True)
        left.addWidget(self.info)
        hint = QLabel("The picture shows the molecule exactly as oriented in the window, cropped to it. "
                      "Journals usually ask for ≥ 600 dpi for line art; SVG / PDF stay sharp at any size.")
        hint.setWordWrap(True)
        hint.setStyleSheet("color: gray")
        left.addWidget(hint)
        left.addStretch(1)
        bb = QDialogButtonBox()
        self.b_save = bb.addButton("Save…", QDialogButtonBox.AcceptRole)
        self.b_copy = bb.addButton("Copy to clipboard", QDialogButtonBox.ActionRole)
        bb.addButton(QDialogButtonBox.Close)
        self.b_save.clicked.connect(self.do_save)
        self.b_copy.clicked.connect(self.do_copy)
        bb.rejected.connect(self.reject)
        left.addWidget(bb)
        lay.addLayout(left)
        self.prev = QLabel()
        self.prev.setMinimumSize(360, 300)
        self.prev.setAlignment(Qt.AlignCenter)
        self.prev.setStyleSheet("background: qlineargradient(x1:0,y1:0,x2:1,y2:1, stop:0 #d8d8d8, stop:1 #f2f2f2);"
                                "border: 1px solid #bbb")
        lay.addWidget(self.prev, 1)
        for w in (self.width, self.dpi):
            w.valueChanged.connect(lambda _: self._changed())
        for w in (self.fmt, self.bg):
            w.currentIndexChanged.connect(lambda _: self._changed())
        for w in (self.outline, self.orders, self.fog, self.labels):
            w.toggled.connect(lambda _: self._changed())
        self.preset.currentIndexChanged.connect(self._preset)
        self._sync_preset()
        self._changed()
        self.resize(820, 440)

    def ex(self):
        return _options(self.view, self.bg.currentIndex() == 0, self.outline.isChecked(), self.fog.isChecked(),
                        self.labels.isChecked(), self.orders.isChecked())

    def _preset(self, i):
        if i < len(PRESETS):
            self.width.blockSignals(True)
            self.width.setValue(PRESETS[i][1])
            self.width.blockSignals(False)
            self._changed()

    def _sync_preset(self):
        i = next((k for k, (_, w) in enumerate(PRESETS) if math.isclose(w, self.width.value())), len(PRESETS))
        self.preset.blockSignals(True)
        self.preset.setCurrentIndex(i)
        self.preset.blockSignals(False)

    def _changed(self):
        self._sync_preset()
        vector = self.fmt.currentIndex() >= 2
        self.dpi.setEnabled(not vector)
        ex = self.ex()
        w, h = size_px(self.view, ex, self.width.value(), self.dpi.value())
        hcm = self.width.value() * h / w
        self.info.setText(f"{self.width.value():.2f} × {hcm:.2f} cm" +
                          ("" if vector else f"  ·  {w} × {h} pixels at {self.dpi.value()} dpi"))
        pw, ph = max(200, self.prev.width() - 20), max(160, self.prev.height() - 20)
        fit = min(pw, ph * w / h)                   # whole picture inside the preview
        img = image(self.view, ex, int(fit * 2))
        pix = QPixmap.fromImage(img)
        pix.setDevicePixelRatio(2)
        self.prev.setPixmap(pix)
        if self.st:
            for k, v in (("width", self.width.value()), ("dpi", self.dpi.value()), ("fmt", self.fmt.currentIndex()),
                         ("bg", self.bg.currentIndex()), ("outline", self.outline.isChecked()),
                         ("fog", self.fog.isChecked()), ("labels", self.labels.isChecked()),
                         ("orders", self.orders.isChecked())):
                self.st.setValue("picture/" + k, v)

    def resizeEvent(self, e):
        super().resizeEvent(e)
        if hasattr(self, "info"):
            self._changed()

    def do_save(self):
        ext = [".png", ".tif", ".svg", ".pdf"][self.fmt.currentIndex()]
        last = self.st.value("lastdir", os.path.expanduser("~")) if self.st else os.path.expanduser("~")
        path, _ = QFileDialog.getSaveFileName(self, "Save picture", os.path.join(last, self.name + ext),
                                              f"{self.fmt.currentText()} (*{ext})")
        if not path:
            return
        if not path.lower().endswith(ext) and not (ext == ".tif" and path.lower().endswith(".tiff")):
            path += ext
        try:
            save(self.view, path, self.ex(), self.width.value(), self.dpi.value())
        except Exception as ex:  # noqa: BLE001
            from PySide6.QtWidgets import QMessageBox
            return QMessageBox.warning(self, "Save picture", str(ex))
        if self.st:
            self.st.setValue("lastdir", os.path.dirname(path))
        self.info.setText(f"Saved {os.path.basename(path)}")

    def do_copy(self):
        w, h = copy(self.view, self.ex(), self.width.value(), min(self.dpi.value(), 600))
        self.info.setText(f"Copied ({w} × {h} pixels) – paste it into PowerPoint, Word or ChemDraw.")


def picture_dialog(parent, view, settings=None, name="molecule"):
    if view.mol is None:
        return
    PictureDialog(parent, view, settings, name).exec()
