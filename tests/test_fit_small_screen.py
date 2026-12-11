"""Windows fit on small laptop screens: shrunk onto the screen, scrolling when the content is taller."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6.QtWidgets import (QApplication, QDialog, QDialogButtonBox, QPushButton,  # noqa: E402
                               QVBoxLayout)

from mol3d_bridge import fit  # noqa: E402


def test_tall_dialog_becomes_scrollable_and_keeps_its_buttons():
    app = QApplication.instance() or QApplication([])
    d = QDialog()
    v = QVBoxLayout(d)
    for i in range(80):
        v.addWidget(QPushButton(f"row {i}"))
    bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
    v.addWidget(bb)
    d.resize(500, 5000)
    fit.fit(d)
    av = fit.available(d)
    assert d.height() <= av.height() and getattr(d, "_mol3d_scrolled", False)
    assert bb.window() is d and bb.parentWidget().parentWidget() is d       # buttons outside the scroll area
    assert len(d.findChildren(QPushButton)) >= 80
    app.processEvents()
