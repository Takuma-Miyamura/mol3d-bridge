"""Long file reads without a frozen ("Not responding") window: the work runs in a background thread while a small
window shows a progress bar, the elapsed time and – for big files – that it takes a while."""
from __future__ import annotations

import os
import threading
import time

from PySide6.QtCore import QEventLoop, Qt, QTimer
from PySide6.QtWidgets import QApplication, QProgressDialog

BIG = 50 * 1024 ** 2            # from here on: the waiting window (smaller files read fast enough)
HUGE = 300 * 1024 ** 2          # from here on: an explicit "this takes a while" note


def size_text(n):
    return f"{n / 1024 ** 3:.1f} GB" if n >= 1024 ** 3 else f"{n / 1024 ** 2:.0f} MB"


def run(parent, path, fn, what="Reading"):
    """Run fn(progress) for the file at path. progress(fraction) may be called from fn (any thread) for a real
    progress bar; otherwise the bar runs without a percentage. Returns fn's result, or re-raises its error.
    Small files: fn runs directly."""
    try:
        size = os.path.getsize(path)
    except OSError:
        size = 0
    if size < BIG or QApplication.instance() is None:
        return fn(None)
    name = os.path.basename(path)
    note = ""
    if size >= HUGE:
        note = (f"\n\nThis is a big file ({size_text(size)}) – reading it can take a minute or two.\n"
                "Mol3D Bridge is working; please wait.")
    dlg = QProgressDialog(f"{what} {name} ({size_text(size)})…{note}", None, 0, 0, parent)
    dlg.setWindowTitle("Please wait")
    dlg.setWindowModality(Qt.WindowModal)
    dlg.setMinimumDuration(0)
    dlg.setMinimumWidth(420)
    dlg.setAutoClose(False)
    dlg.setAutoReset(False)
    box = {"done": False, "res": None, "err": None, "frac": None}

    def prog(f):
        box["frac"] = max(0.0, min(1.0, float(f)))

    def work():
        try:
            box["res"] = fn(prog)
        except BaseException as ex:  # noqa: BLE001
            box["err"] = ex
        box["done"] = True

    t0 = time.monotonic()
    th = threading.Thread(target=work, daemon=True)
    th.start()
    loop = QEventLoop()
    timer = QTimer()

    def tick():
        if box["frac"] is not None:
            if dlg.maximum() == 0:
                dlg.setRange(0, 1000)
            dlg.setValue(int(1000 * box["frac"]))
        dlg.setLabelText(f"{what} {name} ({size_text(size)})… {time.monotonic() - t0:.0f} s{note}")
        if box["done"]:
            loop.quit()

    timer.timeout.connect(tick)
    timer.start(150)
    dlg.show()
    loop.exec()
    timer.stop()
    dlg.close()
    dlg.deleteLater()
    if box["err"] is not None:
        raise box["err"]
    return box["res"]
