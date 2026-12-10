"""Files tab: a file with the same name at the destination → ask: Overwrite / Keep both / Skip / Cancel."""
import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6.QtWidgets import QApplication  # noqa: E402

from mol3d_bridge import remote_window as R  # noqa: E402


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def test_unique_name():
    assert R.unique_name("frag1.out", {"frag1.out"}) == "frag1_2.out"
    assert R.unique_name("frag1.out", {"frag1.out", "frag1_2.out"}) == "frag1_3.out"
    assert R.unique_name("h2o.molden.input", {"h2o.molden.input"}) == "h2o_2.molden.input"
    assert R.unique_name("folder", {"folder"}) == "folder_2"


class Stub:
    resolve_names = R.FileBrowser.resolve_names

    def __init__(self, have):
        self.have = have

    def _existing(self, side, folder):
        return set(self.have)


def test_ask_only_for_existing_names(app, monkeypatch):
    asked = []
    answers = iter([("both", False), ("over", False)])
    monkeypatch.setattr(R.ConflictDialog, "ask", staticmethod(lambda p, n, f, left: (asked.append((n, left)),
                                                                                       next(answers))[1]))
    plan = Stub({"a.out", "b.out"}).resolve_names(["/x/a.out", "/x/b.out", "/x/c.out"], "/dst", "remote")
    assert plan == [("/x/a.out", "a_2.out"), ("/x/b.out", None), ("/x/c.out", None)]
    assert asked == [("a.out", 1), ("b.out", 0)]


def test_same_answer_for_all_and_skip_and_cancel(app, monkeypatch):
    calls = []
    monkeypatch.setattr(R.ConflictDialog, "ask", staticmethod(lambda *a: (calls.append(a), ("skip", True))[1]))
    plan = Stub({"a.out", "b.out"}).resolve_names([r"C:\\data\\a.out", r"C:\\data\\b.out"], "/dst", "remote")
    assert plan == [] and len(calls) == 1                     # asked once, skipped both
    monkeypatch.setattr(R.ConflictDialog, "ask", staticmethod(lambda *a: None))
    assert Stub({"a.out"}).resolve_names(["/x/a.out"], "/dst", "local") is None


def test_no_question_without_clash(app, monkeypatch):
    monkeypatch.setattr(R.ConflictDialog, "ask", staticmethod(lambda *a: pytest.fail("asked")))
    assert Stub(set()).resolve_names(["/x/a.out"], "/d", "remote") == [("/x/a.out", None)]
