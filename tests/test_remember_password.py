"""'Remember password' at the cluster login: password → Duo, against a small local SSH server."""
import socket
import threading

import paramiko
import pytest

from mol3d_bridge import cluster as C
from mol3d_bridge import passwords

PW = "s3cret!"


class Server(paramiko.ServerInterface):
    def __init__(self):
        self.stage = 0

    def get_allowed_auths(self, u):
        return "keyboard-interactive"

    def check_auth_interactive(self, u, sub):
        q = paramiko.InteractiveQuery("", "")
        q.add_prompt("Password: ", False)
        return q

    def check_auth_interactive_response(self, responses):
        if self.stage == 0:
            if responses[0] != PW:
                return paramiko.AUTH_FAILED
            self.stage = 1
            q = paramiko.InteractiveQuery("Duo two-factor login", "1. Duo Push\n")
            q.add_prompt("Passcode or option (1-1): ", True)
            return q
        return paramiko.AUTH_SUCCESSFUL if responses[0] == "1" else paramiko.AUTH_FAILED


@pytest.fixture
def server():
    hk = paramiko.RSAKey.generate(1024)
    ls = socket.socket()
    ls.bind(("127.0.0.1", 0))
    ls.listen(5)
    stop = []

    def serve():
        while not stop:
            try:
                c, _ = ls.accept()
            except OSError:
                return
            t = paramiko.Transport(c)
            t.add_server_key(hk)
            t.start_server(server=Server())

    threading.Thread(target=serve, daemon=True).start()
    yield ls.getsockname()[1]
    stop.append(1)
    ls.close()


@pytest.fixture
def store(monkeypatch):
    d = {}
    monkeypatch.setattr(passwords, "available", lambda: True)
    monkeypatch.setattr(passwords, "get", lambda a: d.get(a))
    monkeypatch.setattr(passwords, "put", lambda a, s: d.__setitem__(a, s) or True)
    monkeypatch.setattr(passwords, "forget", lambda a: d.pop(a, None))
    return d


def _login(port, tmp_path, answers):
    asked = []

    def ask(title, prompt, secret, remember=None):
        asked.append((prompt.splitlines()[-1], remember))
        a = answers.pop(0)
        return a if remember is None else a

    b = C.SSHBackend("127.0.0.1", "me", port=port, ask=ask, confirm_host=lambda h, fp: True,
                     known_hosts=str(tmp_path / "kh"))
    b.close()
    return asked


def test_remember_then_reuse(server, store, tmp_path):
    asked = _login(server, tmp_path, [(PW, True), "1"])
    assert asked[0] == ("Password:", False) and asked[1][1] is None
    assert store == {"me@127.0.0.1": PW}
    asked = _login(server, tmp_path, ["1"])                  # password filled in, only Duo asked
    assert len(asked) == 1 and asked[0][0].startswith("Passcode")


def test_not_ticked_is_not_stored(server, store, tmp_path):
    _login(server, tmp_path, [(PW, False), "1"])
    assert store == {}


def test_wrong_remembered_password_is_removed(server, store, tmp_path):
    store["me@127.0.0.1"] = "old"
    with pytest.raises(C.ClusterError, match="remembered password"):
        _login(server, tmp_path, ["1"])
    assert store == {}


def test_prompt_kinds():
    assert passwords.is_password_prompt("Password: ")
    assert passwords.is_password_prompt("tmiyamur@ramses's password:")
    assert not passwords.is_password_prompt("Passcode or option (1-3): ")
