"""Remembered cluster passwords, kept by the operating system – never as plain text.

Windows: encrypted with DPAPI for the logged-in Windows user (only that user on this PC can decrypt it), stored in
Mol3D Bridge's settings. macOS / Linux: the system keychain through the `keyring` package (Keychain, GNOME Keyring,
KWallet). Where neither is available, nothing can be remembered and the tick box is greyed out."""
from __future__ import annotations

import base64
import os
import re

SERVICE = "Mol3D Bridge cluster"


def _settings():
    from PySide6.QtCore import QSettings
    return QSettings("Mol3DBridge", "Mol3DBridge")


# ----------------------------------------------------------------------------- Windows DPAPI
def _dpapi(data: bytes, protect: bool) -> bytes:
    import ctypes
    from ctypes import wintypes

    class BLOB(ctypes.Structure):
        _fields_ = [("cbData", wintypes.DWORD), ("pbData", ctypes.POINTER(ctypes.c_char))]

    buf = ctypes.create_string_buffer(data, len(data))
    src = BLOB(len(data), ctypes.cast(buf, ctypes.POINTER(ctypes.c_char)))
    out = BLOB()
    crypt = ctypes.windll.crypt32
    fn = crypt.CryptProtectData if protect else crypt.CryptUnprotectData
    entropy_s = ctypes.create_string_buffer(SERVICE.encode())
    entropy = BLOB(len(SERVICE), ctypes.cast(entropy_s, ctypes.POINTER(ctypes.c_char)))
    ok = fn(ctypes.byref(src), None, ctypes.byref(entropy), None, None, 0x1, ctypes.byref(out))  # 0x1: no UI
    if not ok:
        raise OSError("DPAPI failed")
    try:
        return ctypes.string_at(out.pbData, out.cbData)
    finally:
        ctypes.windll.kernel32.LocalFree(out.pbData)


def _keyring():
    try:
        import keyring
        from keyring.backends import fail
        kr = keyring.get_keyring()
        if isinstance(kr, fail.Keyring) or getattr(kr, "priority", 1) <= 0:
            return None
        return keyring
    except Exception:  # noqa: BLE001
        return None


def available() -> bool:
    return os.name == "nt" or _keyring() is not None


def where() -> str:
    if os.name == "nt":
        return "encrypted for your Windows account"
    if _keyring() is not None:
        return "in the system keychain"
    return ""


def _key(account):
    return "cluster/passwords/" + re.sub(r"[^A-Za-z0-9@._:+-]", "_", account)


def _names():
    v = _settings().value("cluster/remembered", "") or ""
    return [x for x in v.split("\n") if x]


def _set_names(names):
    _settings().setValue("cluster/remembered", "\n".join(sorted(set(names))))


def get(account: str) -> str | None:
    try:
        if os.name == "nt":
            v = _settings().value(_key(account), "")
            return _dpapi(base64.b64decode(v), False).decode("utf-8") if v else None
        kr = _keyring()
        return kr.get_password(SERVICE, account) if kr else None
    except Exception:  # noqa: BLE001
        return None


def put(account: str, secret: str) -> bool:
    try:
        if os.name == "nt":
            _settings().setValue(_key(account), base64.b64encode(_dpapi(secret.encode("utf-8"), True)).decode())
        else:
            kr = _keyring()
            if not kr:
                return False
            kr.set_password(SERVICE, account, secret)
        _set_names(_names() + [account])
        return True
    except Exception:  # noqa: BLE001
        return False


def forget(account: str) -> None:
    try:
        if os.name == "nt":
            _settings().remove(_key(account))
        else:
            kr = _keyring()
            if kr and kr.get_password(SERVICE, account) is not None:
                kr.delete_password(SERVICE, account)
    except Exception:  # noqa: BLE001
        pass
    _set_names([n for n in _names() if n != account])


def accounts() -> list[str]:
    """Logins with a remembered password / passphrase (names only)."""
    return _names()


def forget_all() -> int:
    names = accounts()
    for a in names:
        forget(a)
    return len(names)


def is_password_prompt(prompt: str) -> bool:
    """A password (or key passphrase) question – not a Duo passcode / option choice."""
    p = prompt.lower()
    if re.search(r"passcode|option|duo|push|\(1-\d\)|verification|token|otp|one.time", p):
        return False
    return bool(re.search(r"password|passphrase|passwort|kennwort", p))
