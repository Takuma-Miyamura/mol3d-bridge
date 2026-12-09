"""
Read SSH private keys the way people actually have them: OpenSSH files, PEM files, PuTTY .ppk
(versions 2 and 3), or the key text copied out of Termius – with or without a passphrase.
Returns paramiko keys. Uses only `cryptography` (already needed by paramiko).
"""
from __future__ import annotations

import base64
import hashlib
import hmac
import io
import struct


class KeyError_(ValueError):
    """Key could not be used; message is for the user."""


class NeedPassphrase(KeyError_):
    pass


class WrongPassphrase(KeyError_):
    pass


PUBLIC_PREFIXES = (b"ssh-rsa ", b"ssh-ed25519 ", b"ecdsa-sha2-", b"ssh-dss ", b"sk-ssh-", b"sk-ecdsa-")


def is_public(data: bytes) -> bool:
    d = data.strip()
    return d.startswith(PUBLIC_PREFIXES) or d.startswith(b"---- BEGIN SSH2 PUBLIC KEY")


def needs_passphrase(data: bytes) -> bool:
    try:
        _crypto_key(data, None)
        return False
    except NeedPassphrase:
        return True
    except KeyError_:
        return False


def load(data: bytes, passphrase: str | None = None):
    """→ paramiko PKey. Raises NeedPassphrase / WrongPassphrase / KeyError_."""
    return _to_paramiko(_crypto_key(data, passphrase))


def public_line(pkey) -> str:
    return f"{pkey.get_name()} {pkey.get_base64()}"


def fingerprint(pkey) -> str:
    return "SHA256:" + base64.b64encode(hashlib.sha256(pkey.asbytes()).digest()).decode().rstrip("=")


def public_matches(pkey, public_text: str) -> bool | None:
    """None if no public key was given; else whether it belongs to the private key."""
    p = public_text.strip().split()
    if len(p) < 2:
        return None
    return p[1] == pkey.get_base64()


# --------------------------------------------------------------------------------------
def _crypto_key(data: bytes, passphrase):
    from cryptography.hazmat.primitives import serialization as S
    text = data.replace(b"\r\n", b"\n").strip()
    pw = passphrase.encode("utf-8") if passphrase else None
    if not text:
        raise KeyError_("No key given.")
    if is_public(text):
        raise KeyError_("This is the PUBLIC key (it starts with 'ssh-…'). The connection needs the PRIVATE "
                        "key – the text that starts with '-----BEGIN … PRIVATE KEY-----' (in Termius: the "
                        "'Private key' field), or the file without '.pub'.")
    if text.startswith(b"PuTTY-User-Key-File-"):
        return _ppk(text.decode("utf-8", "replace"), passphrase)
    if b"BEGIN SSH2 ENCRYPTED PRIVATE KEY" in text:
        raise KeyError_("This key is in the old ssh.com format. Convert it to OpenSSH format with PuTTYgen "
                        "(Conversions ▸ Export OpenSSH key).")
    try:
        if b"BEGIN OPENSSH PRIVATE KEY" in text:
            return S.load_ssh_private_key(text, pw)
        if b"PRIVATE KEY-----" in text:
            return S.load_pem_private_key(text, pw)
    except TypeError as ex:                              # encrypted, no passphrase (or vice versa)
        if pw is None:
            raise NeedPassphrase("The key is protected by a passphrase.") from ex
        try:                                             # a passphrase was given but the key is not encrypted
            return (S.load_ssh_private_key if b"OPENSSH" in text else S.load_pem_private_key)(text, None)
        except Exception:  # noqa: BLE001
            raise KeyError_(f"The key could not be read: {ex}") from ex
    except ValueError as ex:
        if pw is not None:
            raise WrongPassphrase("Wrong passphrase for this key.") from ex
        raise KeyError_(f"The key could not be read ({ex}). Copy the whole text including the "
                        "-----BEGIN and -----END lines.") from ex
    except Exception as ex:  # noqa: BLE001  (e.g. unsupported algorithm)
        raise KeyError_(f"The key could not be read: {ex}") from ex
    raise KeyError_("This does not look like an SSH private key. It should start with "
                    "'-----BEGIN OPENSSH PRIVATE KEY-----' (or '-----BEGIN RSA PRIVATE KEY-----', or "
                    "'PuTTY-User-Key-File-' for a .ppk file).")


def _to_paramiko(k):
    import paramiko
    from cryptography.hazmat.primitives import serialization as S
    from cryptography.hazmat.primitives.asymmetric import ec, ed25519, rsa
    if isinstance(k, rsa.RSAPrivateKey):
        return paramiko.RSAKey(key=k)
    text = k.private_bytes(S.Encoding.PEM, S.PrivateFormat.OpenSSH, S.NoEncryption()).decode()
    if isinstance(k, ed25519.Ed25519PrivateKey):
        return paramiko.Ed25519Key(file_obj=io.StringIO(text))
    if isinstance(k, ec.EllipticCurvePrivateKey):
        return paramiko.ECDSAKey(file_obj=io.StringIO(text))
    raise KeyError_(f"Keys of type {type(k).__name__} are not supported – use an Ed25519, RSA or ECDSA key.")


# --------------------------------------------------------------------------------------
# PuTTY .ppk (format documented in the PuTTY manual, appendix C)
# --------------------------------------------------------------------------------------
def _ssh_string(b: bytes) -> bytes:
    return struct.pack(">I", len(b)) + b


class _Reader:
    def __init__(self, b):
        self.b, self.i = b, 0

    def string(self):
        n = struct.unpack(">I", self.b[self.i:self.i + 4])[0]
        self.i += 4
        s = self.b[self.i:self.i + n]
        if len(s) != n:
            raise KeyError_("The .ppk file is damaged.")
        self.i += n
        return s

    def mpint(self):
        return int.from_bytes(self.string(), "big", signed=True)


def _ppk(text: str, passphrase):
    from cryptography.hazmat.primitives.asymmetric import ec, ed25519, rsa
    from cryptography.hazmat.primitives.ciphers import Cipher, algorithms, modes

    lines = text.splitlines()
    head = {}
    blobs = {}
    i = 0
    while i < len(lines):
        if ":" not in lines[i]:
            i += 1
            continue
        k, v = lines[i].split(":", 1)
        k, v = k.strip(), v.strip()
        if k in ("Public-Lines", "Private-Lines"):
            n = int(v)
            blobs[k] = base64.b64decode("".join(x.strip() for x in lines[i + 1:i + 1 + n]))
            i += 1 + n
            continue
        head[k] = v
        i += 1
    ver = next((k.rsplit("-", 1)[1] for k in head if k.startswith("PuTTY-User-Key-File-")), None)
    if ver not in ("2", "3"):
        raise KeyError_("Unsupported PuTTY key file version – save it again with a current PuTTYgen.")
    alg = head[f"PuTTY-User-Key-File-{ver}"]
    enc = head.get("Encryption", "none")
    comment = head.get("Comment", "")
    pub, priv = blobs.get("Public-Lines", b""), blobs.get("Private-Lines", b"")
    if enc not in ("none", "aes256-cbc"):
        raise KeyError_(f"Unsupported .ppk encryption '{enc}'.")
    if enc != "none" and not passphrase:
        raise NeedPassphrase("The key is protected by a passphrase.")
    pw = (passphrase or "").encode("utf-8") if enc != "none" else b""

    if ver == "3":
        if enc != "none":
            kd = head.get("Key-Derivation", "Argon2id")
            if kd != "Argon2id":
                raise KeyError_(f"This .ppk uses {kd}; save it again in PuTTYgen with Argon2id "
                                "(Key ▸ Parameters for saving key files).")
            from cryptography.hazmat.primitives.kdf.argon2 import Argon2id
            out = Argon2id(salt=bytes.fromhex(head["Argon2-Salt"]), length=80,
                           iterations=int(head["Argon2-Passes"]), lanes=int(head["Argon2-Parallelism"]),
                           memory_cost=int(head["Argon2-Memory"])).derive(pw)
            ckey, iv, mkey = out[:32], out[32:48], out[48:80]
        else:
            ckey = iv = None
            mkey = b""
        digest = hashlib.sha256
    else:
        if enc != "none":
            ckey = (hashlib.sha1(b"\0\0\0\0" + pw).digest() + hashlib.sha1(b"\0\0\0\1" + pw).digest())[:32]
            iv = b"\0" * 16
        else:
            ckey = iv = None
        mkey = hashlib.sha1(b"putty-private-key-file-mac-key" + pw).digest()
        digest = hashlib.sha1

    if ckey is not None:
        if len(priv) % 16:
            raise KeyError_("The .ppk file is damaged.")
        d = Cipher(algorithms.AES(ckey), modes.CBC(iv)).decryptor()
        priv = d.update(priv) + d.finalize()
    macdata = b"".join(_ssh_string(x) for x in (alg.encode(), enc.encode(), comment.encode("utf-8"), pub, priv))
    mac = hmac.new(mkey, macdata, digest).hexdigest()
    if not hmac.compare_digest(mac, head.get("Private-MAC", "").lower()):
        if enc != "none":
            raise WrongPassphrase("Wrong passphrase for this key.")
        raise KeyError_("The .ppk file is damaged (checksum does not match).")

    P, Q = _Reader(pub), _Reader(priv)
    if P.string().decode() != alg:
        raise KeyError_("The .ppk file is damaged.")
    if alg == "ssh-ed25519":
        return ed25519.Ed25519PrivateKey.from_private_bytes(Q.string()[:32])
    if alg == "ssh-rsa":
        e, n = P.mpint(), P.mpint()
        dd, p, q, iqmp = Q.mpint(), Q.mpint(), Q.mpint(), Q.mpint()
        pn = rsa.RSAPublicNumbers(e, n)
        return rsa.RSAPrivateNumbers(p, q, dd, dd % (p - 1), dd % (q - 1), iqmp, pn).private_key()
    if alg.startswith("ecdsa-sha2-nistp"):
        curve = {"nistp256": ec.SECP256R1(), "nistp384": ec.SECP384R1(), "nistp521": ec.SECP521R1()}[alg[11:]]
        return ec.derive_private_key(Q.mpint(), curve)
    raise KeyError_(f"Keys of type {alg} are not supported – use an Ed25519, RSA or ECDSA key.")
