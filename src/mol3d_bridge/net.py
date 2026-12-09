"""
Downloads that work on any network.

Python's own certificate check fails on many PCs ("CERTIFICATE_VERIFY_FAILED: unable to get local
issuer certificate"): virus scanners and company/university networks re-sign HTTPS traffic with a
certificate that only Windows knows, and Python does not fetch missing intermediate certificates.
pip avoids this by asking the operating system to check certificates (the `truststore` package);
we do the same, with certifi and Python's default as fallbacks. Verification is never switched off.
"""
from __future__ import annotations

import ssl
import urllib.request


def ssl_context() -> ssl.SSLContext:
    try:
        import truststore  # Windows / macOS / Linux certificate store, like pip
        return truststore.SSLContext(ssl.PROTOCOL_TLS_CLIENT)
    except Exception:  # noqa: BLE001
        pass
    ctx = ssl.create_default_context()
    try:
        import certifi
        ctx.load_verify_locations(certifi.where())
    except Exception:  # noqa: BLE001
        pass
    return ctx


def urlopen(url: str, timeout: float = 60):
    req = urllib.request.Request(url, headers={"User-Agent": "Mol3D-Bridge"})
    try:
        return urllib.request.urlopen(req, timeout=timeout, context=ssl_context())
    except urllib.error.URLError as ex:
        if isinstance(getattr(ex, "reason", None), ssl.SSLError):
            raise RuntimeError(
                f"The secure connection to {url.split('/')[2]} could not be verified "
                f"({ex.reason}).\nA virus scanner or network filter is probably re-signing HTTPS "
                "traffic. Try another network, or download the file in your browser instead "
                "(see the README).") from ex
        raise


def download(url: str, dest: str, progress=None, cancel=None, label: str = "") -> str:
    """Download url to dest, reporting progress in 10 % steps."""
    with urlopen(url) as r, open(dest, "wb") as fh:
        total = int(r.headers.get("Content-Length") or 0)
        got, last = 0, -10
        while True:
            if cancel is not None and cancel.is_set():
                from .core import Cancelled
                raise Cancelled()
            chunk = r.read(1 << 20)
            if not chunk:
                break
            fh.write(chunk)
            got += len(chunk)
            pct = int(got * 100 / total) if total else 0
            if progress and pct >= last + 10:
                last = pct
                progress(f"{label or 'Downloading'}… {pct} %")
    return dest


def read_text(url: str, timeout: float = 30) -> str:
    with urlopen(url, timeout) as r:
        return r.read().decode("utf-8", "replace")
