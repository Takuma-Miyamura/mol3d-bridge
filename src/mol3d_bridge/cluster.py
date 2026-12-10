"""
StrainViz on a SLURM cluster (e.g. RAMSES, Uni Köln) from Mol3D Bridge – no GUI code here.

The PC connects over SSH (key + the cluster's second factor such as Cisco Duo), copies files with
SFTP and runs sbatch / squeue / sacct / scancel. Jobs are recorded in <StrainViz>/.svui/jobs.json,
the same list the terminal interface svui uses, so both see the same jobs.
"""
from __future__ import annotations

import datetime
import json
import os
import posixpath
import re
import shlex
import socket
import stat
import subprocess
import threading
import time
from dataclasses import dataclass, field

import numpy as np

HARTREE_TO_KCAL = 627.509
NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._+-]*$")
ACTIVE = ("PENDING", "RUNNING", "SUBMITTED", "CONFIGURING", "COMPLETING")

DEFAULT_SETTINGS = {"theory": "M062X/6-31G(d)", "cores": "32", "memory": "150gb", "time": "3-00:00:00",
                    "partition": "", "account": "", "module": "chem/Gaussian", "engine": "Gaussian",
                    "orca_keywords": "r2SCAN-3c TightSCF", "orca_module": "chem/ORCA/6.0.1-gompi-2023b-avx2",
                    "orca_command": ""}

_LOG = {
    "proton": re.compile(r"\] (\S+) protons optimized"),
    "gauss": re.compile(r"\] (\S+) (?:Gaussian|ORCA) run done"),
    "failed": re.compile(r"\] (\S+) (proton optimization|energy calculation) failed"),
    "negative": re.compile(r"(\S+)\.out resulted in negative energies"),
    "total": re.compile(r"^(Total|Bond|Angle|Dihedral) strain is (\S+) kcal/mol"),
}


class ClusterError(RuntimeError):
    pass


# ======================================================================================
# backends: SSH (real cluster) and local (tests, or Mol3D Bridge running on the cluster itself)
# ======================================================================================
class LocalBackend:
    label = "this computer"

    def __init__(self, env=None):
        self.env = env
        self.user = (env or os.environ).get("USER", "")

    def run(self, cmd, timeout=60):
        p = subprocess.run(["bash", "-lc", cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                           universal_newlines=True, timeout=timeout, env=self.env)
        return p.returncode, p.stdout, p.stderr

    def home(self):
        return os.path.expanduser("~") if not self.env else self.env.get("HOME", os.path.expanduser("~"))

    def listdir(self, path):
        out = []
        for e in os.scandir(path):
            st = e.stat()
            out.append((e.name, e.is_dir(), st.st_mtime, st.st_size))
        return out

    def exists(self, path):
        return os.path.exists(path)

    def read_bytes(self, path, tail=None):
        with open(path, "rb") as fh:
            if tail:
                fh.seek(0, 2)
                fh.seek(max(0, fh.tell() - tail))
            return fh.read()

    def write_bytes(self, path, data):
        with open(path, "wb") as fh:
            fh.write(data)

    def mkdir(self, path):
        os.makedirs(path, exist_ok=True)

    def close(self):
        pass


class SSHBackend:
    """
    paramiko connection: public key (file or agent), then any keyboard-interactive prompts
    (Cisco Duo: "Passcode or option (1-3):") answered through `ask(title, prompt, secret) -> str|None`.
    Host keys: ~/.ssh/known_hosts plus Mol3D Bridge's own file; an unknown host is shown to the user
    (`confirm_host(host, fingerprint) -> bool`) before anything is sent.
    """

    def __init__(self, host, user, key_path="", port=22, ask=None, confirm_host=None,
                 known_hosts="", connect_timeout=20, log=None, key_data=None, passphrase=None):
        import paramiko
        self.paramiko = paramiko
        self.host, self.user, self.port = host, user, int(port or 22)
        self.label = f"{user}@{host}"
        self.ask = ask or (lambda title, prompt, secret: None)
        self.log = log or (lambda msg: None)
        self.lock = threading.RLock()
        self._sftp = None
        self.key_data, self.passphrase = key_data, passphrase
        self.closed_by_us = False
        audit(f"login to {self.label} started ({_caller()})")
        sock = socket.create_connection((host, self.port), timeout=connect_timeout)
        t = paramiko.Transport(sock)
        t.banner_timeout = connect_timeout
        t.auth_timeout = 180          # a Duo push can take a while to approve
        t.start_client(timeout=connect_timeout)
        self.transport = t
        try:
            self._check_host_key(t, known_hosts, confirm_host)
            self._authenticate(key_path)
        except BaseException as ex:
            t.close()
            audit(f"login to {self.label} not completed: {type(ex).__name__}: {str(ex)[:120]}")
            raise
        t.set_keepalive(30)
        audit(f"logged in to {self.label}")

    # ------------------------------------------------------------------ connection
    def _check_host_key(self, t, known_hosts, confirm_host):
        key = t.get_remote_server_key()
        hk = self.paramiko.HostKeys()
        for f in (os.path.expanduser("~/.ssh/known_hosts"), known_hosts):
            if f and os.path.isfile(f):
                try:
                    hk.load(f)
                except Exception:  # noqa: BLE001
                    pass
        names = [self.host] if self.port == 22 else [f"[{self.host}]:{self.port}"]
        for n in names:
            known = hk.lookup(n)
            if known and key.get_name() in known:
                if known[key.get_name()] == key:
                    return
                t.close()
                raise ClusterError(f"The host key of {self.host} has CHANGED. This can mean a man-in-the-middle "
                                   "attack – or that the cluster was reinstalled. Ask the cluster support before "
                                   "connecting; remove the old key from known_hosts only if they confirm it.")
        import base64
        import hashlib
        fp = "SHA256:" + base64.b64encode(hashlib.sha256(key.asbytes()).digest()).decode().rstrip("=")
        if confirm_host is None or not confirm_host(self.host, f"{key.get_name()} {fp}"):
            t.close()
            raise ClusterError("Connection cancelled: host key not accepted.")
        if known_hosts:
            os.makedirs(os.path.dirname(known_hosts), exist_ok=True)
            with open(known_hosts, "a") as fh:
                fh.write(f"{names[0]} {key.get_name()} {key.get_base64()}\n")

    def _load_key(self, key_path):
        """Private key from key_data (pasted text) or a file: OpenSSH, PEM, PuTTY .ppk."""
        from . import sshkeys
        if self.key_data:
            data, name = self.key_data, "your SSH key"
        else:
            path = key_path
            if path.lower().endswith(".pub") and os.path.isfile(path[:-4]):
                path = path[:-4]                       # the public key was chosen: use its private partner
            if not os.path.isfile(path):
                raise ClusterError(f"Key file not found: {key_path}")
            with open(path, "rb") as fh:
                data = fh.read()
            name = os.path.basename(path)
        from . import passwords
        pw = self.passphrase
        acct, used_saved, remember = f"key passphrase:{name}", False, None
        for attempt in range(5):
            try:
                k = sshkeys.load(data, pw)
                if remember is True and pw:
                    passwords.put(acct, pw)
                elif remember is False:
                    passwords.forget(acct)
                return k
            except sshkeys.NeedPassphrase:
                msg = f"Passphrase for {name}:"
            except sshkeys.WrongPassphrase:
                if attempt == 4:
                    break
                msg = f"Wrong passphrase – try again.\nPassphrase for {name}:"
            except sshkeys.KeyError_ as ex:
                raise ClusterError(str(ex)) from ex
            if attempt == 0 and pw is None:
                saved = passwords.get(acct)
                if saved is not None:
                    pw, used_saved = saved, True
                    continue
            if used_saved:
                passwords.forget(acct)              # the remembered passphrase no longer fits this key
                used_saved = False
                msg = "The remembered passphrase was not accepted.\n" + msg.split("\n")[-1]
            pw, remember = self._ask_secret("SSH key passphrase", msg, acct)
            if pw is None:
                raise ClusterError("Cancelled.")
        raise ClusterError("Wrong passphrase for the SSH key.")

    def _authenticate(self, key_path):
        t, pk = self.transport, self.paramiko
        keys = []
        if key_path or self.key_data:
            keys.append(self._load_key(os.path.expanduser(key_path or "")))
        try:
            keys += list(pk.Agent().get_keys())
        except Exception:  # noqa: BLE001
            pass
        allowed = None
        rejected = 0
        for k in keys:
            try:
                allowed = t.auth_publickey(self.user, k)
            except pk.BadAuthenticationType as ex:
                allowed = ex.allowed_types
                break
            except pk.AuthenticationException:
                rejected += 1
                continue
            if t.is_authenticated():
                return
            if allowed:      # partial success: a second factor follows
                break
        if not keys:
            try:
                t.auth_none(self.user)
            except pk.BadAuthenticationType as ex:
                allowed = ex.allowed_types
            except pk.AuthenticationException:
                pass
        if t.is_authenticated():
            return
        if allowed is not None and "keyboard-interactive" not in allowed:
            from . import sshkeys
            fp = f" ({sshkeys.fingerprint(keys[0])})" if keys else ""
            raise ClusterError(f"The cluster did not accept this SSH key{fp} for user '{self.user}'. "
                               "Check the user name, and that this key's PUBLIC key was registered for the "
                               f"cluster (it allows: {', '.join(allowed)}).")

        from . import passwords
        acct = f"{self.user}@{self.host}"
        pw = {"saved_used": False, "typed": None, "remember": None, "accepted": False}

        def handler(title, instructions, prompts):
            answers = []
            for text, echo in prompts:
                msg = "\n".join(x for x in (instructions.strip(), text.strip()) if x)
                if not echo and passwords.is_password_prompt(text or msg):
                    if not pw["saved_used"] and pw["typed"] is None:
                        saved = passwords.get(acct)
                        if saved is not None:           # remembered: answer without asking
                            pw["saved_used"] = True
                            self.log("using the remembered password")
                            answers.append(saved)
                            continue
                    elif pw["saved_used"] and pw["typed"] is None:
                        passwords.forget(acct)          # asked again: the remembered one was wrong
                        msg = "The remembered password was not accepted.\n" + msg
                    a, rem = self._ask_secret(title or "Password", msg, acct)
                    if a is None:
                        raise ClusterError("Login cancelled.")
                    pw["typed"], pw["remember"] = a, rem
                    answers.append(a)
                    continue
                if pw["saved_used"] or pw["typed"] is not None:
                    pw["accepted"] = True               # the next factor (Duo) came: password was right
                a = self.ask(title or "Second factor", msg, not echo)
                if a is None:
                    raise ClusterError("Login cancelled.")
                answers.append(a)
            return answers

        try:
            t.auth_interactive(self.user, handler)
            if t.is_authenticated():
                if pw["typed"] is not None and pw["remember"] is True:
                    passwords.put(acct, pw["typed"])
                elif pw["remember"] is False:
                    passwords.forget(acct)
        except pk.AuthenticationException as ex:
            if pw["saved_used"] and pw["typed"] is None and not pw["accepted"]:
                passwords.forget(acct)
                raise ClusterError("Login failed with the remembered password – it was removed. Connect again "
                                   "and type the password (tick Remember password to save the new one).") from ex
            if keys and rejected == len(keys):
                from . import sshkeys
                raise ClusterError(f"The cluster did not accept the SSH key ({sshkeys.fingerprint(keys[0])}) "
                                   f"for user '{self.user}'. Check the user name, and that the PUBLIC part of "
                                   "this key is the one registered for the cluster.") from ex
            raise ClusterError("Login failed – the passcode was not accepted or the Duo request was denied "
                               f"or timed out ({ex}).") from ex
        if not t.is_authenticated():
            raise ClusterError("Login failed.")

    def _ask_secret(self, title, msg, acct):
        """Ask for a password / passphrase with a 'Remember' tick box → (answer, remember or None)."""
        from . import passwords
        if not passwords.available():
            return self.ask(title, msg, True), None
        try:
            r = self.ask(title, msg, True, remember=passwords.get(acct) is not None)
        except TypeError:                               # an ask() without the tick box
            return self.ask(title, msg, True), None
        return r if isinstance(r, tuple) else (r, None)

    @property
    def sftp(self):
        if self._sftp is None:
            self._sftp = self.paramiko.SFTPClient.from_transport(self.transport)
        return self._sftp

    def alive(self):
        return self.transport is not None and self.transport.is_active()

    def close(self):
        if not self.closed_by_us:
            audit(f"logged out of {self.label}" + ("" if self.transport.is_active() else
                                                    " (the connection had already been closed by the cluster)"))
        self.closed_by_us = True
        try:
            if self._sftp:
                self._sftp.close()
            self.transport.close()
        except Exception:  # noqa: BLE001
            pass

    # ------------------------------------------------------------------ operations
    def run(self, cmd, timeout=60):
        with self.lock:
            ch = self.transport.open_session(timeout=20)
        ch.settimeout(timeout)
        ch.exec_command("bash -lc " + shlex.quote(cmd))
        out, err = b"", b""
        end = time.time() + timeout
        while True:
            if ch.recv_ready():
                out += ch.recv(65536)
            if ch.recv_stderr_ready():
                err += ch.recv_stderr(65536)
            if ch.exit_status_ready() and not ch.recv_ready() and not ch.recv_stderr_ready():
                break
            if time.time() > end:
                ch.close()
                raise ClusterError(f"The cluster did not answer within {timeout} s.")
            time.sleep(0.02)
        rc = ch.recv_exit_status()
        ch.close()
        return rc, out.decode("utf-8", "replace"), err.decode("utf-8", "replace")

    def home(self):
        with self.lock:
            return self.sftp.normalize(".")

    def listdir(self, path):
        with self.lock:
            return [(a.filename, stat.S_ISDIR(a.st_mode), a.st_mtime or 0, a.st_size or 0)
                    for a in self.sftp.listdir_attr(path)]

    def exists(self, path):
        with self.lock:
            try:
                self.sftp.stat(path)
                return True
            except IOError:
                return False

    def read_bytes(self, path, tail=None):
        with self.lock:
            with self.sftp.open(path, "rb") as fh:
                if tail:
                    size = fh.stat().st_size
                    fh.seek(max(0, size - tail))
                return fh.read()

    def write_bytes(self, path, data):
        with self.lock:
            with self.sftp.open(path, "wb") as fh:
                fh.write(data)

    def mkdir(self, path):
        with self.lock:
            parts, cur = path.strip("/").split("/"), "/" if path.startswith("/") else ""
            for p in parts:
                cur = posixpath.join(cur, p) if cur else p
                try:
                    self.sftp.stat(cur)
                except IOError:
                    self.sftp.mkdir(cur)


# ======================================================================================
# one login per cluster, shared by the windows (terminal / files / jobs / StrainViz) – one Duo push
# ======================================================================================
def audit(msg):
    """Every login / logout goes to mol3d_bridge.log – to check when the app (and only the app) logged in."""
    import logging
    logging.getLogger("mol3d_bridge.login").info(msg)
    try:                                   # own small file: Help ▸ Cluster login history
        from PySide6.QtCore import QStandardPaths
        d = QStandardPaths.writableLocation(QStandardPaths.AppDataLocation) or os.path.expanduser("~/.mol3d_bridge")
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "cluster_logins.log"), "a", encoding="utf-8") as fh:
            fh.write(time.strftime("%Y-%m-%d %H:%M:%S ") + msg + "\n")
    except Exception:  # noqa: BLE001
        pass


def _caller():
    """Which window started a login (for the log)."""
    import traceback
    for fr in reversed(traceback.extract_stack()[:-2]):
        f = os.path.basename(fr.filename)
        if f not in ("cluster.py", "threading.py") and "mol3d_bridge" in fr.filename:
            return f"{f}:{fr.lineno} {fr.name}"
    return "?"


_POOL: dict = {}
_POOL_LOCK = threading.Lock()


def pool_get(host, port, user):
    with _POOL_LOCK:
        b = _POOL.get((host, int(port or 22), user))
        if b is not None and b.alive():
            b.users = getattr(b, "users", 0) + 1
            return b
        _POOL.pop((host, int(port or 22), user), None)
        return None


def pool_put(b):
    """Register a fresh connection (counts as one user)."""
    if not isinstance(b, SSHBackend):
        return b
    with _POOL_LOCK:
        b.users = 1
        _POOL[(b.host, b.port, b.user)] = b
    return b


def pool_release(b):
    """A window lets go of a connection; it is closed when no window uses it any more."""
    if not isinstance(b, SSHBackend):
        return b.close()
    with _POOL_LOCK:
        b.users = getattr(b, "users", 1) - 1
        if b.users > 0:
            return
        if _POOL.get((b.host, b.port, b.user)) is b:
            _POOL.pop((b.host, b.port, b.user))
    b.close()


# ======================================================================================
# StrainViz project on the cluster
# ======================================================================================
def parse_xyz(text):
    atoms = []
    for line in text.splitlines()[2:]:
        p = line.split()
        if len(p) >= 4:
            try:
                atoms.append((p[0], float(p[1]), float(p[2]), float(p[3])))
            except ValueError:
                pass
    return atoms


def formula(atoms):
    c = {}
    for a in atoms:
        c[a[0]] = c.get(a[0], 0) + 1
    order = ["C", "H"] + sorted(k for k in c if k not in ("C", "H"))
    return "".join(f"{k}{c[k] if c[k] > 1 else ''}" for k in order if k in c)


@dataclass
class Molecule:
    name: str
    atoms: list
    xyz_text: str = ""
    fragments: list = field(default_factory=list)   # dicts: name, atoms, matched, caps, odd_caps, text
    checks: list = field(default_factory=list)      # (level, text)
    has_outputs: int = 0

    @property
    def ok(self):
        return not any(level == "error" for level, _ in self.checks)


def check_molecule(name, base_text, fragments, n_outputs=0, n_leftover=0):
    """Same checks as svui: exact coordinate match, coverage, capping atoms."""
    atoms = parse_xyz(base_text)
    m = Molecule(name, atoms, base_text, has_outputs=n_outputs)
    base, covered = set(atoms), set()
    if not atoms:
        m.checks.append(("error", f"input/{name}.xyz could not be read"))
    if fragments is None:
        m.checks.append(("error", f"the fragment folder input/{name}/ is missing"))
        return m
    for fname, text in sorted(fragments):
        fat = parse_xyz(text)
        matched = [a for a in fat if a in base]
        caps = [a for a in fat if a not in base]
        covered.update(matched)
        m.fragments.append({"name": fname, "atoms": len(fat), "matched": len(matched), "caps": len(caps),
                            "odd_caps": sum(1 for a in caps if a[0] != "H"), "text": text})
    if not m.fragments:
        m.checks.append(("error", f"no fragment .xyz files in input/{name}/"))
        return m
    m.checks.append(("ok", f"{len(m.fragments)} fragment{'s' if len(m.fragments) != 1 else ''}"))
    bad = [f["name"] for f in m.fragments if f["matched"] == 0]
    if bad:
        m.checks.append(("error", "no atom matches the base coordinates exactly: " + ", ".join(bad)))
    odd = [f["name"] for f in m.fragments if f["odd_caps"]]
    if odd:
        m.checks.append(("warn", "atoms not in the base molecule that are not H: " + ", ".join(odd)))
    if atoms:
        miss = len(base - covered)
        m.checks.append(("warn", f"{miss} of {len(base)} atoms are in no fragment (StrainViz: make more fragments)")
                        if miss else ("ok", f"all {len(base)} atoms covered by the fragments"))
    if not NAME_RE.match(name):
        m.checks.append(("error", "the name must not contain spaces or special characters"))
    if n_leftover:
        m.checks.append(("warn", f"{n_leftover} leftover _protonopt files (removed when submitting)"))
    if n_outputs:
        m.checks.append(("warn", f"{n_outputs} earlier Gaussian .out files will be overwritten"))
    return m


def validate_settings(s):
    if not re.match(r"^[0-9]+$", str(s["cores"])) or not 1 <= int(s["cores"]) <= 1024:
        return "Cores must be a whole number (e.g. 32)."
    if not re.match(r"^[0-9]+(\.[0-9]+)?[KkMmGgTt]?[Bb]?$", s["memory"]):
        return "Memory looks wrong – use e.g. 150gb."
    if not re.match(r"^([0-9]+-)?[0-9]+(:[0-9]{1,2}){0,2}$", s["time"]):
        return "Time limit looks wrong – use e.g. 3-00:00:00."
    if s.get("engine") == "ORCA":
        kw = s.get("orca_keywords", "")
        if not kw.strip() or any(c in kw for c in "'\"\n*%"):
            return "Enter ORCA keywords (one line, no quotes), e.g. r2SCAN-3c  or  wB97X-D4 def2-TZVP."
        if s.get("orca_module") and not all(re.match(r"^[A-Za-z0-9._/+-]+$", m) for m in s["orca_module"].split()):
            return "ORCA module: only letters, digits and . _ / + -"
    elif not s["theory"].strip() or "'" in s["theory"] or "\n" in s["theory"]:
        return "Enter a level of theory without quotes, e.g. M062X/6-31G(d)."
    for k in ("partition", "account") + (("module",) if s.get("engine") != "ORCA" else ()):
        if s.get(k) and not re.match(r"^[A-Za-z0-9._/+-]+$", s[k]):
            return f"{k.capitalize()} may only contain letters, digits and . _ / + -"
    return None


def _mem_mb(mem):
    m = re.match(r"^([0-9.]+)\s*([KkMmGgTt]?)", mem)
    if not m:
        return 8000.0
    return float(m.group(1)) * {"k": 1 / 1024, "m": 1, "g": 1024, "t": 1024 ** 2, "": 1}[m.group(2).lower()]


def gaussian_mem(mem):
    """SLURM memory (e.g. 150gb) → Gaussian %Mem with ~10 % left for the program itself."""
    m = re.match(r"^([0-9.]+)\s*([KkMmGgTt]?)", mem)
    if not m:
        return "8GB"
    val = float(m.group(1)) * {"k": 1 / 1024 ** 2, "m": 1 / 1024, "g": 1, "t": 1024, "": 1 / 1024}[m.group(2).lower()]
    gb = val * 0.9
    return f"{int(gb)}GB" if gb >= 2 else f"{max(256, int(gb * 1024))}MB"


def job_script(root, mol, s):
    q = shlex.quote
    lines = ["#!/bin/bash", f"#SBATCH --job-name={mol}", "#SBATCH --nodes=1",
             f"#SBATCH --ntasks-per-node={int(s['cores'])}", "#SBATCH --cpus-per-task=1",
             f"#SBATCH --time={s['time']}", f"#SBATCH --mem={s['memory']}",
             f"#SBATCH --output={posixpath.join(root, 'logs', 'strainviz_%x_%j.log')}"]
    if s.get("partition"):
        lines.append(f"#SBATCH --partition={s['partition']}")
    if s.get("account"):
        lines.append(f"#SBATCH --account={s['account']}")
    lines += ["", f"# Written by Mol3D Bridge on {datetime.datetime.now():%Y-%m-%d %H:%M} – same steps as strainviz_job.sh",
              f"MOLECULE={q(mol)}", f"THEORY={q(s['theory'])}", f"NPROC={int(s['cores'])}", "",
              "type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh 2>/dev/null",
              "module purge", f"module load {q(s['module'])}",
              "unset OMP_NUM_THREADS OMP_THREAD_LIMIT OMP_DYNAMIC MKL_NUM_THREADS MKL_DYNAMIC", "",
              'echo "svui: StrainViz job $SLURM_JOB_ID on $(hostname) – molecule $MOLECULE, theory $THEORY, $NPROC cores"',
              'echo "svui: g16 = $(command -v g16)   python3 = $(command -v python3)"',
              f"cd {q(root)} || exit 1",
              'rm -f "input/$MOLECULE"/*_protonopt.inp "input/$MOLECULE"/*_protonopt.out',
              'bash StrainViz.bash "$MOLECULE" "$NPROC" "$THEORY"',
              'echo "svui: job finished with exit code $?"']
    return "\n".join(lines) + "\n"


def parallel_split(cores, n_frag, per_target=8):
    """How many fragments run at the same time and with how many cores each. Fragments are small: ORCA gains
    little beyond ~8 cores for them, so several fragments share the node instead of one using all cores."""
    cores = max(1, int(cores))
    k = max(1, min(n_frag, cores // per_target)) if n_frag else 1
    return k, max(1, cores // k)


def orca_job_script(root, mol, frags, s):
    """StrainViz with ORCA: the same two runs per fragment as StrainViz.bash, then Mol3D Bridge analyses."""
    q = shlex.quote
    work = posixpath.join(root, "orca", mol)
    lines = ["#!/bin/bash", f"#SBATCH --job-name=sv_orca_{mol}", "#SBATCH --nodes=1",
             f"#SBATCH --ntasks-per-node={int(s['cores'])}", "#SBATCH --cpus-per-task=1",
             f"#SBATCH --time={s['time']}", f"#SBATCH --mem={s['memory']}",
             f"#SBATCH --output={posixpath.join(root, 'logs', 'strainviz_%x_%j.log')}"]
    if s.get("partition"):
        lines.append(f"#SBATCH --partition={s['partition']}")
    if s.get("account"):
        lines.append(f"#SBATCH --account={s['account']}")
    k, per = parallel_split(int(s["cores"]), len(frags))
    lines += ["", f"# StrainViz with ORCA, written by Mol3D Bridge on {datetime.datetime.now():%Y-%m-%d %H:%M}",
              f"# {len(frags)} fragments, {k} at a time with {per} cores each (small fragments scale badly on "
              "many cores); each runs in node scratch, the outputs are written here",
              "type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh 2>/dev/null", "module purge"]
    lines += [f"module load {q(m)}" for m in s.get("orca_module", "").split()]
    lines += ["unset OMP_NUM_THREADS OMP_THREAD_LIMIT OMP_DYNAMIC MKL_NUM_THREADS MKL_DYNAMIC",
              'ORCA_EXE="' + (s.get("orca_command") or "${ORCADIR:+$ORCADIR/bin/orca}") + '"',
              '[ -x "$ORCA_EXE" ] || ORCA_EXE="${EBROOTORCA:+$EBROOTORCA/bin/orca}"',
              '[ -x "$ORCA_EXE" ] || ORCA_EXE="$(command -v orca)"',
              '[ -x "$ORCA_EXE" ] || { echo "svui: orca not found – check the ORCA module"; exit 2; }',
              f'echo "svui: StrainViz (ORCA) job $SLURM_JOB_ID on $(hostname) – molecule {mol}, '
              f'{s["orca_keywords"]}, {int(s["cores"])} cores: {k} fragment(s) at a time × {per} cores, $ORCA_EXE"',
              f"WORK={q(work)}",
              'cd "$WORK" || exit 1',
              f'SCR="{s.get("scratch") or "/scratch/${USER}/${SLURM_JOB_ID}"}"',
              'mkdir -p "$SCR" 2>/dev/null || SCR="$WORK/.scratch_$SLURM_JOB_ID"',
              'ts() { date +"%Y-%m-%d %T"; }',
              f"CORES={int(s['cores'])}; PER={per}",
              "oom() {  # killed for memory (SLURM) or ORCA could not get enough",
              '  grep -q -i -e "signal 9" -e "killed" -e "bad_alloc" -e "out of memory" -e "not enough memory" "$1"',
              "}",
              "why() {  # the reason, into this log",
              '  echo "    ---- end of $(basename "$1") ----"; grep -v "^\\s*$" "$1" | tail -n 12 | sed "s/^/    | /"',
              "}",
              "run_fragment() {  # $1 fragment, $2 cores (empty: as in the input), $3 = 1: last try",
              '  local f="$1" np="$2" last="$3" d="$SCR/$1"',
              '  mkdir -p "$d" && cp -f "$WORK/${f}_protonopt.inp" "$WORK/$f.inp" "$d"/ && cd "$d" || '
              '{ echo "[$(ts)] $f proton optimization failed."; return; }',
              '  [ -n "$np" ] && sed -i "s/^%pal nprocs [0-9]* end/%pal nprocs $np end/" "${f}_protonopt.inp" "$f.inp"',
              '  if "$ORCA_EXE" "${f}_protonopt.inp" > "$WORK/${f}_protonopt.out" 2>&1 && '
              'grep -q "ORCA TERMINATED NORMALLY" "$WORK/${f}_protonopt.out"; then',
              '    cp -f "${f}_protonopt.xyz" "$WORK"/ 2>/dev/null; echo "[$(ts)] $f protons optimized."',
              '  elif [ "$last" != 1 ] && [ "$PER" -lt "$CORES" ] && oom "$WORK/${f}_protonopt.out"; then',
              '    echo "$f" >> "$SCR/again"; echo "svui: $f ran out of memory with $PER cores – it runs again '
              'alone with all $CORES cores at the end (less memory per core)"; return',
              "  else",
              '    echo "[$(ts)] $f proton optimization failed."; why "$WORK/${f}_protonopt.out"',
              '    echo "[$(ts)] $f energy calculation failed."; return',
              "  fi",
              '  if "$ORCA_EXE" "$f.inp" > "$WORK/$f.out" 2>&1 && grep -q "ORCA TERMINATED NORMALLY" "$WORK/$f.out"; then',
              '    echo "[$(ts)] $f ORCA run done."',
              '  elif [ "$last" != 1 ] && [ "$PER" -lt "$CORES" ] && oom "$WORK/$f.out"; then',
              '    echo "$f" >> "$SCR/again"; echo "svui: $f ran out of memory with $PER cores – it runs again '
              'alone with all $CORES cores at the end (less memory per core)"; return',
              "  else",
              '    echo "[$(ts)] $f energy calculation failed."; why "$WORK/$f.out"',
              "  fi",
              '  cp -f "$f.xyz" "${f}_trj.xyz" "$WORK"/ 2>/dev/null',
              "}",
              'echo "[$(ts)] Proton optimization files created."',
              'echo "[$(ts)] ORCA input files created."',
              f"MAXPAR={k}"]
    for f in frags:
        lines += [f"run_fragment {q(f)} &",
                  'while [ "$(jobs -rp | wc -l)" -ge "$MAXPAR" ]; do wait -n 2>/dev/null || sleep 5; done']
    lines += ["wait",
              'if [ -s "$SCR/again" ]; then',
              '  for f in $(cat "$SCR/again"); do run_fragment "$f" "$CORES" 1; done',
              "fi"]
    lines += ["wait", 'echo "svui: other ORCA files (.gbw, .tmp …) are kept in $SCR"']
    lines += ['echo "svui: ORCA runs finished – Mol3D Bridge does the strain analysis when you open the job list"']
    return "\n".join(lines) + "\n"


def parse_log(text, n_frag):
    info = {"protons": 0, "gauss": 0, "failed": [], "negative": [], "totals": {}, "finished": False,
            "not_covered": False, "stage": "waiting", "steps": 2 * n_frag}
    lines = text.splitlines()
    for line in lines:
        if _LOG["proton"].search(line):
            info["protons"] += 1
        elif _LOG["gauss"].search(line):
            info["gauss"] += 1
        for key in ("failed", "negative"):
            m = _LOG[key].search(line)
            if m and m.group(1) not in info[key]:
                info[key].append(m.group(1))
        m = _LOG["total"].search(line)
        if m:
            try:
                info["totals"][m.group(1)] = float(m.group(2))
            except ValueError:
                pass
        info["not_covered"] |= "not fully covered" in line
        info["finished"] |= "StrainViz analysis finished" in line
        info["orca_done"] = info.get("orca_done", False) or "svui: ORCA runs finished" in line
    if info.get("orca_done") and not info["finished"]:
        info["stage"] = "ORCA runs finished – strain analysis on this PC"
    elif info["finished"]:
        info["stage"] = "analysis finished"
    elif info["gauss"] or any(re.search(r"(Gaussian|ORCA) input files created", l) for l in lines):
        info["stage"] = f"strain calculations {info['gauss']}/{n_frag}"
    elif info["protons"] or any("Proton optimization files created" in l for l in lines):
        info["stage"] = f"capping-H optimizations {info['protons']}/{n_frag}"
    elif lines:
        info["stage"] = "starting"
    info["done_steps"] = info["protons"] + info["gauss"]
    return info


STRAINVIZ_GIT = "https://github.com/CurtisColwell/StrainViz.git"
STRAINVIZ_ZIP = "https://github.com/CurtisColwell/StrainViz/archive/refs/heads/master.zip"
STRAINVIZ_FILES = ("StrainViz.bash", "Recalc.bash", "LICENSE.md", "README.md")


def patch_strainviz_bash(text, gaussian="g16"):
    """Adapt the original StrainViz.bash to a module-based cluster: the job script already loads the Gaussian
    module (so no 'module load gaussian'), Gaussian 16 instead of g09, python3."""
    import re
    t = text.replace("\r\n", "\n")
    t = re.sub(r"^#!\s*/?bin/bash", "#!/bin/bash", t, count=1)
    t = re.sub(r"(?m)^\s*module load gaussian\s*$\n?", "", t)
    t = re.sub(r"\bg09\b", gaussian, t)
    t = re.sub(r"(?m)\bpython (scripts/)", r"python3 \1", t)
    if "Mol3D Bridge" not in t:
        t = t.replace("\n", "\n# adapted for this cluster by Mol3D Bridge: module loaded by the job script, "
                      f"{gaussian}, python3\n", 1)
    return t


class Project:
    """A StrainViz project folder on the cluster: input/, output/, logs/, orca/, .svui/ – and, for the Gaussian
    engine, the StrainViz code (StrainViz.bash + scripts/)."""

    def __init__(self, backend, root):
        self.b, self.root = backend, root.rstrip("/")
        self.state = {}            # job id -> dict(state, elapsed, node, reason)
        self._cache = {}           # path -> (mtime, text)

    def p(self, *parts):
        return posixpath.join(self.root, *parts)

    @staticmethod
    def find_root(backend, hint=""):
        home = backend.home()
        cands = [hint] if hint else []
        cands += [posixpath.join(home, "StrainViz-master"), posixpath.join(home, "StrainViz"), home]
        for c in cands:
            if c and not c.startswith("/"):
                c = posixpath.join(home, c)
            if c and (backend.exists(posixpath.join(c, "StrainViz.bash")) or
                      backend.exists(posixpath.join(c, ".svui", "project.json"))):
                return c
        return None

    def has_code(self):
        return self.b.exists(self.p("StrainViz.bash")) and self.b.exists(self.p("scripts", "StrainViz.py"))

    def code_outdated(self):
        """True if scripts/bond_scripts.py is from before StrainViz's trimming fix (July 2026, issue #50)."""
        try:
            t = self.b.read_bytes(self.p("scripts", "bond_scripts.py")).decode("utf-8", "replace")
        except Exception:  # noqa: BLE001
            return False
        return "bond_atoms.append(line[1])" not in t

    def update_code(self, say=None):
        """Replace scripts/ with the current StrainViz (the old one is kept as scripts.before-DATE);
        StrainViz.bash and the molecules stay as they are."""
        say = say or (lambda *_: None)
        q = shlex.quote
        stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M")
        old = self.p(f"scripts.before-{stamp}")
        rc, _, err = self.b.run(f"cp -r {q(self.p('scripts'))} {q(old)}")
        if rc != 0:
            raise ClusterError(f"Could not keep a copy of the old scripts: {err.strip()}")
        tmp = self.p(".svui", "strainviz-src")
        rc, _, _ = self.b.run(f"rm -rf {q(tmp)} && git clone -q --depth 1 {STRAINVIZ_GIT} {q(tmp)} && "
                              f"cp -r {q(tmp)}/scripts/. {q(self.p('scripts'))}/ && rm -rf {q(tmp)}", timeout=180)
        if rc == 0 and not self.code_outdated():
            how = "git clone on the cluster"
        else:
            say("The cluster could not reach GitHub – downloading here and uploading…")
            Project._upload_from_zip(self.b, self.root, say, only_scripts=True, overwrite=True)
            how = "downloaded here and uploaded"
        if self.code_outdated():
            raise ClusterError("The update did not replace scripts/bond_scripts.py.")
        return old, how

    @staticmethod
    def setup(backend, root="", with_code=True, gaussian="g16", say=None):
        """Make a project folder (default ~/StrainViz-master). with_code: also get the StrainViz code from
        GitHub (git clone on the cluster; if the cluster cannot reach GitHub, download here and upload) and
        adapt StrainViz.bash. Returns (root, how)."""
        say = say or (lambda *_: None)
        home = backend.home()
        root = (root or "StrainViz-master").rstrip("/")
        if not root.startswith("/"):
            root = posixpath.join(home, root)
        for d in ("input", "output", "logs", "orca", ".svui/jobscripts"):
            backend.mkdir(posixpath.join(root, d))
        how = "folder only (ORCA engine)"
        if with_code and not backend.exists(posixpath.join(root, "scripts", "StrainViz.py")):
            q = shlex.quote
            tmp = posixpath.join(root, ".svui", "strainviz-src")
            say("Fetching StrainViz on the cluster (git clone)…")
            rc, out, err = backend.run(f"rm -rf {q(tmp)} && git clone -q --depth 1 {STRAINVIZ_GIT} {q(tmp)} "
                                       f"&& cp -rn {q(tmp)}/scripts {q(tmp)}/StrainViz.bash {q(tmp)}/Recalc.bash "
                                       f"{q(tmp)}/LICENSE.md {q(tmp)}/README.md {q(root)}/ && rm -rf {q(tmp)}",
                                       timeout=180)
            if rc == 0 and backend.exists(posixpath.join(root, "scripts", "StrainViz.py")):
                how = "StrainViz code from GitHub (git clone on the cluster)"
            else:
                say("The cluster could not reach GitHub – downloading here and uploading…")
                n = Project._upload_from_zip(backend, root, say)
                how = f"StrainViz code from GitHub (downloaded here, {n} files uploaded)"
        if backend.exists(posixpath.join(root, "StrainViz.bash")):
            bash = backend.read_bytes(posixpath.join(root, "StrainViz.bash")).decode("utf-8", "replace")
            new = patch_strainviz_bash(bash, gaussian)
            if new != bash:
                backend.write_bytes(posixpath.join(root, "StrainViz.bash"), new.encode())
                say("StrainViz.bash adapted: module from the job script, " + gaussian + ", python3.")
        marker = posixpath.join(root, ".svui", "project.json")
        backend.write_bytes(marker, json.dumps({"by": "Mol3D Bridge", "created": datetime.datetime.now().isoformat(
            timespec="seconds"), "code": backend.exists(posixpath.join(root, "StrainViz.bash")),
            "source": STRAINVIZ_GIT}, indent=1).encode())
        say(f"Ready: {root} – {how}.")
        return root, how

    @staticmethod
    def _upload_from_zip(backend, root, say, url=None, only_scripts=False, overwrite=False):
        import io
        import zipfile
        from .net import urlopen
        url = url or STRAINVIZ_ZIP
        if url.startswith("file:"):
            import urllib.request
            data = urllib.request.urlopen(url).read()
        else:
            with urlopen(url) as r:
                data = r.read()
        n = 0
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            for info in z.infolist():
                parts = info.filename.split("/", 1)
                if len(parts) < 2 or info.is_dir() or ".." in parts[1].split("/"):
                    continue
                rel = parts[1]                       # drop the "StrainViz-master/" top folder
                if not (rel.startswith("scripts/") or (rel in STRAINVIZ_FILES and not only_scripts)):
                    continue
                dest = posixpath.join(root, rel)
                backend.mkdir(posixpath.dirname(dest))
                if overwrite or not backend.exists(dest):
                    backend.write_bytes(dest, z.read(info))
                    n += 1
        say(f"{n} files uploaded.")
        return n

    def _text(self, path, mtime):
        hit = self._cache.get(path)
        if hit and hit[0] == mtime:
            return hit[1]
        text = self.b.read_bytes(path).decode("utf-8", "replace")
        self._cache[path] = (mtime, text)
        return text

    # ------------------------------------------------------------------ molecules
    def molecules(self):
        entries = {n: (d, mt) for n, d, mt, _ in self.b.listdir(self.p("input"))}
        out = []
        for name in sorted((n[:-4] for n in entries if n.endswith(".xyz") and not entries[n][0]), key=str.lower):
            base = self._text(self.p("input", name + ".xyz"), entries[name + ".xyz"][1])
            frags, outs, left = None, 0, 0
            if name in entries and entries[name][0]:
                frags = []
                for fn, isdir, mt, _ in self.b.listdir(self.p("input", name)):
                    if isdir:
                        continue
                    if fn.endswith(".xyz"):
                        frags.append((fn[:-4], self._text(self.p("input", name, fn), mt)))
                    elif "_protonopt." in fn:
                        left += 1
                    elif fn.endswith(".out"):
                        outs += 1
            out.append(check_molecule(name, base, frags, outs, left))
        return out

    def upload_molecule(self, name, base_path, fragment_paths, progress=None):
        if not NAME_RE.match(name):
            raise ClusterError("Use a molecule name without spaces or special characters (e.g. 5CPP_m062x).")
        if not fragment_paths:
            raise ClusterError("Choose at least one fragment .xyz file.")
        self.b.mkdir(self.p("input", name))
        with open(base_path, "rb") as fh:
            self.b.write_bytes(self.p("input", name + ".xyz"), fh.read().replace(b"\r\n", b"\n"))
        for k, f in enumerate(fragment_paths):
            if progress:
                progress(f"Uploading {os.path.basename(f)} ({k + 1}/{len(fragment_paths)})")
            with open(f, "rb") as fh:
                self.b.write_bytes(self.p("input", name, os.path.basename(f)), fh.read().replace(b"\r\n", b"\n"))

    def upload_texts(self, name, base_text, fragments, progress=None):
        """input/NAME.xyz + input/NAME/<frag>.xyz from texts; old fragment files are removed first,
        because StrainViz uses every .xyz in that folder."""
        if not NAME_RE.match(name):
            raise ClusterError("Use a molecule name without spaces or special characters (e.g. 5CPP_m062x).")
        d = self.p("input", name)
        self.b.mkdir(d)
        self.b.run(f"cd {shlex.quote(d)} && rm -f -- *.xyz *.inp *.out")
        self.b.write_bytes(self.p("input", name + ".xyz"), base_text.encode())
        for k, (fname, text) in enumerate(fragments):
            if progress:
                progress(f"Uploading {fname} ({k + 1}/{len(fragments)})")
            self.b.write_bytes(posixpath.join(d, fname + ".xyz"), text.encode())

    # ------------------------------------------------------------------ geometry optimization (Gaussian)
    def submit_opt(self, name, symbols, coords, charge, mult, s, freq=True, extra=""):
        if s.get("engine") == "ORCA":
            return self._submit_opt_orca(name, symbols, coords, charge, mult, s, freq, extra)
        err = validate_settings(s)
        if err:
            raise ClusterError(err)
        if not NAME_RE.match(name):
            raise ClusterError("Use a name without spaces or special characters (e.g. 5CPP).")
        if any(c in extra for c in "\n'\""):
            raise ClusterError("Extra keywords must be on one line, without quotes.")
        d = self.p("optimizations", name)
        for x in (d, self.p("logs"), self.p(".svui", "jobscripts")):
            self.b.mkdir(x)
        route = f"#p {s['theory']} opt{' freq' if freq else ''} {extra}".strip()
        gjf = (f"%NProcShared={int(s['cores'])}\n%Mem={gaussian_mem(s['memory'])}\n{route}\n\n"
               f"{name} optimization (Mol3D Bridge)\n\n{int(charge)} {int(mult)}\n" +
               "".join(f"{e:<2} {x:14.8f} {y:14.8f} {z:14.8f}\n" for e, (x, y, z) in zip(symbols, coords)) + "\n")
        self.b.write_bytes(posixpath.join(d, name + ".gjf"), gjf.encode())
        q = shlex.quote
        lines = ["#!/bin/bash", f"#SBATCH --job-name=opt_{name}", "#SBATCH --nodes=1",
                 f"#SBATCH --ntasks-per-node={int(s['cores'])}", "#SBATCH --cpus-per-task=1",
                 f"#SBATCH --time={s['time']}", f"#SBATCH --mem={s['memory']}",
                 f"#SBATCH --output={posixpath.join(self.root, 'logs', 'opt_%x_%j.log')}"]
        if s.get("partition"):
            lines.append(f"#SBATCH --partition={s['partition']}")
        if s.get("account"):
            lines.append(f"#SBATCH --account={s['account']}")
        lines += ["", "type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh 2>/dev/null",
                  "module purge", f"module load {q(s['module'])}",
                  "unset OMP_NUM_THREADS OMP_THREAD_LIMIT OMP_DYNAMIC MKL_NUM_THREADS MKL_DYNAMIC",
                  f"cd {q(d)} || exit 1", f'echo "svui: Gaussian optimization of {name} on $(hostname)"',
                  f"g16 < {q(name + '.gjf')} > {q(name + '.log')}",
                  'echo "svui: job finished with exit code $?"']
        stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
        script = self.p(".svui", "jobscripts", f"opt_{name}_{stamp}.sh")
        self.b.write_bytes(script, ("\n".join(lines) + "\n").encode())
        rc, out, errt = self.b.run(f"cd {q(self.root)} && date +%s && sbatch --parsable {q(script)}")
        ls = out.strip().splitlines()
        if rc != 0 or len(ls) < 2:
            msg = (errt or out).strip().splitlines()
            raise ClusterError("sbatch failed: " + (msg[-1] if msg else f"exit code {rc}"))
        now, jobid = float(ls[0]), ls[-1].split(";")[0].strip()
        jobs = self.jobs()
        jobs.insert(0, {"id": jobid, "kind": "opt", "molecule": name, "theory": s["theory"],
                        "cores": str(s["cores"]), "memory": s["memory"], "time": s["time"],
                        "partition": s.get("partition", ""), "submitted": now, "script": script,
                        "freq": bool(freq), "fragments": 0, "charge": int(charge), "mult": int(mult),
                        "log": posixpath.join(d, name + ".log"), "by": "Mol3D Bridge"})
        self._save_jobs(jobs)
        self.state[jobid] = {"state": "PENDING", "elapsed": "0:00", "node": "", "reason": ""}
        return jobid

    def _submit_opt_orca(self, name, symbols, coords, charge, mult, s, freq=True, extra=""):
        err = validate_settings(s)
        if err:
            raise ClusterError(err)
        if not NAME_RE.match(name):
            raise ClusterError("Use a name without spaces or special characters (e.g. 5CPP).")
        if any(c in extra for c in "\n'\"%*"):
            raise ClusterError("Extra keywords must be ORCA simple keywords on one line.")
        d = self.p("optimizations", name)
        for x in (d, self.p("logs"), self.p(".svui", "jobscripts")):
            self.b.mkdir(x)
        cores = int(s["cores"])
        maxcore = int(_mem_mb(s["memory"]) * 0.75 / cores)
        kw = f"! {s['orca_keywords']} Opt{' Freq' if freq else ''} {extra}".strip()
        inp = (f"# {name} optimization (Mol3D Bridge)\n{kw}\n%pal nprocs {cores} end\n%maxcore {maxcore}\n"
               f"%geom MaxIter 500 end\n\n* xyz {int(charge)} {int(mult)}\n" +
               "".join(f"{e:<2} {x:14.8f} {y:14.8f} {z:14.8f}\n" for e, (x, y, z) in zip(symbols, coords)) + "*\n")
        self.b.write_bytes(posixpath.join(d, name + ".inp"), inp.encode())
        q = shlex.quote
        lines = ["#!/bin/bash", f"#SBATCH --job-name=opt_{name}", "#SBATCH --nodes=1",
                 f"#SBATCH --ntasks-per-node={cores}", "#SBATCH --cpus-per-task=1",
                 f"#SBATCH --time={s['time']}", f"#SBATCH --mem={s['memory']}",
                 f"#SBATCH --output={posixpath.join(self.root, 'logs', 'opt_%x_%j.log')}"]
        if s.get("partition"):
            lines.append(f"#SBATCH --partition={s['partition']}")
        if s.get("account"):
            lines.append(f"#SBATCH --account={s['account']}")
        lines += ["", "type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh 2>/dev/null", "module purge"]
        lines += [f"module load {q(m)}" for m in s.get("orca_module", "").split()]
        lines += ["unset OMP_NUM_THREADS OMP_THREAD_LIMIT OMP_DYNAMIC MKL_NUM_THREADS MKL_DYNAMIC",
                  'ORCA_EXE="' + (s.get("orca_command") or "${ORCADIR:+$ORCADIR/bin/orca}") + '"',
                  '[ -x "$ORCA_EXE" ] || ORCA_EXE="${EBROOTORCA:+$EBROOTORCA/bin/orca}"',
              '[ -x "$ORCA_EXE" ] || ORCA_EXE="$(command -v orca)"',
                  f"cd {q(d)} || exit 1", f'echo "svui: ORCA optimization of {name} on $(hostname)"',
                  f'"$ORCA_EXE" {q(name + ".inp")} > {q(name + ".out")}',
                  'echo "svui: job finished with exit code $?"', "rm -f *.tmp *.tmp.*"]
        stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
        script = self.p(".svui", "jobscripts", f"opt_{name}_{stamp}.sh")
        self.b.write_bytes(script, ("\n".join(lines) + "\n").encode())
        rc, out, errt = self.b.run(f"cd {q(self.root)} && date +%s && sbatch --parsable {q(script)}")
        ls = out.strip().splitlines()
        if rc != 0 or len(ls) < 2:
            msg = (errt or out).strip().splitlines()
            raise ClusterError("sbatch failed: " + (msg[-1] if msg else f"exit code {rc}"))
        now, jobid = float(ls[0]), ls[-1].split(";")[0].strip()
        jobs = self.jobs()
        jobs.insert(0, {"id": jobid, "kind": "opt", "engine": "ORCA", "molecule": name,
                        "theory": "ORCA " + s["orca_keywords"], "cores": str(cores), "memory": s["memory"],
                        "time": s["time"], "partition": s.get("partition", ""), "submitted": now, "script": script,
                        "freq": bool(freq), "fragments": 0, "charge": int(charge), "mult": int(mult),
                        "log": posixpath.join(d, name + ".out"), "by": "Mol3D Bridge"})
        self._save_jobs(jobs)
        self.state[jobid] = {"state": "PENDING", "elapsed": "0:00", "node": "", "reason": ""}
        return jobid

    def _opt_progress_orca(self, job):
        f = shlex.quote(job["log"])
        cmd = (f"[ -f {f} ] || exit 0; echo S=$(grep -c 'FINAL SINGLE POINT ENERGY' {f}); "
               f"echo G=$(grep 'GEOMETRY OPTIMIZATION CYCLE' {f} | tail -1 | tr -dc '0-9'); "
               f"echo C=$(grep -c 'HURRAY' {f}); echo N=$(grep -c 'ORCA TERMINATED NORMALLY' {f}); "
               f"echo X=$(grep -c -i -e 'ORCA finished by error' -e 'aborting the run' {f}); "
               f"echo I=$(grep -c 'imaginary mode' {f}); echo Q=$(grep -c 'VIBRATIONAL FREQUENCIES' {f}); "
               f"echo E=$(grep 'FINAL SINGLE POINT ENERGY' {f} | tail -1 | awk '{{print $5}}')")
        rc, out, _ = self.b.run(cmd)
        v = dict(l.split("=", 1) for l in out.splitlines() if "=" in l)
        n = lambda k: int((v.get(k) or "0").strip() or 0) if (v.get(k) or "0").strip().isdigit() else 0  # noqa: E731
        info = {"kind": "opt", "steps": n("S"), "converged": n("C") > 0, "normal": n("N"), "error": n("X") > 0,
                "freq": n("Q") > 0, "failed": [], "negative": [], "totals": {}, "not_covered": False,
                "finished": n("N") > 0, "energy": v.get("E", ""), "imag": n("I")}
        if info["error"]:
            info["stage"] = "ORCA error – see the output"
            info["failed"] = [job["molecule"]]
        elif info["finished"]:
            info["stage"] = ("optimized" + (f", {info['imag']} imaginary mode(s)" if info["imag"] else
                                            (", true minimum (no imaginary frequency)" if job.get("freq") else "")))
        elif info["converged"]:
            info["stage"] = "optimization converged – frequencies running"
        elif n("G"):
            info["stage"] = f"optimization cycle {n('G')}"
        else:
            info["stage"] = "starting"
        info["done_steps"] = 1 if info["finished"] else 0
        return info

    def opt_progress(self, job):
        if job.get("engine") == "ORCA":
            return self._opt_progress_orca(job)
        f = shlex.quote(job["log"])
        cmd = (f"[ -f {f} ] || exit 0; echo S=$(grep -c 'SCF Done' {f}); "
               f"echo F=$(grep 'Maximum Force' {f} | tail -1); echo R=$(grep 'RMS     Force' {f} | tail -1); "
               f"echo C=$(grep -c -e 'Optimization completed' -e 'Stationary point found' {f}); "
               f"echo N=$(grep -c 'Normal termination' {f}); echo X=$(grep -c 'Error termination' {f}); "
               f"echo Q=$(grep -c 'Frequencies --' {f}); "
               f"echo I=$(grep 'Frequencies --' {f} | head -3 | tr -s ' ' | cut -d' ' -f4-6 | tr '\\n' ' '); "
               f"echo E=$(grep 'SCF Done' {f} | tail -1 | awk '{{print $5}}')")
        rc, out, _ = self.b.run(cmd)
        v = dict(l.split("=", 1) for l in out.splitlines() if "=" in l)
        info = {"kind": "opt", "steps": int(v.get("S", "0") or 0), "converged": int(v.get("C", "0") or 0) > 0,
                "normal": int(v.get("N", "0") or 0), "error": int(v.get("X", "0") or 0) > 0,
                "freq": int(v.get("Q", "0") or 0) > 0, "failed": [], "negative": [], "totals": {},
                "not_covered": False, "finished": False, "energy": v.get("E", ""), "imag": 0}
        try:
            info["imag"] = sum(1 for x in v.get("I", "").split() if float(x) < 0)
        except ValueError:
            pass
        m = re.findall(r"(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(YES|NO)", v.get("F", ""))
        force = f" · max force {m[0][0]} ({'✓' if m[0][2] == 'YES' else 'limit ' + m[0][1]})" if m else ""
        want = 2 if job.get("freq") else 1
        info["finished"] = info["normal"] >= want
        if info["error"]:
            info["stage"] = "Gaussian error – see the log"
            info["failed"] = [job["molecule"]]
        elif info["finished"]:
            info["stage"] = ("optimized" + (f", {info['imag']} imaginary frequenc{'y' if info['imag'] == 1 else 'ies'}"
                                            if info["imag"] else (", true minimum (no imaginary frequency)"
                                                                  if job.get("freq") else "")))
        elif info["converged"]:
            info["stage"] = "optimization converged – frequencies running"
        elif info["steps"]:
            info["stage"] = f"optimization step {info['steps']}{force}"
        else:
            info["stage"] = "starting"
        info["done_steps"] = 1 if info["finished"] else 0
        return info

    def opt_result(self, job):
        """Download the Gaussian log of an optimization job and read it."""
        from . import qcout
        text = self.b.read_bytes(job["log"]).decode("utf-8", "replace")
        return qcout.loads(text, job["log"], "ORCA" if job.get("engine") == "ORCA" else "Gaussian")

    # ------------------------------------------------------------------ jobs
    def jobs(self):
        path = self.p(".svui", "jobs.json")
        try:
            return json.loads(self.b.read_bytes(path).decode("utf-8"))
        except Exception:  # noqa: BLE001
            return []

    def _save_jobs(self, jobs):
        self.b.mkdir(self.p(".svui"))
        self.b.write_bytes(self.p(".svui", "jobs.json"), json.dumps(jobs, indent=1).encode())

    def submit(self, mol: Molecule, s):
        if not self.has_code():
            raise ClusterError("This StrainViz folder has no StrainViz code (StrainViz.bash, scripts/), which the "
                               "Gaussian engine needs. Press 'Set up StrainViz…' and choose 'with the StrainViz "
                               "code', or switch the engine to ORCA (no code needed).")
        if not mol.ok:
            raise ClusterError("Fix these problems first: " + "; ".join(t for l, t in mol.checks if l == "error"))
        err = validate_settings(s)
        if err:
            raise ClusterError(err)
        busy = [j for j in self.jobs() if j["molecule"] == mol.name and self.state.get(j["id"], {}).get("state") in ACTIVE]
        if busy:
            raise ClusterError(f"Job {busy[0]['id']} for {mol.name} is still active – two runs would overwrite each other.")
        for d in (".svui/jobscripts", "logs"):
            self.b.mkdir(self.p(d))
        stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
        script = self.p(".svui", "jobscripts", f"{mol.name}_{stamp}.sh")
        self.b.write_bytes(script, job_script(self.root, mol.name, s).encode())
        rc, out, errt = self.b.run(f"cd {shlex.quote(self.root)} && date +%s && sbatch --parsable {shlex.quote(script)}")
        lines = out.strip().splitlines()
        if rc != 0 or len(lines) < 2:
            msg = (errt or out).strip().splitlines()
            raise ClusterError("sbatch failed: " + (msg[-1] if msg else f"exit code {rc}"))
        now, jobid = float(lines[0]), lines[-1].split(";")[0].strip()
        jobs = self.jobs()
        jobs.insert(0, {"id": jobid, "molecule": mol.name, "theory": s["theory"], "cores": str(s["cores"]),
                        "memory": s["memory"], "time": s["time"], "partition": s.get("partition", ""),
                        "submitted": now, "script": script, "fragments": len(mol.fragments),
                        "log": self.p("logs", f"strainviz_{mol.name}_{jobid}.log"), "by": "Mol3D Bridge"})
        self._save_jobs(jobs)
        self.state[jobid] = {"state": "PENDING", "elapsed": "0:00", "node": "", "reason": ""}
        return jobid

    def submit_orca(self, mol: Molecule, s):
        """StrainViz on ORCA: inputs written here (capping-H optimization, then free relaxation)."""
        from . import strain_engine as E
        if not mol.ok:
            raise ClusterError("Fix these problems first: " + "; ".join(t for l, t in mol.checks if l == "error"))
        err = validate_settings(dict(s, engine="ORCA"))
        if err:
            raise ClusterError(err)
        busy = [j for j in self.jobs() if j["molecule"] == mol.name and self.state.get(j["id"], {}).get("state") in ACTIVE]
        if busy:
            raise ClusterError(f"Job {busy[0]['id']} for {mol.name} is still active.")
        base = [(a, np.array([x, y, z])) for a, x, y, z in parse_xyz(mol.xyz_text)]
        work = self.p("orca", mol.name)
        for d in (".svui/jobscripts", "logs", work):
            self.b.mkdir(d if d.startswith("/") else self.p(d))
        self.b.run(f"cd {shlex.quote(work)} && rm -f -- *")
        cores = int(s["cores"])
        maxcore = int(_mem_mb(s["memory"]) * 0.75 / cores)
        _, per = parallel_split(cores, len(mol.fragments))
        names = []
        for f in mol.fragments:
            frag = [(a, np.array([x, y, z])) for a, x, y, z in parse_xyz(f["text"])]
            p1, p2 = E.orca_inputs(f["name"], base, frag, s["orca_keywords"], per, maxcore)
            self.b.write_bytes(posixpath.join(work, f["name"] + "_protonopt.inp"), p1.encode())
            self.b.write_bytes(posixpath.join(work, f["name"] + ".inp"), p2.encode())
            # ORCA writes NAME.xyz (final geometry) itself – the fragment as cut is kept as NAME_fragment.xyz
            self.b.write_bytes(posixpath.join(work, f["name"] + "_fragment.xyz"), f["text"].encode())
            names.append(f["name"])
        self.b.write_bytes(posixpath.join(work, mol.name + "_molecule.xyz"), mol.xyz_text.encode())
        stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
        script = self.p(".svui", "jobscripts", f"{mol.name}_orca_{stamp}.sh")
        self.b.write_bytes(script, orca_job_script(self.root, mol.name, names, s).encode())
        rc, out, errt = self.b.run(f"cd {shlex.quote(self.root)} && date +%s && sbatch --parsable {shlex.quote(script)}")
        lines = out.strip().splitlines()
        if rc != 0 or len(lines) < 2:
            msg = (errt or out).strip().splitlines()
            raise ClusterError("sbatch failed: " + (msg[-1] if msg else f"exit code {rc}"))
        now, jobid = float(lines[0]), lines[-1].split(";")[0].strip()
        jobs = self.jobs()
        jobs.insert(0, {"id": jobid, "molecule": mol.name, "engine": "ORCA", "theory": "ORCA " + s["orca_keywords"],
                        "cores": str(s["cores"]), "memory": s["memory"], "time": s["time"],
                        "partition": s.get("partition", ""), "submitted": now, "script": script,
                        "fragments": len(names), "result": mol.name + "_ORCA", "work": work,
                        "log": self.p("logs", f"strainviz_sv_orca_{mol.name}_{jobid}.log"), "by": "Mol3D Bridge"})
        self._save_jobs(jobs)
        self.state[jobid] = {"state": "PENDING", "elapsed": "0:00", "node": "", "reason": ""}
        return jobid

    def analyse_orca(self, job, cache_dir, log=None, trim=True):
        """Download the ORCA fragment outputs, run the strain analysis here, upload output/NAME_ORCA/."""
        from . import strain_engine as E
        local = os.path.join(cache_dir, "orca_" + job["molecule"] + "_" + job["id"])
        os.makedirs(local, exist_ok=True)
        work = job["work"]
        names = {n: sz for n, isdir, _, sz in self.b.listdir(work) if not isdir}
        frag_outputs = {}
        for n in names:
            stem = n[:-len("_fragment.xyz")]
            if n.endswith("_fragment.xyz") and stem + ".out" in names:
                for f in (n, stem + ".out"):
                    with open(os.path.join(local, f), "wb") as fh:
                        fh.write(self.b.read_bytes(posixpath.join(work, f)))
                frag_outputs[os.path.join(local, n)] = os.path.join(local, stem + ".out")
        base = os.path.join(local, job["molecule"] + ".xyz")
        with open(base, "wb") as fh:
            fh.write(self.b.read_bytes(posixpath.join(work, job["molecule"] + "_molecule.xyz")))
        out_dir = os.path.join(local, "output", job["result"])
        msgs = []
        totals, notes = E.analyse_folder(base, frag_outputs, out_dir, job["result"], "ORCA", log=msgs.append,
                                         trim=trim)
        remote = self.p("output", job["result"])
        self.b.mkdir(remote)
        for f in os.listdir(out_dir):
            with open(os.path.join(out_dir, f), "rb") as fh:
                self.b.write_bytes(posixpath.join(remote, f), fh.read())
        ts = datetime.datetime.now().strftime("%Y-%m-%d %T")
        text = "".join(f"[{ts}] {m}\n" for m in msgs)
        for n in notes:
            m = re.match(r"(\S+\.out) has negative", n)
            text += (f"{m.group(1)} resulted in negative energies.\n" if m else f"[{ts}] {n}\n")
            if "not covered" in n:
                text += "Base molecule not fully covered. Make more fragments.\n"
        text += "".join(f"{k.capitalize()} strain is {v} kcal/mol\n" for k, v in totals.items())
        text += f"[{ts}] StrainViz analysis finished. (Mol3D Bridge, ORCA engine)\n"
        try:
            old = self.b.read_bytes(job["log"]).decode("utf-8", "replace")
        except IOError:
            old = ""
        self.b.write_bytes(job["log"], (old + text).encode())
        self._cache.pop(job["log"], None)
        return totals, notes

    def refresh_states(self, jobs):
        ids = [j["id"] for j in jobs[:80]]
        if not ids:
            return
        cmd = ("squeue -h -u \"$USER\" -o '%i|%T|%M|%N|%r'; echo '@@SACCT@@'; "
               f"sacct -n -P -X -j {','.join(ids)} -o JobID,State,Elapsed,ExitCode 2>/dev/null; echo '@@NOW@@'; date +%s")
        rc, out, err = self.b.run(cmd)
        if "@@SACCT@@" not in out:
            raise ClusterError("squeue failed: " + (err.strip().splitlines() or ["?"])[-1])
        sq, rest = out.split("@@SACCT@@", 1)
        sa, now = rest.split("@@NOW@@", 1)
        now = float(now.strip() or time.time())
        active = set()
        for line in sq.splitlines():
            p = line.strip().split("|")
            if len(p) >= 5 and p[0] in ids:
                active.add(p[0])
                self.state[p[0]] = {"state": p[1], "elapsed": p[2], "node": p[3],
                                    "reason": p[4] if p[1] == "PENDING" else ""}
        for line in sa.splitlines():
            p = line.strip().split("|")
            if len(p) >= 4 and p[0] in ids and p[0] not in active:
                self.state[p[0]] = {"state": p[1].split()[0], "elapsed": p[2], "node": "", "reason": "", "exit": p[3]}
        for j in jobs[:80]:
            st = self.state.get(j["id"])
            if j["id"] not in active and (st is None or st["state"] in ACTIVE) and now - j.get("submitted", 0) > 60:
                self.state[j["id"]] = dict(st or {"elapsed": "", "node": "", "reason": ""}, state="ENDED")

    def job_state(self, job):
        return self.state.get(job["id"], {"state": "?", "elapsed": "", "node": "", "reason": ""})

    def log(self, job, tail=400000):
        try:
            return self.b.read_bytes(job["log"], tail=tail).decode("utf-8", "replace")
        except Exception:  # noqa: BLE001
            return ""

    def progress(self, job, log_text=None):
        if job.get("kind") == "opt":
            return self.opt_progress(job)
        return parse_log(self.log(job) if log_text is None else log_text, job.get("fragments") or 0)

    def _cache_clear(self):
        self._cache.clear()

    def gaussian_errors(self, job):
        d = self.p("input", job["molecule"])
        cmd = (f"cd {shlex.quote(d)} 2>/dev/null && for f in *.out; do [ -f \"$f\" ] || continue; "
               f"[ $(stat -c %Y \"$f\") -ge {int(job.get('submitted', 0))} ] && "
               "tail -n 40 \"$f\" | grep -q 'Error termination' && echo \"$f\"; done; true")
        rc, out, _ = self.b.run(cmd)
        return [l.strip() for l in out.splitlines() if l.strip()]

    @staticmethod
    def job_program(job):
        return "ORCA" if job.get("engine") == "ORCA" else "Gaussian"

    def output_dir(self, job):
        """Where the job's Gaussian / ORCA outputs are written."""
        if job.get("kind") == "opt":
            return posixpath.dirname(job["log"])
        if job.get("work"):
            return job["work"]
        return self.p("input", job["molecule"])

    def newest_output(self, job, tail=200000):
        """(file name, end of the text) of the newest Gaussian or ORCA output of a job."""
        d = self.output_dir(job)
        exts = (".out", ".log") if job.get("kind") == "opt" else (".out",)
        try:
            files = [(mt, n) for n, isdir, mt, _ in self.b.listdir(d)
                     if n.endswith(exts) and not isdir and mt >= job.get("submitted", 0) - 5
                     and not n.startswith(("strainviz_", "slurm-"))]
        except IOError:
            return None, ""
        if not files:
            return None, ""
        name = max(files)[1]
        return name, self.b.read_bytes(posixpath.join(d, name), tail=tail).decode("utf-8", "replace")

    newest_gaussian_output = newest_output

    REMOVED = "/scratch/${USER}/strainviz-removed-calculations"

    def removal_plan(self, job):
        """Paths (in the project) that leave with this job. Folders another job still uses stay."""
        jobs = [j for j in self.jobs() if j["id"] != job["id"]]
        items = [job.get("log"), job.get("script")]
        mol = job["molecule"]
        if job.get("kind") == "opt":
            d = posixpath.dirname(job["log"])
            if not any(j.get("kind") == "opt" and posixpath.dirname(j.get("log", "")) == d for j in jobs):
                items.append(d)
        else:
            res = self.p("output", job.get("result", mol))
            if not any(j.get("kind") != "opt" and self.p("output", j.get("result", j["molecule"])) == res
                       for j in jobs):
                items.append(res)
            if job.get("engine") == "ORCA":
                w = job.get("work")
                if w and not any(j.get("work") == w for j in jobs):
                    items.append(w)
        files = []
        if job.get("kind") != "opt" and job.get("engine") != "ORCA" and not any(
                j.get("kind") != "opt" and j.get("engine") != "ORCA" and j["molecule"] == mol for j in jobs):
            files.append(self.p("input", mol))     # Gaussian outputs there; the fragment .xyz files stay
        return [x for x in items if x], files

    def remove_job(self, job):
        """Move the job's files to /scratch/$USER/strainviz-removed-calculations/<date>_<molecule>_<job>/
        (keeps your home folder small) and take the job off the list. Returns (folder, moved paths)."""
        if self.job_state(job).get("state") in ACTIVE:
            raise ClusterError(f"Job {job['id']} is still running – cancel it first.")
        items, gauss_dirs = self.removal_plan(job)
        stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
        q = shlex.quote
        dest_rel = f"{stamp}_{job['molecule']}_{job['id']}"
        script = [f'BASE="{self.REMOVED}"', 'mkdir -p "$BASE" || exit 3', f'DEST="$BASE"/{q(dest_rel)}',
                  'mkdir -p "$DEST" || exit 3', f"cd {q(self.root)} || exit 4"]
        for p in items:
            rel = posixpath.relpath(p, self.root) if p.startswith(self.root.rstrip("/") + "/") else posixpath.basename(p)
            script += [f'if [ -e {q(p)} ]; then mkdir -p "$DEST"/{q(posixpath.dirname(rel) or ".")} && '
                       f'mv -f -- {q(p)} "$DEST"/{q(rel)} && echo MOVED {q(rel)}; fi']
        for d in gauss_dirs:
            rel = posixpath.relpath(d, self.root)
            script += [f'if [ -d {q(d)} ]; then mkdir -p "$DEST"/{q(rel)}; '
                       f'for f in {q(d)}/*; do [ -f "$f" ] || continue; case "$f" in *.xyz) ;; *) '
                       f'mv -f -- "$f" "$DEST"/{q(rel)}/ && echo MOVED {q(rel)}/"$(basename "$f")";; esac; done; fi']
        script += [f'printf "Removed with Mol3D Bridge on %s from %s\\n" "$(date)" {q(self.root)} > "$DEST/README.txt"',
                   'echo "DEST $DEST"']
        rc, out, err = self.b.run("\n".join(script))
        if rc == 3:
            raise ClusterError("Could not create the folder for removed calculations in the scratch space "
                               f"({self.REMOVED}). Nothing was moved.")
        if rc != 0:
            raise ClusterError("Removing failed: " + (err or out).strip()[-300:])
        dest = next((l[5:].strip() for l in out.splitlines() if l.startswith("DEST ")), "")
        moved = [l[6:].strip() for l in out.splitlines() if l.startswith("MOVED ")]
        self._save_jobs([j for j in self.jobs() if j["id"] != job["id"]])
        self.state.pop(job["id"], None)
        for p in items:
            self._cache.pop(p, None)
        return dest, moved

    def cancel(self, job):
        rc, out, err = self.b.run(f"scancel {shlex.quote(job['id'])}")
        if rc != 0:
            raise ClusterError("scancel failed: " + (err or out).strip()[:200])
        self.state[job["id"]] = dict(self.job_state(job), state="CANCELLING")

    # ------------------------------------------------------------------ results
    def results(self):
        out = []
        try:
            entries = self.b.listdir(self.p("output"))
        except IOError:
            return out
        for name, isdir, mt, _ in sorted(entries, key=lambda e: e[0].lower()):
            if not isdir:
                continue
            files = {n: m for n, d, m, _ in self.b.listdir(self.p("output", name)) if not d}
            if "total_force.txt" in files or any(n.endswith("_total.txt") for n in files):
                out.append({"name": name, "mtime": max(files.values()) if files else mt, "files": sorted(files)})
        return out

    def download_result(self, res, dest_dir, jobs=None):
        """Copy output/NAME/ (txt, xyz, tcl) to dest_dir/NAME and add strainviz_info.json."""
        local = os.path.join(dest_dir, res["name"])
        os.makedirs(local, exist_ok=True)
        for f in res["files"]:
            if f.endswith((".txt", ".xyz", ".tcl")):
                data = self.b.read_bytes(self.p("output", res["name"], f))
                with open(os.path.join(local, f), "wb") as fh:
                    fh.write(data)
        info = {"molecule": res["name"], "cluster": getattr(self.b, "label", ""),
                "folder": self.p("output", res["name"]), "flags": []}
        js = [j for j in (jobs if jobs is not None else self.jobs())
              if j.get("result", j["molecule"]) == res["name"] and j.get("kind") != "opt"]
        if js:
            p = self.progress(js[0])
            info.update(theory=js[0].get("theory"), job_id=js[0].get("id"))
        else:                                              # runs submitted the old way
            try:
                p = parse_log(self.b.read_bytes(self.p("output", res["name"] + ".txt")).decode("utf-8", "replace"), 0)
            except Exception:  # noqa: BLE001
                p = None
        if p:
            if p["negative"]:
                info["flags"].append("negative strain energies in: " + ", ".join(sorted(p["negative"])))
            if p["not_covered"]:
                info["flags"].append("base molecule not fully covered by fragments")
            if p["failed"]:
                info["flags"].append("Gaussian failed for: " + ", ".join(sorted(p["failed"])))
        with open(os.path.join(local, "strainviz_info.json"), "w") as fh:
            json.dump(info, fh, indent=1)
        return local
