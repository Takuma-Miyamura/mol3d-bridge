"""Direct MaxFlux (DMF) reaction path → TS guess, as an alternative to pysisyphus' growing string.

PyDMF (S.-i. Koda, S. Saito; https://shin1koda.github.io/dmf/) optimizes the whole reaction path as a B-spline
with a variational ("max flux") objective; at large β the highest point of the path approximates the transition
state. Only energies and forces are needed (here: xtb). The TS guess is then refined by pysisyphus (TS optimization,
Hessian, IRC, optimization of the IRC ends) exactly like after the growing string.

PyDMF needs cyipopt (the IPOPT optimizer), which is only reliably available from conda-forge. Mol3D Bridge
therefore installs it into a private environment with micromamba (one file, checksum-pinned below) – nothing else
on the PC is changed.

References
  S.-i. Koda, S. Saito, J. Chem. Theory Comput. 20, 2798–2811 (2024)  – direct MaxFlux      doi:10.1021/acs.jctc.3c01246
  S.-i. Koda, S. Saito, J. Chem. Theory Comput. 20, 7176–7187 (2024)  – FB-ENM initial path doi:10.1021/acs.jctc.4c00792
  S.-i. Koda, S. Saito, J. Chem. Theory Comput. 21, 3513–3522 (2025)  – correlated FB-ENM   doi:10.1021/acs.jctc.4c01549
"""
from __future__ import annotations

import hashlib
import os
import subprocess
import sys
from dataclasses import dataclass

from . import core

PYDMF_VERSION = "1.2.2"
MICROMAMBA_VERSION = "2.10.0-0"
_MM = f"https://github.com/mamba-org/micromamba-releases/releases/download/{MICROMAMBA_VERSION}/"
MICROMAMBA = {                       # asset → sha256 (refused if the download differs)
    "win": ("micromamba-win-64", "f8b4284bd4eb1134122eaf93b3ea6c7be567e596de5829e1a6f478e34e41974a"),
    "linux": ("micromamba-linux-64", "701f39c06f8e6a670a0e186c8479b9e5c0502a2f0cda6cef65d83bdd2875e8bd"),
    "mac-arm": ("micromamba-osx-arm64", "c547639f5caf742236641c362746abb4a3505774753ecd08fe341643670c4c01"),
    "mac-x86": ("micromamba-osx-64", "8421462a1ef1df9f7acd114f9e2a24c1332ce4f4e29f44465b4acb44e2755172"),
}
WIN = sys.platform.startswith("win")
_NOWIN = {"creationflags": 0x08000000} if WIN else {}

REFERENCE = ("S.-i. Koda, S. Saito, J. Chem. Theory Comput. 20, 2798 (2024) – direct MaxFlux; "
             "J. Chem. Theory Comput. 20, 7176 (2024) and 21, 3513 (2025) – FB-ENM initial path")


@dataclass
class DMFSettings:
    nmove: int = 5               # movable images on the path (DMF evaluates nmove + 2 points)
    beta: float = 10.0           # 1/eV – larger: the path concentrates on the barrier top (TS)
    tol: str = "middle"          # tight | middle | loose (IPOPT dual infeasibility 0.04 / 0.10 / 0.20)
    update_teval: bool = True    # put the points closer together near the barrier top
    correlated: bool = True      # correlated FB-ENM initial path (recommended)
    max_iter: int = 500


# ----------------------------------------------------------------------------- installation
# Bumped when the environment recipe changes; an older environment is rebuilt by "DMF (PyDMF)…".
# 2: OpenBLAS instead of MKL (MKL on Windows could crash inside Ipopt with 0xC06D007F when another
#    libiomp5md/libomp DLL was found first) – also ~600 MB smaller.
ENV_RECIPE = "2"
CONDA_PKGS = ["python=3.12", "ase", "cyipopt", "numpy", "scipy", "libblas=*=*openblas", "liblapack=*=*openblas"]

# Small real Ipopt + FB-ENM run, so a broken install is found at install time and not in the middle of a job.
SELFTEST = (
    "import faulthandler, os, sys; faulthandler.enable()\n"
    "import numpy as np, cyipopt, ase\n"
    "from ase import Atoms\n"
    "from dmf import interpolate_fbenm\n"
    "h = [[0.94, 0, 0.38], [-0.47, 0.814, 0.38], [-0.47, -0.814, 0.38]]\n"
    "a = Atoms('NH3', [[0, 0, 0]] + h)\n"
    "b = Atoms('NH3', [[0, 0, 0]] + [[x, y, -z] for x, y, z in h])\n"
    "sys.stdout.flush(); keep = os.dup(1); os.dup2(os.open(os.devnull, os.O_WRONLY), 1)\n"
    "try:\n"
    "    ini = interpolate_fbenm([a, b])\n"
    "finally:\n"
    "    os.dup2(keep, 1)\n"
    "z = [im.positions[1, 2] - im.positions[0, 2] for im in ini.images]\n"
    "assert len(z) > 2 and z[0] * z[-1] < 0, z\n"
    "print('PyDMF ready – cyipopt', cyipopt.__version__, '– ASE', ase.__version__, '– Python', sys.version.split()[0],"
    " '– Ipopt test passed (NH3 inversion path)')\n")


def env_dir(base_dir):
    return os.path.join(base_dir, "env")


def env_python(base_dir):
    e = env_dir(base_dir)
    return os.path.join(e, "python.exe") if WIN else os.path.join(e, "bin", "python")


def find_dmf_python(base_dir):
    """The Python of Mol3D Bridge's DMF environment, if it is installed and complete."""
    py = env_python(base_dir)
    return py if os.path.isfile(py) and ready_state(base_dir) == "ok" else None


def ready_state(base_dir):
    """'ok', 'old' (installed with an older recipe – needs a rebuild) or 'missing'."""
    try:
        with open(os.path.join(base_dir, "READY")) as fh:
            parts = fh.read().split()
    except OSError:
        return "missing"
    if not os.path.isfile(env_python(base_dir)):
        return "missing"
    return "ok" if parts[1:2] == [ENV_RECIPE] else "old"


def child_env(python=None, extra=None):
    """Environment for a child Python (DMF / pysisyphus) that must not see Mol3D Bridge's own DLLs or paths."""
    e = dict(os.environ)
    for k in ("PYTHONHOME", "PYTHONPATH", "VIRTUAL_ENV", "CONDA_PREFIX", "QT_PLUGIN_PATH", "QML2_IMPORT_PATH"):
        e.pop(k, None)
    own = [os.path.normcase(os.path.abspath(p)) for p in
           (getattr(sys, "_MEIPASS", None), os.path.dirname(sys.executable) if getattr(sys, "frozen", False) else None)
           if p]
    path = [p for p in e.get("PATH", "").split(os.pathsep)
            if p and not any(os.path.normcase(os.path.abspath(p)).startswith(o) for o in own)]
    if python:
        root = os.path.dirname(python) if WIN else os.path.dirname(os.path.dirname(python))
        first = ([root, os.path.join(root, "Library", "mingw-w64", "bin"), os.path.join(root, "Library", "usr", "bin"),
                  os.path.join(root, "Library", "bin"), os.path.join(root, "Scripts")] if WIN
                 else [os.path.join(root, "bin")])
        path = [p for p in first if os.path.isdir(p)] + path
        if os.path.isdir(os.path.join(root, "conda-meta")):
            e["CONDA_PREFIX"] = root
    e["PATH"] = os.pathsep.join(path)
    e.update(PYTHONIOENCODING="utf-8", PYTHONUTF8="1", PYTHONUNBUFFERED="1", PYTHONFAULTHANDLER="1",
             KMP_DUPLICATE_LIB_OK="TRUE")
    e.update(extra or {})
    return e


class clean_dll_search:
    """A frozen Windows app has SetDllDirectory(<app folder>); child processes inherit it and could load
    Mol3D Bridge's DLLs instead of their own. Reset it around Popen."""

    def __enter__(self):
        self.reset = False
        if WIN and getattr(sys, "frozen", False):
            try:
                import ctypes
                ctypes.windll.kernel32.SetDllDirectoryW(None)
                self.reset = True
            except Exception:  # noqa: BLE001
                pass
        return self

    def __exit__(self, *a):
        if self.reset:
            try:
                import ctypes
                ctypes.windll.kernel32.SetDllDirectoryW(getattr(sys, "_MEIPASS", None))
            except Exception:  # noqa: BLE001
                pass
        return False


_WIN_CODES = {
    0xC06D007E: "a DLL that the program needs was not found",
    0xC06D007F: "a DLL was found but is the wrong version (procedure not found) – usually another program's "
                "DLL found first",
    0xC0000005: "access violation (the program crashed)",
    0xC00000FD: "stack overflow",
    0xC0000135: "a DLL that the program needs was not found",
    0xC0000139: "a DLL entry point was not found (wrong DLL version)",
    0xC0000409: "the program stopped itself after an internal error",
    0xC000001D: "illegal instruction (built for a newer CPU)",
}


def explain_exit(rc):
    """'exit code 3228369023 (0xC06D007F: …)' – readable text for Windows crash codes."""
    if rc is None:
        return "no exit code"
    u = rc & 0xFFFFFFFF
    if u in _WIN_CODES:
        return f"exit code {rc} (0x{u:08X}: {_WIN_CODES[u]})"
    if rc < 0 and not WIN:
        import signal
        try:
            return f"exit code {rc} ({signal.Signals(-rc).name})"
        except ValueError:
            pass
    return f"exit code {rc}"


def _key():
    import platform
    if WIN:
        return "win"
    if sys.platform == "darwin":
        return "mac-arm" if platform.machine() in ("arm64", "aarch64") else "mac-x86"
    return "linux"


def _stream(cmd, progress, cancel, env=None, cwd=None, python=None):
    e = child_env(python, dict(PIP_NO_INPUT="1", PIP_DISABLE_PIP_VERSION_CHECK="1"))
    e.pop("CONDA_PREFIX", None) if python is None else None
    e.update(env or {})
    with clean_dll_search():
        proc = subprocess.Popen(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=e, text=True,
                                encoding="utf-8", errors="replace", bufsize=1, **_NOWIN)
    out = []
    for line in proc.stdout:
        out.append(line)
        if progress:
            progress(line.rstrip())
        if cancel is not None and cancel.is_set():
            proc.kill()
            proc.wait()
            raise core.Cancelled()
    rc = proc.wait()
    if rc != 0:
        tail = "".join(out[-8:]).strip()
        raise RuntimeError(f"'{os.path.basename(cmd[0])} {' '.join(cmd[1:3])}' failed ({explain_exit(rc)}).\n{tail}")


def install(base_dir, progress=None, cancel=None):
    """micromamba (checksum-checked) → conda-forge: Python 3.12, ASE, cyipopt → pip: pydmf. Returns python."""
    from . import net
    os.makedirs(base_dir, exist_ok=True)
    name, sha = MICROMAMBA[_key()]
    mm = os.path.join(base_dir, "micromamba.exe" if WIN else "micromamba")
    if not os.path.isfile(mm):
        if progress:
            progress(f"Downloading micromamba {MICROMAMBA_VERSION} …")
        tmp = mm + ".part"
        net.download(_MM + name, tmp, progress, cancel, "Downloading micromamba")
        h = hashlib.sha256()
        with open(tmp, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        if h.hexdigest() != sha:
            os.remove(tmp)
            raise RuntimeError("The micromamba download is corrupted (checksum mismatch). Please try again.")
        os.replace(tmp, mm)
        if not WIN:
            os.chmod(mm, 0o755)
    root = os.path.join(base_dir, "mamba")
    env = env_dir(base_dir)
    menv = {"MAMBA_ROOT_PREFIX": root}
    if os.path.isdir(env) and ready_state(base_dir) != "ok":
        if progress:
            progress("Removing the old DMF environment (it is rebuilt with OpenBLAS) …")
        import shutil
        try:
            os.remove(os.path.join(base_dir, "READY"))
        except OSError:
            pass
        shutil.rmtree(env, ignore_errors=True)
    if not os.path.isfile(env_python(base_dir)):
        if progress:
            progress("Installing Python 3.12, ASE and cyipopt (OpenBLAS) from conda-forge (a few minutes) …")
        _stream([mm, "create", "-y", "-p", env, "-c", "conda-forge", "--override-channels"] + CONDA_PKGS,
                progress, cancel, menv)
    py = env_python(base_dir)
    if progress:
        progress(f"Installing PyDMF {PYDMF_VERSION} …")
    _stream([py, "-m", "pip", "install", f"pydmf=={PYDMF_VERSION}"], progress, cancel, python=py)
    if progress:
        progress("Testing Ipopt and the FB-ENM interpolation …")
    _stream([py, "-c", SELFTEST], progress, cancel, python=py, cwd=base_dir)
    with open(os.path.join(base_dir, "READY"), "w") as fh:
        fh.write(f"{PYDMF_VERSION} {ENV_RECIPE}\n")
    try:                                   # package caches are not needed any more
        import shutil
        shutil.rmtree(os.path.join(root, "pkgs"), ignore_errors=True)
    except OSError:
        pass
    return py


# ----------------------------------------------------------------------------- the run script
SCRIPT = r'''# Written by Mol3D Bridge: Direct MaxFlux (PyDMF) reaction path with xtb energies and forces.
# Koda & Saito, J. Chem. Theory Comput. 20, 2798 (2024); FB-ENM: 20, 7176 (2024); 21, 3513 (2025).
import faulthandler
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

faulthandler.enable()                      # a crash inside a DLL prints where it happened
if os.name == "nt":                        # use this environment's own DLLs only
    try:
        import ctypes
        ctypes.windll.kernel32.SetDllDirectoryW(None)
    except Exception:  # noqa: BLE001
        pass
    for _d in ("Library/bin", "Library/mingw-w64/bin", ""):
        _p = os.path.join(sys.prefix, _d)
        if os.path.isdir(_p):
            os.add_dll_directory(_p)

import numpy as np
from ase.calculators.calculator import Calculator, all_changes
from ase.io import read, write
from ase.units import Bohr, Hartree

P = json.load(open("dmf_settings.json"))
XTB_EXE = P["xtb"]
HERE = os.path.abspath(".")
SCR = os.path.join(HERE, "dmf_xtb")
os.makedirs(SCR, exist_ok=True)


def log(*a):
    print(*a, flush=True)


def xtb_args():
    a = ["--chrg", str(P["charge"]), "--uhf", str(P["mult"] - 1)]
    a += ["--gfnff"] if P["gfn"] == "ff" else ["--gfn", str(P["gfn"])]
    if P["gfn"] != "ff":
        a += ["--etemp", str(P["etemp"])]
    if P["solvent"] and P["solvent"] != "none":
        a += ["--alpb", P["solvent"]]
    return a


def run_xtb(atoms, extra, threads, keep=None):
    d = tempfile.mkdtemp(dir=SCR)
    write(os.path.join(d, "m.xyz"), atoms)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), MKL_NUM_THREADS=str(threads), OMP_STACKSIZE="1G")
    r = subprocess.run([XTB_EXE, "m.xyz"] + extra + xtb_args(), cwd=d, env=env, capture_output=True, text=True)
    if r.returncode != 0:
        shutil.rmtree(d, ignore_errors=True)
        raise RuntimeError("xtb failed:\n" + (r.stdout + r.stderr)[-1500:])
    return d


def read_gradient(d, n):
    """Energy (Eh) and gradient (Eh/bohr) from xtb's Turbomole 'gradient' file (or m.engrad)."""
    g = os.path.join(d, "gradient")
    if os.path.isfile(g):
        lines = open(g).read().splitlines()
        i = [k for k, l in enumerate(lines) if l.strip().startswith("cycle")][-1]
        e = float(lines[i].split("=")[2].split()[0].replace("D", "E"))
        grad = np.array([[float(x.replace("D", "E")) for x in l.split()[:3]]
                         for l in lines[i + 1 + n:i + 1 + 2 * n]])
        return e, grad
    t = [l for l in open(os.path.join(d, "m.engrad")).read().splitlines() if l.strip() and not l.startswith("#")]
    e = float(t[1])
    grad = np.array([float(x) for x in t[2:2 + 3 * n]]).reshape(n, 3)
    return e, grad


class XTB(Calculator):
    implemented_properties = ["energy", "forces"]

    def __init__(self, threads=1, **kw):
        super().__init__(**kw)
        self.threads = threads

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        d = run_xtb(self.atoms, ["--grad"], self.threads)
        try:
            e, g = read_gradient(d, len(self.atoms))
        finally:
            shutil.rmtree(d, ignore_errors=True)
        self.results["energy"] = e * Hartree
        self.results["forces"] = -g * Hartree / Bohr


def preopt(fn):
    out = fn.replace(".xyz", "_preopt.xyz")
    log(f"Pre-optimizing {fn} with xtb …")
    d = run_xtb(read(fn), ["--opt", "normal"], P["pal"])
    shutil.copy(os.path.join(d, "xtbopt.xyz"), out)
    shutil.rmtree(d, ignore_errors=True)
    return out


def frames_with_energies(fn, images, energies_ev):
    with open(fn, "w") as fh:
        for a, e in zip(images, energies_ev):
            pos = a.get_positions()
            fh.write(f"{len(a)}\n{e / Hartree:.10f}\n")
            for s, (x, y, z) in zip(a.get_chemical_symbols(), pos):
                fh.write(f"{s:<2} {x:14.8f} {y:14.8f} {z:14.8f}\n")


from dmf import DirectMaxFlux, interpolate_fbenm  # noqa: E402

r_fn, p_fn = "reactant.xyz", "product.xyz"
if P["preopt"]:
    r_fn, p_fn = preopt(r_fn), preopt(p_fn)
ref = [read(r_fn), read(p_fn)]

log("Initial path: FB-ENM interpolation" + (" (correlated)" if P["correlated"] else "") + " …")
ini = interpolate_fbenm(ref, correlated=P["correlated"])
write("dmf_ini.traj", ini.images)
coefs = ini.coefs.copy()

nimg = P["nmove"] + 2
threads = max(1, P["pal"] // nimg)
log(f"Direct MaxFlux: nmove={P['nmove']}, beta={P['beta']} 1/eV, tol={P['tol']}, "
    f"{nimg} xtb runs side by side with {threads} thread(s) each")
CYCLE = [0]


class LiveDMF(DirectMaxFlux):
    def intermediate(self, *args, **kw):
        res = super().intermediate(*args, **kw)
        try:
            CYCLE[0] += 1
            en = [float(x) + float(self.e0) for x in self.energies]      # eV, no new xtb runs
            frames_with_energies(f"cycle_{CYCLE[0]:03d}.trj", self.images, en)
            log(f"DMF iteration {CYCLE[0]}: highest point {max(en) - min(en):.3f} eV above the lowest")
        except Exception as ex:  # noqa: BLE001
            log("(path not written:", ex, ")")
        return res


mx = LiveDMF(ref, coefs=coefs, nmove=P["nmove"], beta=P["beta"], update_teval=P["update_teval"],
             calc_factory=lambda i: XTB(threads=threads), parallel=True)
for im in mx.images:
    if im.calc is None:
        im.calc = XTB(threads=threads)
mx.add_ipopt_options({"max_iter": int(P["max_iter"])})
t0 = time.time()
try:
    mx.solve(tol=P["tol"])
except Exception as ex:  # noqa: BLE001 – rare: the adaptive t_eval update fails on an odd profile
    if not P["update_teval"]:
        raise
    log(f"Adaptive point placement failed ({ex}) – continuing from the current path with fixed points …")
    mx = LiveDMF(ref, coefs=mx.coefs.copy(), nmove=P["nmove"], beta=P["beta"], update_teval=False,
                 calc_factory=lambda i: XTB(threads=threads), parallel=True)
    mx.add_ipopt_options({"max_iter": int(P["max_iter"])})
    mx.solve(tol=P["tol"])
log(f"DMF finished in {time.time() - t0:.0f} s")

write("dmf_fin.traj", mx.images)
if mx.energies is not None:
    frames_with_energies("dmf_path.trj", mx.images, [float(x) + float(mx.e0) for x in mx.energies])
tmax = mx.history.images_tmax[-1] if getattr(mx.history, "images_tmax", None) else None
if tmax is None:
    tmax = mx.images[int(np.argmax(mx.energies))]
tmax = tmax.copy()
tmax.calc = XTB(threads=P["pal"])
e = tmax.get_potential_energy()
frames_with_energies("dmf_ts_guess.xyz", [tmax], [e])
log(f"TS guess (highest point of the DMF path) written: dmf_ts_guess.xyz, E = {e / Hartree:.8f} Eh")
shutil.rmtree(SCR, ignore_errors=True)
'''


def tsopt_yaml(s, fn="dmf_ts_guess.xyz") -> str:
    """pysisyphus input that refines the DMF TS guess: TS optimization (+ Hessian), IRC, IRC end optimization."""
    L = ["geom:", f" type: {'cart' if s.coord_type == 'cart' else 'redund'}", f" fn: {fn}"]
    L += ["tsopt:", f" type: {s.tsopt_type}", f" do_hess: {s.do_hess}", f" thresh: {s.thresh}",
          f" hessian_recalc: {s.hessian_recalc}"]
    L += ["irc:", f" type: {s.irc_type}", f" rms_grad_thresh: {s.rms_grad_thresh}"]
    L.append("endopt:" if s.endopt else "# endopt: (off)")
    L += ["calc:", f" type: {s.calc_type}", f" pal: {s.pal}"]
    if s.calc_type == "xtb":
        if s.gfn != 2:
            L.append(f" gfn: {s.gfn}")
        L.append(f" etemp: {s.etemp:g}")
        if s.solvent and s.solvent != "none":
            L.append(f" alpb: {s.solvent}")
    L += [f" charge: {s.charge}", f" mult: {s.mult}"]
    return "\n".join(L) + "\n"


def write_inputs(workdir, s, d: DMFSettings, xtb_path):
    import json
    with open(os.path.join(workdir, "dmf_run.py"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(SCRIPT)
    P = dict(xtb=xtb_path, charge=s.charge, mult=s.mult, gfn=s.gfn, etemp=s.etemp, solvent=s.solvent,
             pal=s.pal, preopt=s.preopt, nmove=d.nmove, beta=d.beta, tol=d.tol, update_teval=d.update_teval,
             correlated=d.correlated, max_iter=d.max_iter)
    with open(os.path.join(workdir, "dmf_settings.json"), "w", encoding="utf-8") as fh:
        json.dump(P, fh, indent=1)


def run(python, workdir, progress=None, cancel=None):
    """Run dmf_run.py; the output also goes to dmf.log. Returns the exit code."""
    env = child_env(python)
    with clean_dll_search():
        proc = subprocess.Popen([python, "-X", "faulthandler", "dmf_run.py"], cwd=workdir, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, env=env, text=True, encoding="utf-8", errors="replace",
                                bufsize=1, **_NOWIN)
    with open(os.path.join(workdir, "dmf.log"), "w", encoding="utf-8") as logf:
        for line in proc.stdout:
            logf.write(line)
            if progress:
                progress(line.rstrip("\n"))
            if cancel is not None and cancel.is_set():
                proc.kill()
                break
    rc = proc.wait()
    if cancel is not None and cancel.is_set():
        raise core.Cancelled()
    return rc
