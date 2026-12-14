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
def env_dir(base_dir):
    return os.path.join(base_dir, "env")


def env_python(base_dir):
    e = env_dir(base_dir)
    return os.path.join(e, "python.exe") if WIN else os.path.join(e, "bin", "python")


def find_dmf_python(base_dir):
    """The Python of Mol3D Bridge's DMF environment, if it is installed and complete."""
    py = env_python(base_dir)
    return py if os.path.isfile(py) and os.path.isfile(os.path.join(base_dir, "READY")) else None


def _key():
    import platform
    if WIN:
        return "win"
    if sys.platform == "darwin":
        return "mac-arm" if platform.machine() in ("arm64", "aarch64") else "mac-x86"
    return "linux"


def _stream(cmd, progress, cancel, env=None, cwd=None):
    e = dict(os.environ)
    for k in ("PYTHONHOME", "PYTHONPATH", "VIRTUAL_ENV", "CONDA_PREFIX"):
        e.pop(k, None)
    e.update(PYTHONIOENCODING="utf-8", PYTHONUTF8="1", PIP_NO_INPUT="1", PIP_DISABLE_PIP_VERSION_CHECK="1",
             PYTHONUNBUFFERED="1")
    e.update(env or {})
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
        raise RuntimeError(f"'{os.path.basename(cmd[0])} {' '.join(cmd[1:3])}' failed (exit code {rc}).\n{tail}")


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
    if not os.path.isfile(env_python(base_dir)):
        if progress:
            progress("Installing Python 3.12, ASE and cyipopt from conda-forge (a few minutes) …")
        _stream([mm, "create", "-y", "-p", env, "-c", "conda-forge", "--override-channels",
                 "python=3.12", "ase", "cyipopt", "numpy", "scipy"], progress, cancel, menv)
    py = env_python(base_dir)
    if progress:
        progress(f"Installing PyDMF {PYDMF_VERSION} …")
    _stream([py, "-m", "pip", "install", f"pydmf=={PYDMF_VERSION}"], progress, cancel)
    _stream([py, "-c", "import dmf, cyipopt, ase, sys; print('PyDMF ready – cyipopt', cyipopt.__version__, "
             "'– ASE', ase.__version__, '– Python', sys.version.split()[0])"], progress, cancel)
    with open(os.path.join(base_dir, "READY"), "w") as fh:
        fh.write(PYDMF_VERSION + "\n")
    try:                                   # package caches are not needed any more
        import shutil
        shutil.rmtree(os.path.join(root, "pkgs"), ignore_errors=True)
    except OSError:
        pass
    return py


# ----------------------------------------------------------------------------- the run script
SCRIPT = r'''# Written by Mol3D Bridge: Direct MaxFlux (PyDMF) reaction path with xtb energies and forces.
# Koda & Saito, J. Chem. Theory Comput. 20, 2798 (2024); FB-ENM: 20, 7176 (2024); 21, 3513 (2025).
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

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
    env = dict(os.environ, PYTHONUNBUFFERED="1", PYTHONIOENCODING="utf-8", PYTHONUTF8="1")
    for k in ("PYTHONHOME", "PYTHONPATH", "VIRTUAL_ENV"):
        env.pop(k, None)
    proc = subprocess.Popen([python, "dmf_run.py"], cwd=workdir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            env=env, text=True, encoding="utf-8", errors="replace", bufsize=1, **_NOWIN)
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
