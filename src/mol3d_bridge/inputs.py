"""Gaussian / ORCA inputs by calculation type (no GUI): route / keywords, extra blocks, user templates."""
from __future__ import annotations

import json
import math
import re

import numpy as np

JOBS = [
    ("sp", "Single point"),
    ("opt", "Optimization"),
    ("optfreq", "Optimization + frequencies"),
    ("freq", "Frequencies"),
    ("ts", "Transition state (+ frequencies)"),
    ("irc", "IRC (from a transition state)"),
    ("scan", "Relaxed scan (bond / angle / dihedral)"),
    ("td", "TDDFT – excited states (UV-vis, CD)"),
    ("tdopt", "TDDFT – excited-state optimization"),
    ("nmr", "NMR shieldings (GIAO)"),
    ("nbo", "NBO analysis"),
    ("epr", "EPR: g-tensor + hyperfine (ORCA 5)"),
    ("stable", "Wavefunction stability"),
    ("diradical", "Diradical character – broken-symmetry UHF/UKS (then Calculate ▸ Diradical character)"),
    ("casscf", "CASSCF – stepwise (natural orbitals → CASSCF → NEVPT2)"),
    ("optsp", "Two steps: optimization + frequencies, then a single point at a higher level"),
    ("custom", "Custom (keywords as typed)"),
]
JOB_NAMES = dict(JOBS)
ONLY = {"epr": ("ORCA",), "stable": ("Gaussian",)}

METHODS = {
    "Gaussian": ["B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ", "B3LYP/def2SVP EmpiricalDispersion=GD3BJ",
                 "wB97XD/def2TZVP", "M062X/6-311+G(d,p) Int=UltraFine", "M062X/6-31G(d)",
                 "PBE1PBE/def2SVP EmpiricalDispersion=GD3BJ", "CAM-B3LYP/def2TZVP", "B3LYP/6-311+G(2d,p)",
                 "HF/6-31G(d)"],
    "ORCA": ["r2SCAN-3c", "B3LYP D3BJ def2-SVP", "PBE0 D4 def2-TZVP", "wB97X-D4 def2-TZVP", "wB97M-V def2-TZVP",
             "CAM-B3LYP D3BJ def2-TZVP", "B2PLYP D3BJ def2-TZVP def2-TZVP/C", "DLPNO-CCSD(T) cc-pVTZ cc-pVTZ/C",
             "B3LYP def2-TZVP", "PBE0 EPR-II", "XTB2"],
}
SOLVENTS = ["water", "acetonitrile", "methanol", "ethanol", "dichloromethane", "chloroform", "tetrahydrofuran",
            "toluene", "dimethylsulfoxide", "benzene", "acetone", "n-hexane", "n,n-dimethylformamide"]
ORCA_SOLV = {"dichloromethane": "CH2Cl2", "tetrahydrofuran": "THF", "dimethylsulfoxide": "DMSO",
             "n-hexane": "hexane", "n,n-dimethylformamide": "DMF"}
GAUSS_SOLV = {"n-hexane": "n-hexane", "n,n-dimethylformamide": "n,n-dimethylformamide"}
MODELS = ["none", "SMD", "CPCM"]
EPR_NUCLEI = ("H", "N", "F", "P", "C", "Cu", "Mn", "Fe", "Co", "V", "Ni", "Ti", "Cr", "Mo", "Ru", "Ag", "Si", "B")


def default_options():
    return {"nstates": 20, "root": 1, "irc_points": 50, "scan_atoms": "", "scan_steps": 10, "scan_step": 0.1,
            "triplets": False, "cas_nel": 2, "cas_norb": 2, "cas_nroots": 1, "nevpt2": True,
            "cas_start": "mp2nat", "cas_moinp": "", "sp_method": "", "charge": 0}


SP_DEFAULT = {"Gaussian": "M062X/def2TZVP", "ORCA": "DLPNO-CCSD(T) cc-pVTZ cc-pVTZ/C TightPNO"}
CAS_BASIS = {"Gaussian": "def2SVP", "ORCA": "def2-SVP"}


def _basis_of(method, program):
    """The basis set inside a method field ('B3LYP/6-31G(d)' → 6-31G(d); 'PBE0 D4 def2-TZVP' → def2-TZVP)."""
    m = method.strip()
    if program == "Gaussian":
        return m.split()[0].split("/", 1)[1] if "/" in m.split()[0] else m.split()[0]
    toks = [t for t in m.split() if re.match(r"(?i)^(def2-|ma-def2|cc-p|aug-cc|6-3|sto-|ano-|x2c-|epr-|pc)", t)
            and "/" not in t]
    return toks[0] if toks else m.split()[0]


def _aux_c(basis):
    return f"{basis}/C" if re.match(r"(?i)^(def2-|ma-def2|cc-p|aug-cc)", basis) else ""


def _coords(symbols, xyz):
    return "\n".join(f"  {s:<2s} {p[0]:14.8f} {p[1]:14.8f} {p[2]:14.8f}" for s, p in zip(symbols, xyz))


def _scan_value(xyz, atoms):
    p = [np.asarray(xyz[a], float) for a in atoms]
    if len(atoms) == 2:
        return float(np.linalg.norm(p[0] - p[1]))
    if len(atoms) == 3:
        u, v = p[0] - p[1], p[2] - p[1]
        return math.degrees(math.acos(max(-1, min(1, np.dot(u, v) / np.linalg.norm(u) / np.linalg.norm(v)))))
    b0, b1, b2 = p[0] - p[1], p[2] - p[1], p[3] - p[2]
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return math.degrees(math.atan2(np.dot(np.cross(b1n, v), w), np.dot(v, w)))


def parse_atoms(text, n_atoms):
    """'3 7' or '3-7' or '3,7,9' (1-based) → 0-based list of 2–4 atoms."""
    import re
    nums = [int(x) for x in re.findall(r"\d+", text or "")]
    if not 2 <= len(nums) <= 4:
        raise ValueError("Give 2, 3 or 4 atom numbers (1-based) for the scan – bond, angle or dihedral. "
                         "Tip: click the atoms in the 3D view before opening this window.")
    if any(not 1 <= a <= n_atoms for a in nums) or len(set(nums)) != len(nums):
        raise ValueError(f"Scan atoms must be different numbers from 1 to {n_atoms}.")
    return [a - 1 for a in nums]


def build(program, job, method, model="none", solvent="water", opts=None, symbols=(), xyz=None, mult=1, charge=None):
    """→ (route / keyword line, text after the coordinates (Gaussian) or blocks (ORCA), notes)."""
    o = dict(default_options(), **(opts or {}))
    if charge is not None:
        o["charge"] = charge
    notes = []
    nghost = sum(1 for x in symbols if x in ("*", "X", "Bq"))
    if nghost:
        notes.append(f"{nghost} NICS probe(s): " + ("Bq" if program == "Gaussian" else "H: ghost atoms") +
                     " – NICS = −(isotropic shielding there)" + ("" if job in ("nmr", "custom") else
                                                                 " – choose NMR to compute it"))
    method = " ".join(method.split())
    orca = program.startswith("ORCA")
    if job in ONLY and program.split()[0] not in ONLY[job]:
        raise ValueError(f"{JOB_NAMES[job]} is only offered for {' / '.join(ONLY[job])}.")
    n = len(symbols)
    scan = None
    if job == "scan":
        atoms = parse_atoms(o["scan_atoms"], n)
        kind = "BAD"[len(atoms) - 2]
        start = _scan_value(xyz, atoms) if xyz is not None else 0.0
        steps, step = int(o["scan_steps"]), float(o["scan_step"])
        scan = (kind, atoms, start, steps, step)
    if not orca:
        kw = {"sp": "", "opt": "opt", "optfreq": "opt freq", "freq": "freq",
              "ts": "opt=(ts,calcfc,noeigentest) freq", "irc": f"irc=(calcfc,maxpoints={int(o['irc_points'])},stepsize=10)",
              "scan": "opt=modredundant", "td": f"td=(nstates={int(o['nstates'])}{',50-50' if o['triplets'] else ''})",
              "tdopt": f"opt td=(nstates={int(o['nstates'])},root={int(o['root'])})", "nmr": "nmr=giao",
              "nbo": "pop=nbo", "stable": "stable=opt", "custom": "", "casscf": "", "optsp": "opt freq",
              "diradical": "guess=mix stable=opt pop=naturalorbital"}[job]
        solv = ""
        if model != "none":
            solv = f"scrf=({'smd' if model == 'SMD' else 'cpcm'},solvent={GAUSS_SOLV.get(solvent, solvent)})"
        if job == "diradical":
            toks = method.split()
            if toks and not toks[0].upper().startswith(("U", "RO")):
                toks[0] = "U" + toks[0]
            method = " ".join(toks)
        route = " ".join(x for x in ("#p", method, kw, solv) if x)
        after = ""
        if scan:
            kind, atoms, start, steps, step = scan
            after = f"{kind} {' '.join(str(a + 1) for a in atoms)} S {steps} {step:.6f}"
            unit = "Å" if kind == "B" else "°"
            notes.append(f"scan from {start:.3f} {unit} in {steps} steps of {step:g} {unit} "
                         f"(to {start + steps * step:.3f} {unit})")
        if job == "irc":
            notes.append("start from the optimized transition state (calcfc computes its Hessian first)")
        if job == "tdopt":
            notes.append(f"optimizes excited state {int(o['root'])}")
        if job == "diradical":
            notes.append("broken-symmetry singlet (guess=mix, stable=opt); the job's .fchk gives the UHF natural "
                         "orbitals → Calculate ▸ Diradical character (y0)")
            if mult != 1:
                notes.append("diradical character is defined for the singlet – set multiplicity 1")
            notes.append("y0 is usually compared at one fixed level (often UHF or LC-UBLYP)")
        if job == "casscf":
            basis = _basis_of(method, "Gaussian")
            n, m_, k = int(o["cas_nel"]), int(o["cas_norb"]), int(o["cas_nroots"])
            route = " ".join(x for x in ("#p", f"UHF/{basis}", "guess=mix" if mult == 1 else "",
                                         "pop=naturalorbital", solv) if x)
            opt_cas = f"{n},{m_}" + (f",NRoot={k},StateAverage" if k > 1 else "") + ",UNO"
            after = ("--Link1--\n" + " ".join(x for x in ("#p", f"CASSCF({opt_cas})/{basis}", "guess=read",
                                                          "geom=check", solv) if x) +
                     f"\n\nCASSCF({n},{m_}) from the UHF natural orbitals of step 1\n\n{o['charge']} {mult}\n")
            notes.append(f"step 1: UHF natural orbitals{' (broken symmetry, guess=mix)' if mult == 1 else ''} – "
                         "their occupations show which orbitals belong in the active space")
            notes.append(f"step 2: CASSCF({n},{m_}) starting from them (UNO, guess=read)" +
                         (f", {k} states averaged" if k > 1 else ""))
            notes.append("wrong orbitals in the active space: add guess=(read,alter) and the swaps; "
                         "dynamic correlation (NEVPT2): use ORCA")
        if job == "optsp":
            sp = (o.get("sp_method") or SP_DEFAULT["Gaussian"]).strip()
            after = ("--Link1--\n" + " ".join(x for x in ("#p", sp, "geom=check guess=read", solv) if x) +
                     f"\n\nsingle point at the optimized geometry\n\n{o['charge']} {mult}\n")
            notes.append(f"step 1: {method} opt freq · step 2: {sp} at the optimized geometry (geom=check)")
        return route, after, notes
    # ORCA
    kw = {"sp": "", "opt": "Opt", "optfreq": "Opt Freq", "freq": "Freq", "ts": "OptTS Freq", "irc": "IRC",
          "scan": "Opt", "td": "", "tdopt": "Opt", "nmr": "NMR", "nbo": "NBO", "epr": "", "custom": "",
          "casscf": "", "optsp": "Opt Freq", "diradical": ""}[job]
    solv, blocks = "", []
    if model == "CPCM":
        solv = f"CPCM({ORCA_SOLV.get(solvent, solvent)})"
    elif model == "SMD":
        solv = f"CPCM({ORCA_SOLV.get(solvent, solvent)})"
        blocks.append(f'%cpcm\n  smd true\n  SMDsolvent "{ORCA_SOLV.get(solvent, solvent)}"\nend')
    scf = "" if any(k.lower() in ("xtb2", "xtb", "gfn2-xtb") for k in method.split()) else "TightSCF"
    line = " ".join(x for x in ("!", method, kw, solv, scf) if x)
    if job == "ts":
        blocks.append("%geom\n  Calc_Hess true\n  Recalc_Hess 5\nend")
    if job == "irc":
        blocks.append(f"%irc\n  MaxIter {int(o['irc_points'])}\n  InitHess calc_anfreq\nend")
        notes.append("start from the optimized transition state (its Hessian is computed first)")
    if job in ("td", "tdopt"):
        t = f"%tddft\n  nroots {int(o['nstates'])}\n"
        if o["triplets"]:
            t += "  triplets true\n"
        if job == "tdopt":
            t += f"  iroot {int(o['root'])}\n"
            notes.append(f"optimizes excited state {int(o['root'])}")
        blocks.append(t + "end")
    if scan:
        kind, atoms, start, steps, step = scan
        end = start + steps * step
        blocks.append(f"%geom\n  Scan\n    {kind} {' '.join(str(a) for a in atoms)} = {start:.4f}, {end:.4f}, "
                      f"{steps + 1}\n  end\nend")
        unit = "Å" if kind == "B" else "°"
        notes.append(f"scan {start:.3f} → {end:.3f} {unit}, {steps + 1} points (ORCA counts atoms from 0)")
    if job == "epr":
        present = [e for e in EPR_NUCLEI if e in set(symbols)]
        nuc = "".join(f"  Nuclei = all {e} {{ aiso, adip }}\n" for e in present)
        blocks.append("%eprnmr\n  gtensor true\n" + nuc + "end")
        if mult == 1:
            notes.append("EPR needs an open-shell molecule – set the multiplicity (2 for a radical)")
        notes.append("runs with ORCA 5 on the cluster (module chem/ORCA/5.0.4, as runorca504.sh)")
    tail = ""
    if job == "diradical":
        ref = "UHF" if method.split()[0].upper() in ("HF", "UHF") else "UKS"
        line = " ".join(x for x in ("!", ref, " ".join(t for t in method.split() if t.upper() not in ("HF", "UHF")),
                                    solv, scf) if x)
        blocks.append("%scf\n  BrokenSym 1,1\nend")
        notes.append("broken-symmetry singlet: ORCA starts from the triplet (the * xyz line gets multiplicity 3) "
                     "and flips one spin; the job's .molden gives the UHF natural orbitals → Calculate ▸ "
                     "Diradical character (y0)")
    if job == "casscf":
        basis = _basis_of(method, "ORCA")
        aux = _aux_c(basis)
        n, m_, k = int(o["cas_nel"]), int(o["cas_norb"]), int(o["cas_nroots"])
        cas = (f"%casscf\n  nel {n}\n  norb {m_}\n  mult {mult}\n  nroots {k}\nend")
        pt = " NEVPT2" if o["nevpt2"] else ""
        if o["cas_start"] == "moread":
            f = (o.get("cas_moinp") or "").strip() or "orbitals.gbw"
            line = " ".join(x for x in ("!", basis, aux, "MORead" + pt, solv) if x)
            blocks = [b for b in blocks if not b.startswith("%cpcm")] + [f'%moinp "{f}"', cas]
            notes.append(f"CASSCF({n},{m_}) from the orbitals in {f} (upload it next to the input)")
        else:
            line = " ".join(x for x in ("!", "UHF" if mult > 1 else "", "RI-MP2", basis, aux, solv, "TightSCF") if x)
            blocks.append("%mp2\n  natorbs true\n  density unrelaxed\nend")
            tail = ("$new_job\n" + " ".join(x for x in ("!", basis, aux, "MORead" + pt, solv) if x) + "\n" +
                    '%moinp "JOBNAME.mp2nat"\n' + cas + "\n\n" +
                    f"* xyz {o['charge']} {mult}\n" + _coords(symbols, xyz if xyz is not None else []) + "\n*")
            notes.append("step 1: RI-MP2 natural orbitals (written to the .mp2nat file) – occupations far from 2 and 0 mark "
                         "the active orbitals")
            notes.append(f"step 2: CASSCF({n},{m_}) from them" + (f", {k} roots" if k > 1 else "") +
                         (" + NEVPT2 (dynamic correlation)" if pt else ""))
        notes.append("check the active orbitals in the output (and with the orbital viewer) before trusting "
                     "the energies")
    if job == "optsp":
        sp = (o.get("sp_method") or SP_DEFAULT["ORCA"]).strip()
        tail = ("$new_job\n" + " ".join(x for x in ("!", sp, solv) if x) + "\n" +
                "\n".join(b for b in blocks if b.startswith("%cpcm")) + "\n\n" +
                f"* xyzfile {o['charge']} {mult} JOBNAME.xyz")
        notes.append(f"step 1: {method} Opt Freq · step 2: {sp} at the optimized geometry (the .xyz step 1 writes)")
    out = "\n".join(blocks)
    if tail:
        out = (out + "\n" if out else "") + tail
    return line, out, notes


# ----------------------------------------------------------------------------- templates
class Templates:
    """Named sets of settings, one store per program, kept in QSettings."""

    def __init__(self, st, program):
        self.st, self.key = st, "templates/" + program.split()[0].lower()

    def all(self):
        try:
            d = json.loads(self.st.value(self.key, "") or "{}")
            return d if isinstance(d, dict) else {}
        except ValueError:
            return {}

    def save(self, name, data):
        d = self.all()
        d[name] = data
        self.st.setValue(self.key, json.dumps(d))

    def delete(self, name):
        d = self.all()
        d.pop(name, None)
        self.st.setValue(self.key, json.dumps(d))
