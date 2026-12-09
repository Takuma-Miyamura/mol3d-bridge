"""Gaussian / ORCA jobs on a SLURM cluster: input fitting, job scripts (modelled on RunGJF / runorca600),
submission, status, progress and results. No GUI here – see remote_window.py."""
from __future__ import annotations

import json
import posixpath
import re
import shlex
import time

from .cluster import ACTIVE, ClusterError, NAME_RE

PROGRAMS = ("Gaussian", "ORCA", "ORCA 5")      # ORCA 5: for EPR (runorca504.sh)
DEFAULTS = {
    "Gaussian": {"cores": "32", "memory": "150gb", "time": "1-00:00:00", "partition": "", "account": "",
                 "modules": "chem/Gaussian\nchem/NBO/6.0", "workdir": "~/calcs",
                 "scratch": "/scratch/${USER}/${SLURM_JOB_ID}",
                 "command": "g16"},
    "ORCA": {"cores": "32", "memory": "300gb", "time": "10-00:00:00", "partition": "", "account": "",
             "modules": "chem/Gaussian\nchem/ORCA/6.0.1-gompi-2023b-avx2", "workdir": "~/calcs",
             "scratch": "/scratch/${USER}/${SLURM_JOB_ID}", "command": ""},
}
DEFAULTS["ORCA 5"] = {"cores": "40", "memory": "300gb", "time": "10-00:00:00", "partition": "", "account": "",
                      "modules": "chem/Gaussian\nchem/ORCA/5.0.4-gompi-2022a", "workdir": "~/calcs",
                      "scratch": "/scratch/${USER}/${SLURM_JOB_ID}", "command": "${EBROOTORCA}/bin/orca"}
EXT = {"Gaussian": ".gjf", "ORCA": ".inp", "ORCA 5": ".inp"}
OUT = {"Gaussian": ".log", "ORCA": ".out", "ORCA 5": ".out"}


def is_orca(program):
    return str(program).startswith("ORCA")
JOBS_FILE = ".mol3d/jobs.json"


def program_of(filename, text=""):
    ext = posixpath.splitext(filename.lower())[1]
    if ext in (".gjf", ".com", ".gau"):
        return "Gaussian"
    if ext == ".inp":
        return "ORCA 5" if re.search(r"(?i)^\s*%eprnmr", text, re.M) else "ORCA"
    if re.search(r"^\s*!", text, re.M) and re.search(r"^\s*\*\s*(xyz|int|gzmt|xyzfile)", text, re.M | re.I):
        return "ORCA"
    if re.search(r"^\s*#", text, re.M):
        return "Gaussian"
    return ""


def mem_mb(mem):
    m = re.match(r"^\s*([0-9.]+)\s*([KkMmGgTt]?)[Bb]?\s*$", str(mem))
    if not m:
        raise ClusterError(f"Memory '{mem}' not understood – write e.g. 150gb or 8000mb.")
    return float(m.group(1)) * {"k": 1 / 1024, "m": 1, "g": 1024, "t": 1024 ** 2, "": 1}[m.group(2).lower()]


def validate(s, program):
    if not str(s.get("cores", "")).isdigit() or int(s["cores"]) < 1:
        return "Cores must be a whole number."
    try:
        mem_mb(s["memory"])
    except ClusterError as ex:
        return str(ex)
    if not re.match(r"^(\d+-)?\d{1,2}(:\d{2}){0,2}$", s.get("time", "").strip()):
        return "Time must look like 1-00:00:00 (days-hours:minutes:seconds)."
    for k in ("partition", "account"):
        if s.get(k) and not re.match(r"^[\w.,-]+$", s[k]):
            return f"Odd characters in {k}."
    for m in s.get("modules", "").split():
        if not re.match(r"^[\w./+-]+$", m):
            return f"Odd module name '{m}'."
    return ""


# ----------------------------------------------------------------------------- input fitting
def fit_input(text, program, name, cores, memory):
    """Make the input agree with the SLURM request. Returns (text, [notes])."""
    notes = []
    cores = int(cores)
    text = text.replace("JOBNAME", name)        # multi-step inputs refer to their own files by this name
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    if program == "Gaussian":
        gb = mem_mb(memory) * 0.9 / 1024
        gmem = f"{int(gb)}GB" if gb >= 2 else f"{max(256, int(gb * 1024))}MB"
        link0, body, i = [], [], 0
        while i < len(lines) and (lines[i].strip().startswith("%") or not lines[i].strip()):
            if lines[i].strip():
                link0.append(lines[i].strip())
            i += 1
        body = lines[i:]
        if not body or not body[0].lstrip().startswith("#"):
            raise ClusterError("This does not look like a Gaussian input (no # route line).")
        keep, had_chk = [], False
        for l in link0:
            k = l[1:].split("=")[0].strip().lower()
            if k in ("nprocshared", "nproc", "cpu", "mem"):
                continue
            if k == "chk":
                had_chk = True
                if l.split("=", 1)[-1].strip() != f"{name}.chk":
                    notes.append(f"%chk set to {name}.chk (so the job can make {name}.fchk for orbitals)")
                continue
            keep.append(l)
        if not had_chk:
            notes.append(f"%chk={name}.chk added (the job makes {name}.fchk for orbitals)")
        keep = [f"%chk={name}.chk", f"%NProcShared={cores}", f"%Mem={gmem}"] + keep
        notes.append(f"%NProcShared={cores}, %Mem={gmem} (90 % of {memory})")
        out = "\n".join(keep + body).rstrip("\n") + "\n\n"
        if re.search(r"(?im)^\s*--link1--", out):            # later steps: the same cores / memory / chk
            out = re.sub(r"(?im)^\s*%(nprocshared|nproc)\s*=.*$", f"%NProcShared={cores}", out)
            out = re.sub(r"(?im)^\s*%mem\s*=.*$", f"%Mem={gmem}", out)
            out = re.sub(r"(?im)^\s*%chk\s*=.*$", f"%chk={name}.chk", out)
            notes.append("every --Link1-- step uses the same cores, memory and checkpoint")
        return out, notes
    # ORCA
    per = int(mem_mb(memory) * 0.75 / cores)
    out, pal_done, mc_done, in_pal = [], False, False, False
    for l in lines:
        s = l.strip().lower()
        if s.startswith("!"):
            l2 = re.sub(r"(?i)\bPAL\d+\b", "", l)
            if l2 != l:
                notes.append("PALn keyword removed (the core count comes from %pal)")
                l = re.sub(r"\s+", " ", l2).rstrip()
        if in_pal:
            if re.search(r"\bend\b", s):
                in_pal = False
            continue
        if s.startswith("%pal"):
            pal_done = True
            out.append(f"%pal nprocs {cores} end")
            if not re.search(r"\bend\b", s):
                in_pal = True
            continue
        if s.startswith("%maxcore"):
            mc_done = True
            out.append(f"%maxcore {per}")
            continue
        out.append(l)
    first = next((k for k, l in enumerate(out) if l.strip().startswith("!")), -1)
    ins = []
    if not pal_done:
        ins.append(f"%pal nprocs {cores} end")
    if not mc_done:
        ins.append(f"%maxcore {per}")
    if ins:
        k = first + 1
        while k < len(out) and out[k].strip().startswith("!"):
            k += 1
        out[k:k] = ins
    notes.append(f"%pal nprocs {cores}, %maxcore {per} MB (75 % of {memory} per core)")
    if any(l.strip().lower() == "$new_job" for l in out):     # later steps read this job's own files
        txt = "\n".join(out)
        txt2 = re.sub(r'(?im)^(\s*%moinp\s+")[^"/]+\.(mp2nat|gbw|uno|qro|nat)(")',
                      lambda m: f"{m.group(1)}{name}.{m.group(2)}{m.group(3)}", txt)
        txt2 = re.sub(r"(?im)^(\s*\*\s*xyzfile\s+-?\d+\s+\d+\s+)\S+\.xyz\s*$",
                      lambda m: f"{m.group(1)}{name}.xyz", txt2)
        if txt2 != txt:
            notes.append(f"later steps read {name}.* (the files this job writes)")
        out = txt2.split("\n")
    if not any(re.match(r"^\s*\*\s*(xyz|int|gzmt|xyzfile|pdbfile)", l, re.I) for l in out):
        raise ClusterError("This does not look like an ORCA input (no * xyz … block).")
    return "\n".join(out).rstrip("\n") + "\n", notes


def needed_files(text, program):
    """Other files an input refers to (ORCA * xyzfile, %moinp, Gaussian @include): must be uploaded too."""
    out = []
    if is_orca(program):
        out += re.findall(r"^\s*\*\s*(?:xyzfile|gzmtfile|pdbfile)\s+-?\d+\s+\d+\s+(\S+)", text, re.M | re.I)
        out += re.findall(r'%moinp\s+"([^"]+)"', text, re.I)
        out += re.findall(r'(?i)\bxyzfile\s+"([^"]+)"', text)
        out += re.findall(r'(?i)\bGUEST\s+"([^"]+)"', text)           # %DOCKER
    else:
        out += re.findall(r"^@(\S+)", text, re.M)
    return [posixpath.basename(f.strip('"')) for f in out]


# ----------------------------------------------------------------------------- job scripts
def _header(name, s, program):
    L = ["#!/bin/bash", f"#SBATCH --job-name={name}", "#SBATCH --nodes=1",
         f"#SBATCH --ntasks-per-node={int(s['cores'])}", "#SBATCH --cpus-per-task=1",
         f"#SBATCH --time={s['time']}", f"#SBATCH --mem={s['memory']}",
         f"#SBATCH --output={name}.slurm-%j.txt"]
    if s.get("partition"):
        L.append(f"#SBATCH --partition={s['partition']}")
    if s.get("account"):
        L.append(f"#SBATCH --account={s['account']}")
    if is_orca(program):
        L.append("#SBATCH --signal=B:USR1@900")
    L += ["", f"# {program} job written by Mol3D Bridge (modelled on {'rungjf.sh' if program == 'Gaussian' else 'runorca504.sh' if program == 'ORCA 5' else 'runorca600.sh'})",
          "type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh 2>/dev/null", "module purge"]
    L += [f"module load {m}" for m in s.get("modules", "").split()]
    L += ["unset OMP_NUM_THREADS OMP_THREAD_LIMIT OMP_DYNAMIC MKL_NUM_THREADS MKL_DYNAMIC",
          'cd "$SLURM_SUBMIT_DIR" || exit 1', f'echo "mol3d: {program} job {name} on $(hostname), $(date)"']
    return L


def job_script(name, s, program):
    q = shlex.quote
    L = _header(name, s, program)
    scr = s.get("scratch") or "/scratch/${USER}/${SLURM_JOB_ID}"
    # results: NAME/ next to the input keeps only what you look at; everything else stays in the scratch folder
    L += [f'SCR="{scr}"',
          f'mkdir -p "$SCR" 2>/dev/null || {{ SCR="$SLURM_SUBMIT_DIR/{name}.scratch"; mkdir -p "$SCR" || exit 1; }}']
    slurm = f"{q(name)}.slurm-$SLURM_JOB_ID.txt"
    if program == "Gaussian":
        cmd = s.get("command") or "g16"
        L += ['export GAUSS_SCRDIR="$SCR"',
              f"{cmd} < {q(name + '.gjf')} > {q(name + '.log')}",
              "rc=$?",
              f"[ -f {q(name + '.chk')} ] && formchk {q(name + '.chk')} {q(name + '.fchk')} >/dev/null",
              f"mkdir -p {q(name)}",
              f"mv -f {q(name + '.gjf')} {q(name + '.com')} {q(name + '.log')} {q(name + '.fchk')} {slurm} "
              f"{q(name)}/ 2>/dev/null",
              f"mv -f {q(name + '.chk')} {q(name + '.sh')} \"$SCR\"/ 2>/dev/null",
              'echo "mol3d: .chk and the job script are kept in $SCR"',
              'echo "mol3d: finished with exit code $rc, $(date)"',
              "exit $rc"]
        return "\n".join(L) + "\n"
    orca = s.get("command") or ""
    keep = (f"{q(name)}*.molden.input {q(name)}*.json {q(name)}*.docker*.xyz")
    L += ['ORCA_EXE="' + (orca or '${ORCADIR:+$ORCADIR/bin/orca}') + '"',
          '[ -x "$ORCA_EXE" ] || ORCA_EXE="${EBROOTORCA:+$EBROOTORCA/bin/orca}"',
          '[ -x "$ORCA_EXE" ] || ORCA_EXE="$(command -v orca)"',
          '[ -x "$ORCA_EXE" ] || { echo "mol3d: orca not found – check the modules"; exit 2; }',
          'WORKDIR="$SCR"',
          f"cp -f {q(name + '.inp')} \"$WORKDIR\"/",
          f'for f in $(cat {q(name + ".needs")} 2>/dev/null); do cp -f "$f" "$WORKDIR"/; done',
          "finish() {",
          '  cd "$WORKDIR" || return',
          f"  [ -f {q(name + '.gbw')} ] && orca_2mkl {q(name)} -molden >/dev/null 2>&1",
          f"  [ -f {q(name + '.gbw')} ] && command -v orca_2json >/dev/null && orca_2json {q(name + '.gbw')} >/dev/null 2>&1",
          f'  mkdir -p "$SLURM_SUBMIT_DIR"/{q(name)}',
          f'  cp -f {keep} "$SLURM_SUBMIT_DIR"/{q(name)}/ 2>/dev/null',
          '  cd "$SLURM_SUBMIT_DIR"',
          f"  mv -f {q(name + '.inp')} {q(name + '.out')} {slurm} {q(name)}/ 2>/dev/null",
          f'  for f in $(cat {q(name + ".needs")} 2>/dev/null); do mv -f "$f" {q(name)}/ 2>/dev/null; done',
          f"  mv -f {q(name + '.sh')} {q(name + '.needs')} \"$WORKDIR\"/ 2>/dev/null",
          '  echo "mol3d: results in $SLURM_SUBMIT_DIR/' + name + '; all other files (.gbw, .hess, .cis, …) kept in $WORKDIR"',
          "}",
          "trap 'echo \"mol3d: time limit near – copying results back\"; finish; exit 124' USR1 TERM",
          'cd "$WORKDIR"',
          f"\"$ORCA_EXE\" {q(name + '.inp')} > \"$SLURM_SUBMIT_DIR\"/{q(name + '.out')} &",
          "wait $!",
          "rc=$?",
          "finish",
          'echo "mol3d: finished with exit code $rc, $(date)"',
          "exit $rc"]
    return "\n".join(L) + "\n"


# ----------------------------------------------------------------------------- the jobs on one cluster
class Calcs:
    def __init__(self, backend):
        self.b = backend
        self.state = {}
        self._home = None

    @property
    def home(self):
        if self._home is None:
            self._home = self.b.home()
        return self._home

    def expand(self, path):
        path = path.strip() or "~/calcs"
        if path == "~" or path.startswith("~/"):
            path = posixpath.join(self.home, path[2:])
        elif not path.startswith("/"):
            path = posixpath.join(self.home, path)
        return posixpath.normpath(path)

    # jobs list kept on the cluster, so every PC sees the same list
    def jobs(self):
        try:
            return json.loads(self.b.read_bytes(posixpath.join(self.home, JOBS_FILE)).decode())
        except Exception:  # noqa: BLE001
            return []

    def _save(self, jobs):
        self.b.mkdir(posixpath.join(self.home, ".mol3d"))
        self.b.write_bytes(posixpath.join(self.home, JOBS_FILE), json.dumps(jobs[:500], indent=1).encode())

    def forget(self, job):
        self._save([j for j in self.jobs() if j["id"] != job["id"]])

    def exists(self, workdir, name, program):
        d = self.expand(workdir)
        return any(self.b.exists(posixpath.join(d, p)) for p in
                   (name + EXT[program], posixpath.join(name, name + OUT[program]), name))

    def submit(self, name, program, text, s, workdir, extra_files=(), overwrite=False, progress=None):
        """Upload the input (+ referenced files) and a job script, then sbatch. Returns (jobid, notes)."""
        if program not in PROGRAMS:
            raise ClusterError("Choose Gaussian or ORCA.")
        if not NAME_RE.match(name):
            raise ClusterError("Use a job name without spaces or special characters (letters, digits, . _ + -).")
        err = validate(s, program)
        if err:
            raise ClusterError(err)
        text, notes = fit_input(text, program, name, s["cores"], s["memory"])
        d = self.expand(workdir)
        if not overwrite and self.exists(workdir, name, program):
            raise ClusterError(f"'{name}' already exists in {d}. Choose another name or allow overwriting.")
        self.b.mkdir(d)
        progress and progress(f"Uploading {name}{EXT[program]}")
        self.b.write_bytes(posixpath.join(d, name + EXT[program]), text.encode())
        needs = []
        for local_name, data in extra_files:
            progress and progress(f"Uploading {local_name}")
            self.b.write_bytes(posixpath.join(d, local_name), data)
            needs.append(local_name)
        if is_orca(program):
            self.b.write_bytes(posixpath.join(d, name + ".needs"), "\n".join(needs).encode())
        script = posixpath.join(d, name + ".sh")
        self.b.write_bytes(script, job_script(name, s, program).encode())
        q = shlex.quote
        rc, out, errt = self.b.run(f"cd {q(d)} && date +%s && sbatch --parsable {q(name + '.sh')}")
        ls = out.strip().splitlines()
        if rc != 0 or len(ls) < 2:
            msg = (errt or out).strip().splitlines()
            raise ClusterError("sbatch failed: " + (msg[-1] if msg else f"exit code {rc}"))
        jobid = ls[-1].split(";")[0].strip()
        job = {"id": jobid, "name": name, "program": program, "dir": d, "submitted": float(ls[0]),
               "cores": str(s["cores"]), "memory": s["memory"], "time": s["time"],
               "partition": s.get("partition", ""), "route": _route(text, program), "by": "Mol3D Bridge"}
        jobs = [j for j in self.jobs() if j["id"] != jobid]
        jobs.insert(0, job)
        self._save(jobs)
        self.state[jobid] = {"state": "PENDING", "elapsed": "0:00", "node": "", "reason": ""}
        return jobid, notes

    def refresh(self, jobs):
        ids = [j["id"] for j in jobs[:100]]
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
        for j in jobs[:100]:
            st = self.state.get(j["id"])
            if j["id"] not in active and (st is None or st["state"] in ACTIVE) and now - j.get("submitted", 0) > 60:
                self.state[j["id"]] = dict(st or {"elapsed": "", "node": "", "reason": ""}, state="ENDED")

    def job_state(self, job):
        return self.state.get(job["id"], {"state": "?", "elapsed": "", "node": "", "reason": ""})

    def output_path(self, job):
        """Where the main output is now (moved into NAME/ at the end of the job)."""
        d, n, ext = job["dir"], job["name"], OUT[job["program"]]
        for p in (posixpath.join(d, n, n + ext), posixpath.join(d, n + ext)):
            if self.b.exists(p):
                return p
        return posixpath.join(d, n + ext)

    def progress(self, job):
        n, d = job["name"], job["dir"]
        ext = OUT[job["program"]]
        f = "\"$f\""
        head = (f"f={shlex.quote(posixpath.join(d, n, n + ext))}; [ -f \"$f\" ] || f={shlex.quote(posixpath.join(d, n + ext))}; "
                "[ -f \"$f\" ] || { echo NOFILE=1; exit 0; }; ")
        if job["program"] == "Gaussian":
            cmd = head + (
                f"echo S=$(grep -c 'SCF Done' {f}); echo F=$(grep 'Maximum Force' {f} | tail -1); "
                f"echo C=$(grep -c -e 'Optimization completed' -e 'Stationary point found' {f}); "
                f"echo N=$(grep -c 'Normal termination' {f}); echo X=$(grep -c 'Error termination' {f}); "
                f"echo L=$(grep -c '^ Leave Link' {f} 2>/dev/null); "
                f"echo I=$(grep 'Frequencies --' {f} | head -3 | tr -s ' ' | cut -d' ' -f4-6 | tr '\\n' ' '); "
                f"echo E=$(grep 'SCF Done' {f} | tail -1 | awk '{{print $5}}'); "
                f"echo T=$(grep -c 'Excited State ' {f}); echo M=$(grep -c '^ Initial command' {f}); "
                f"echo R=$(grep -m1 -A3 '^ #' {f} | head -1 | cut -c1-120); "
                f"echo Z=$(grep -B2 'Error termination' {f} | head -1 | cut -c1-200)")
        else:
            cmd = head + (
                f"echo S=$(grep -c 'FINAL SINGLE POINT ENERGY' {f}); "
                f"echo G=$(grep 'GEOMETRY OPTIMIZATION CYCLE' {f} | tail -1 | tr -dc '0-9'); "
                f"echo C=$(grep -c 'HURRAY' {f}); echo N=$(grep -c 'ORCA TERMINATED NORMALLY' {f}); "
                f"echo X=$(grep -c -i -e 'ORCA finished by error' -e 'aborting the run' -e 'ORCA TERMINATED ABNORMALLY' {f}); "
                f"echo I=$(grep -c 'imaginary mode' {f}); "
                f"echo E=$(grep 'FINAL SINGLE POINT ENERGY' {f} | tail -1 | awk '{{print $5}}'); "
                f"echo T=$(grep -c '^STATE ' {f}); "
                f"echo Z=$(grep -i -m1 -B1 -e 'error' -e 'aborting' {f} | grep -v '^--' | tail -1 | cut -c1-200)")
        rc, out, _ = self.b.run(cmd)
        v = dict(l.split("=", 1) for l in out.splitlines() if "=" in l)
        if v.get("NOFILE"):
            return {"stage": "waiting for output", "finished": False, "error": False, "energy": ""}
        num = lambda k: int((v.get(k) or "0").strip() or 0) if (v.get(k) or "0").strip().isdigit() else 0  # noqa: E731
        info = {"energy": v.get("E", "").strip(), "error": num("X") > 0, "finished": False, "imag": 0,
                "steps": num("S"), "converged": num("C") > 0, "message": v.get("Z", "").strip()}
        if job["program"] == "Gaussian":
            try:
                info["imag"] = sum(1 for x in v.get("I", "").split() if float(x) < 0)
            except ValueError:
                pass
            nterm, nlinks = num("N"), max(1, num("M"))
            info["finished"] = nterm >= nlinks and nterm > 0
            m = re.findall(r"(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(YES|NO)", v.get("F", ""))
            force = f" · max force {m[0][0]} ({'✓' if m[0][2] == 'YES' else 'limit ' + m[0][1]})" if m else ""
            if info["error"]:
                info["stage"] = "Gaussian error termination"
            elif info["finished"]:
                info["stage"] = "normal termination" + (
                    f" · {info['imag']} imaginary frequenc{'y' if info['imag'] == 1 else 'ies'}" if info["imag"] else "")
            elif info["converged"]:
                info["stage"] = "optimization converged – next step running"
            elif m:
                info["stage"] = f"optimization step {info['steps']}{force}"
            elif num("T"):
                info["stage"] = f"excited states ({num('T')})"
            elif info["steps"]:
                info["stage"] = f"SCF done ({info['steps']})"
            else:
                info["stage"] = "running"
        else:
            info["imag"] = num("I")
            info["finished"] = num("N") > 0
            cyc = num("G")
            if info["error"]:
                info["stage"] = "ORCA error"
            elif info["finished"]:
                info["stage"] = "normal termination" + (f" · {info['imag']} imaginary mode(s)" if info["imag"] else "")
            elif info["converged"]:
                info["stage"] = "optimization converged – next step running"
            elif cyc:
                info["stage"] = f"optimization cycle {cyc}"
            elif info["steps"]:
                info["stage"] = f"single point done ({info['steps']})"
            else:
                info["stage"] = "running"
        return info

    def tail(self, job, nbytes=200000):
        p = self.output_path(job)
        try:
            return p, self.b.read_bytes(p, tail=nbytes).decode("utf-8", "replace")
        except IOError:
            slurm = self.b.run(f"ls -t {shlex.quote(job['dir'])}/{shlex.quote(job['name'])}.slurm-{job['id']}.txt "
                               f"{shlex.quote(job['dir'])}/{shlex.quote(job['name'])}/{shlex.quote(job['name'])}.slurm-{job['id']}.txt 2>/dev/null | head -1")[1].strip()
            if slurm:
                return slurm, self.b.read_bytes(slurm, tail=nbytes).decode("utf-8", "replace")
            return p, ""

    def result_files(self, job):
        """Files worth downloading to look at the result: (remote path, size)."""
        n, d = job["name"], job["dir"]
        wanted = [n + OUT[job["program"]], n + ".fchk", n + ".molden.input", n + ".molden", n + ".xyz",
                  n + "_trj.xyz", n + ".hess", n + ".slurm-" + job["id"] + ".txt"]
        out = []
        for base in (posixpath.join(d, n), d):
            try:
                names = {f: size for f, isdir, _, size in self.b.listdir(base) if not isdir}
            except IOError:
                continue
            for w in wanted:
                if w in names and not any(posixpath.basename(p) == w for p, _ in out):
                    out.append((posixpath.join(base, w), names[w]))
        return out

    def cancel(self, job):
        rc, out, err = self.b.run(f"scancel {shlex.quote(job['id'])}")
        if rc:
            raise ClusterError((err or out).strip() or f"scancel failed ({rc})")


def _route(text, program):
    if program == "Gaussian":
        m = re.search(r"^\s*(#.*)$", text, re.M)
        return m.group(1).strip()[:160] if m else ""
    return " ".join(l.strip() for l in text.splitlines() if l.strip().startswith("!"))[:160]
