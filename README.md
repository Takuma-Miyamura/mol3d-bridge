# Mol3D Bridge

A Chem3D-style 3D companion for **ChemDraw** and **ReShiki** — desktop app (Windows, macOS,
Linux), Python library and command-line tool.

Paste a drawing → 3D model → adjust it by hand → minimize it (MMFF94, MMFF94s, UFF,
GFN2-xTB, GFN-FF) and watch it fall into the minimum → copy it back as a 2D drawing or as a
rotatable 3D structure, or write ORCA / Gaussian input files.

© 2026 Takuma Miyamura — MIT license (see `LICENSE`). Third-party components and their
licenses: `THIRD_PARTY_NOTICES.md` and `licenses/`.

## Quick installation (Windows)

1. **Download** the project as a zip file (on GitHub: green **Code** button ▸ **Download ZIP**).
2. **Extract** it: right-click the zip ▸ **Extract All…** (a GitHub download unpacks to
   `mol3d-bridge-main` – use that folder wherever `mol3d-bridge` is written below).
3. Make sure **Python 3.9 or newer** is installed (python.org – 3.12 recommended; tick
   *Add python.exe to PATH* in the installer). Check in a terminal with `py --version`.
4. Double-click **`mol3d-bridge\packaging\windows\build_windows.bat`** and wait until it says
   *Done* (5–10 minutes the first time; it downloads RDKit, Qt and xtb by itself).
5. Make a desktop shortcut: open `mol3d-bridge\dist\Mol3D Bridge\`, right-click
   **`Mol3D Bridge.exe`** ▸ *Show more options* ▸ *Send to* ▸ **Desktop (create shortcut)**.
6. Start Mol3D Bridge by double-clicking the shortcut (or `Mol3D Bridge.exe` itself).

Keep the whole `dist\Mol3D Bridge` folder together – the program needs the files next to the
`.exe`. Optional: `packaging\windows\make_installer.bat` turns it into a normal setup program
(Start-menu entry, uninstaller). For the TS search, pysisyphus is installed from inside the program
(*TS search… ▸ pysisyphus program… ▸ Install pysisyphus automatically*).

### If the build stops or xtb is missing

* **`CERTIFICATE_VERIFY_FAILED` / "secure connection could not be verified"** – a virus scanner or
  the network (university, company, hotel) re-signs HTTPS traffic. Since 1.3.5 Mol3D Bridge checks
  certificates with Windows itself, like pip does, which fixes this on most PCs. If it still happens,
  the build no longer stops: it finishes **without xtb** and tells you what to do. To include xtb,
  download `xtb-6.7.1pre-windows-x86_64.zip` in your web browser from
  https://github.com/grimme-lab/xtb/releases/tag/v6.7.1 , leave it (not unpacked) in your
  **Downloads** folder and run `build_windows.bat` again – the file is used automatically and its
  checksum is verified. In an already built program: *Calculate ▸ xtb settings… ▸ Use downloaded file…*.
* **"Python 3.9 or newer is needed"** – install Python 3.12 from python.org and run the file again.
* If something else fails, copy the last 30 lines of the build window when asking for help.

## Install

| System | File | How |
|---|---|---|
| Windows 10/11 (64-bit) | `Mol3DBridge-1.4.0-Windows-x64-Setup.exe` | double-click, *Next*… Start-menu entry, optional desktop icon and "Open with" for .cdx/.cdxml/.mol/.sdf/.xyz/.pdb. No admin rights needed. Uninstall in *Settings ▸ Apps*. |
| macOS 11+ | `Mol3DBridge-1.4.0-macOS-arm64.dmg` (Apple Silicon) / `-x86_64.dmg` (Intel) | open, drag **Mol3D Bridge** to *Applications*. First start: right-click ▸ *Open* (the app is not notarised). |
| Linux x86-64 | `Mol3DBridge-1.4.0-Linux-x86_64.tar.gz` | unpack, run `./install.sh` (menu entry + `mol3d-bridge` command), `./uninstall.sh` removes it. |

Everything is included: Python, RDKit, Qt – nothing else to install. The Windows and Linux
packages also include **xtb 6.7.1**, so GFN2-xTB works immediately. On macOS install xtb once
with `conda install -c conda-forge xtb` and pick it in *Calculate ▸ xtb settings…*.

Windows may show a SmartScreen notice for a new, unsigned program: *More info ▸ Run anyway*.

## Transition-state search (pysisyphus)

**Calculate ▸ Transition-state search…** (Ctrl+T, toolbar *TS search…*) opens a separate window:

* **Reactant | Product side by side** – each with *Paste* (ChemDraw / ReShiki), *From main window*,
  *Open…*, a SMILES box, *Pre-optimize* (method in the toolbar: MMFF94 … GFN2-xTB) and *Edit atoms*.
* **Atom numbers** (Ctrl+L) shows the numbering on every view. Below the structures the window
  says which bonds break and form with the current numbering.
* **Auto-number product** renumbers the product so each atom matches the reactant: common
  substructure + optimal assignment, choosing the numbering with the fewest broken/formed bonds,
  then the least atomic motion (bond-forming atoms close in the reactant). Tested on Diels–Alder,
  Claisen, Cope, SN2, keto–enol, ring opening and HCN→HNC with scrambled input numbering.
  **Other numbering** cycles through other, equally simple numberings (e.g. Claisen [3,3] vs [1,3]).
* **Manual relabelling:** *Relabel by click* (click an atom, type its new number – the two atoms
  swap numbers) or select two atoms and *Swap 2 selected*. *Align product onto reactant*
  superposes the two.
* **Calculation tab:** every setting of your example input (dlc, growing string with 18 nodes and
  climbing image, string optimizer, RS-I-RFO TS optimization with Hessian, Euler-PC IRC,
  preopt/endopt, xtb with pal/etemp/charge/multiplicity, ALPB solvent) as a form, with the
  generated `ts.yaml` shown live – or edited by hand.
* **Monitor tab:** the pysisyphus output live, the current stage (pre-optimization → string →
  TS optimization → IRC → end optimizations), and the newest reaction path animated next to its
  energy profile.
* **Results tab:** the **transition state** (forming/breaking bonds dashed, *Play IRC* animation,
  imaginary frequency) and the **two minima** from the IRC, each labelled reactant- or product-side,
  with barriers in kJ/mol. Every result can be copied to ChemDraw/ReShiki (2D or 3D), saved,
  turned into an ORCA/Gaussian input or opened in the main window. *Load a previous run folder…*
  reopens saved runs.
* **Results folder (automatic):** every run – finished, stopped or failed – is saved in its own
  folder, by default `Documents\Mol3D Bridge\TS results\2026-10-20_14-15_<run name or formula>\`:
  `summary.txt` (energies, relative energies and barriers in kJ/mol and kcal/mol, imaginary
  frequency, bonds formed/broken, the input), `TS.xyz`, `minimum_reactant-side.xyz`,
  `minimum_product-side.xyz`, `results.sdf` (all three with energies), `IRC_path.xyz` (the whole
  path as a movie), the input structures, `ts.yaml`, `pysis.log` and – optionally – every file
  pysisyphus wrote (`pysisyphus\`). Choose the folder, a run name, and whether to keep all files in
  the *Results* box of the Calculation tab; *TS results folder* in the toolbar opens it.

**Setup once:** *pysisyphus program… ▸ Install pysisyphus automatically* – sets up a private
Python 3.12 (checksum-verified download) with pysisyphus 1.0.0 inside Mol3D Bridge's data folder;
no administrator rights, nothing else on the PC changes (≈300 MB download, ≈1.5 GB on disk, a
few minutes). An existing `pip install pysisyphus` is detected automatically instead (PATH, the
Windows Python install manager, python.org and conda installations), or choose `pysis` with
*Browse…*. xtb is taken from *Calculate ▸ xtb settings*.
pysisyphus is free software under the GNU GPL v3 (not included in Mol3D Bridge; installed
separately and run as its own program – see `THIRD_PARTY_NOTICES.md`). Please cite it:
J. Steinmetzer, S. Kupfer, S. Gräfe, "pysisyphus: Exploring potential energy surfaces in ground and
excited states", *Int. J. Quantum Chem.* **2021**, 121, e26390. doi:10.1002/qua.26390

From Python: `from mol3d_bridge import ts` – `ts.map_atoms(reactant, product)`,
`ts.yaml_input(ts.TSSettings(...))`, `ts.write_inputs(...)`, `ts.run_pysis(...)`,
`ts.collect_results(...)`.

## Use it from Python (3.9 or newer)

```bash
pip install "git+https://github.com/Takuma-Miyamura/mol3d-bridge"          # API + m3b command
pip install "mol3d-bridge[gui] @ git+https://github.com/Takuma-Miyamura/mol3d-bridge"   # + desktop window
```

```python
from mol3d_bridge import Molecule3D

m = Molecule3D.from_smiles("CC(=O)N[C@@H](Cc1ccccc1)C(=O)OC")   # or from_file("x.cdx"), from_molblock(...)
m.minimize("MMFF94")              # "MMFF94s", "UFF", "GFN2-xTB", "GFN-FF" (xtb_path=... if xtb is not on PATH)
print(m.energy, m.stereo_ok())    # kcal/mol, stereochemistry unchanged?

conformers = m.conformer_search(n=30)        # unique conformers, lowest energy first
best = conformers[0]
best.set_internal([3, 4, 5, 6], 180.0)       # distance / angle / dihedral (0-based atoms)
best.minimize("MMFF94", fixed=[3, 4, 5, 6])  # hold atoms fixed
best.save("best.xyz")                        # .xyz .mol .sdf .pdb
best.save("best.inp", keywords="! r2SCAN-3c Opt Freq")              # ORCA
best.save("best.gjf", route="#p opt freq m062x/6-311+g(d,p)")       # Gaussian
frames = Molecule3D.from_smiles("CCO").trajectory()   # every minimization step (N x 3 arrays)
```

`m.mol` is the RDKit molecule (with hydrogens and the 3D conformer) for anything else.

### Command line: `m3b`

```bash
m3b "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O" -o menthol.xyz                # build + MMFF94, write XYZ
m3b drawing.cdx --method GFN2-xTB --orca job.inp --keywords "! r2SCAN-3c Opt Freq"
m3b input.mol --conformers 30 -o conformers.sdf                     # all conformers with energies
m3b "c1ccccc1O" --gaussian phenol.gjf --route "#p opt freq m062x/6-311+g(d,p)" --nprocs 8
m3b --help
```

### Python versions

| Python | Works | Notes |
|---|---|---|
| 3.9 | yes | RDKit 2025.09: reads ChemDraw files; copies to ChemDraw use MDL molfiles |
| 3.10 – 3.14 | yes | newest RDKit: also writes native ChemDraw (CDX) data — recommended |

## Building the installers

**Easiest – on GitHub (free, all platforms at once):** put this folder in a GitHub repository.
The included workflow (`.github/workflows/build.yml`) builds the Windows installer, both macOS
DMGs and the Linux package on every push (download them under *Actions ▸ latest run ▸
Artifacts*). Push a tag such as `v1.0.2` and they are published as a GitHub Release.

**On your own computer** (builds the installer for that system):

* Windows: install Python 3.9 or newer — 3.12 recommended (python.org, tick *Add to PATH*) — and Inno Setup 6
  (jrsoftware.org), then double-click `packaging\windows\build_windows.bat`.
* macOS: `packaging/macos/build_mac.sh`
* Linux: `packaging/linux/build_linux.sh`

Each build runs a self-test of the finished program (`"Mol3D Bridge" --selftest`) before
packaging. Output goes to `dist/`.

**For development:** `pip install -e ".[gui]"` then `mol3d-bridge` (or `python -m mol3d_bridge`).

## What's new in 1.19.2

- **Job names from the Title** – Submit to cluster, Save… and Several structures… (conformers) name the job and
  its files after the Title field of the Gaussian / ORCA input window (spaces become “_”), no longer the
  formula. Names with dots are kept whole in the Jobs tab.

## What's new in 1.19.1

- **Templates keep everything but the structure** – charge, multiplicity, scan atoms and the exact keyword /
  route line are saved with the template and restored as they were (only the coordinates and the title,
  which names the files, come from the structure).
- **Your keyword edits stay** – a keyword you delete from the ORCA “!” line or the Gaussian route (e.g.
  TightSCF) stays deleted, and one you add stays added, when charge, multiplicity, method, calculation type or
  anything else changes; also for “Several structures…”. ↺ next to the line goes back to the plain built line.

## What's new in 1.19.0

- **Several scan points into the structure list at once** – in the Calculation panel's step list select
  steps with Ctrl / Shift + click, then “→ Structure list”; names carry the scan value
  (e.g. “xtb – scan 7 (-0.0°)”).
- **Structure list ▸ Calculate ▾** – single point of the rows without energy, of the selected rows or of all
  rows, or optimization, with the method in the main toolbar (force field, GFN2-xTB or GFN-FF).
- **Animate…** (structure list: selected rows or all, in list order; Calculation panel: selected steps or the
  whole scan) – smooth spline or linear in-between frames, speed in seconds per step, pause at each structure,
  back and forth / loop / once. Atom numbers are matched to the first structure when the numbering differs
  (connectivity, least motion); alignment on all heavy atoms or with 3 chosen atoms fixed on the axes
  (1st at the origin, 2nd on +x, 3rd in the xy plane). Bonds that form or break are dashed. Export as
  .xyz trajectory (structures or every frame) or animated GIF.

## What's new in 1.18.1

- **Energies come along** – “Open in main window” from the TS search results (TS, minima) brings the energy,
  method, charge and multiplicity; opening an .xyz file reads the energy from its comment line (xtb,
  pysisyphus `ts_opt.xyz`, …); the step shown in the Calculation panel is the main window's energy. The
  structure list then stores it with + Add current.
- **Structure list: reorder rows freely** – drag rows (one or several) to a new place, or Alt+↑ / Alt+↓.
- **Single point energy** – Calculate ▸ Single point energy (Ctrl+Shift+M) and a “Single point” button next to
  Minimize: energy of the geometry on screen with the toolbar method (force field, GFN2-xTB or GFN-FF with
  the toolbar charge / multiplicity); nothing moves.

## What's new in 1.18.0

- **Charge and multiplicity for xtb everywhere** – with GFN2-xTB or GFN-FF chosen, the main toolbar shows
  Charge and Mult. next to Method; they are used by Minimize, conformer refinement, relaxed scans and the
  structure list (xtb settings now asks for the multiplicity instead of --uhf). The relaxed-scan window has
  its own charge / multiplicity.
- **Spin-polarized GFN2-xTB** (spGFN2, `--spinpol --tblite`) as an option in xtb settings – open-shell states
  get spin polarization, so singlet–triplet gaps make sense (O₂: triplet 15.8 kcal/mol below the singlet;
  plain GFN2 puts the singlet 1.7 kcal/mol lower). Not used in relaxed scans or with fixed atoms (xtb then
  ignores the restraints).
- **Live energy profile while a relaxed scan runs** – every finished point appears at once in the
  Calculation panel and in the 3D view.
- **Structure list** (View ▸ Structure list, Ctrl+L, or the Structure list button): a small table of
  geometries with charge / multiplicity, method, energy and ΔE (per molecule and method). Add the structure
  on screen or a calculation step (“→ Structure list”), rename, add notes, sort, show a row again, recompute
  all rows with the same xtb method (single point or optimization), copy to Excel or save CSV / multi-xyz.
  Kept until you clear it.

## What's new in 1.17.0

- **Relaxed scans with xtb on this PC** – Calculate ▸ Relaxed scan with xtb: select 2, 3 or 4 atoms, choose
  from / to / points, GFN2-xTB or GFN-FF. Every point is optimized with the bond, angle or dihedral held
  (xtb `$constrain` + `$scan`); the scan opens in the Calculation panel with the energy plotted against the
  scanned coordinate. Stop keeps the points done so far. xtb outputs (xtb.out with xtbscan.log or
  xtbopt.log next to it) can also be opened with File ▸ Open.
- **TS optimization of a guess with GFN2-xTB** – Calculate ▸ TS optimization of this structure, or path
  method "No path – optimize a TS guess" in the TS search window: the structure (e.g. the top of a scan)
  goes straight to pysisyphus TS optimization (RS-I-RFO), Hessian and IRC – no product needed.

## What's new in 1.16.3

- DMF on Windows: the TS search could stop right after "Initial path: FB-ENM interpolation" with
  exit code 3228369023 (0xC06D007F, a DLL of the wrong version). The DMF environment now uses OpenBLAS
  instead of Intel MKL (also about 600 MB smaller), DMF and pysisyphus no longer see Mol3D Bridge's own
  DLLs, and the installation ends with a real Ipopt test. An older DMF environment shows
  "update needed – click to reinstall".
- Crash exit codes are explained in plain words, and a crash inside DMF prints where it happened.

## What's new in 1.16.2

- Job progress counted imaginary frequencies over the whole output. An ORCA OptTS that recalculates the
  Hessian prints a frequency block at every recalculation, so a TS with one imaginary mode was reported as
  "17 imaginary mode(s)". Now only the last frequency calculation counts (ORCA and Gaussian, in the
  Jobs tab and in StrainViz/optimization jobs).

## What's new in 1.16.1

- DMF checked for real (xtb GFN2, PyDMF 1.2.2, cyipopt 1.8 from the one-click installation):
  malonaldehyde proton transfer – DMF alone finds the symmetric TS (O–H 1.25 / 1.25 Å, one imaginary
  frequency 1267i cm⁻¹, barrier 4.0 kcal/mol); butadiene + ethylene Diels–Alder – DMF TS guess with forming
  C–C 2.14 / 2.17 Å (552i cm⁻¹), refined by pysisyphus to 2.13 / 2.13 Å (526i cm⁻¹), IRC connecting reactant
  complex and cyclohexene; the whole run took 28 s on 2 cores.
- The installation needs about 700 MB on disk (not 300 MB as stated before).

## What's new in 1.16.0

- **TS search: Direct MaxFlux (DMF) as an alternative path method** (Calculation tab ▸ *Path method*).
  PyDMF (Koda & Saito, JCTC 2024) optimizes the whole reaction path at once as a smooth curve, starting from a
  (correlated) FB-ENM interpolation; its highest point is the TS guess. pysisyphus then refines it exactly as
  after the growing string: TS optimization, Hessian, IRC and optimization of the IRC ends – same Results tab.
  Settings: number of path points (nmove), β, tolerance, more points near the barrier top. xtb (GFN2/GFN1/GFN0/
  GFN-FF, charge, multiplicity, ALPB solvent) gives energies and forces; the path points are computed side by
  side. The Monitor tab shows the path after every DMF iteration.
- **One-click installation** (*DMF (PyDMF)…*): PyDMF needs cyipopt, which only comes from conda-forge, so Mol3D
  Bridge downloads micromamba (checksum-pinned) and installs Python 3.12, ASE, cyipopt and PyDMF 1.2.2 into its
  own folder (about 700 MB on disk) – nothing else on the PC changes.
- References: S.-i. Koda, S. Saito, J. Chem. Theory Comput. 20, 2798 (2024); 20, 7176 (2024); 21, 3513 (2025).

## What's new in 1.15.17

- **`build_windows.bat` checks the download first** and explains problems in plain words instead of a long pip
  error: a wrong PC clock ("certificate is not yet valid"), an inspected network / antivirus HTTPS scanning, or no
  internet connection.

## What's new in 1.15.16

- **Scan plots show the scanned coordinate**: for a dihedral scan the x axis is the dihedral (°), for an angle
  the angle (°), for a bond the bond length (Å) – read from the Gaussian ModRedundant section or ORCA's
  `%geom Scan`, measured in each scan geometry (dihedrals run continuously, e.g. 0 … 360 or −180 … 180; atom names
  follow your ORCA / Gaussian numbering choice). ORCA parameter scans (%paras) use the parameter values. If the
  scanned coordinate is unknown, the x axis is the scan step (1, 2, 3 …) – no longer the optimization step.
- **The list shows Scan step, Opt. step and the scanned value**; clicking a point in the plot selects that step
  in the list (scrolled into view) and shows it, with "scan step 5 of 12 (optimization step 63) · Dihedral … = 130.9 °"
  in the status bar.

## What's new in 1.15.15

- **Every window fits on laptop screens**: windows and dialogs are shrunk onto the free screen area when they
  open and moved fully onto it; if their content cannot become that small, it scrolls – the OK / Close / Submit
  buttons at the bottom stay visible. Checked at 1280×720 (1920×1080 at 150 %) and 1024×600 for the main window,
  Gaussian / ORCA input, Defaults, View, Cluster, StrainViz, TS search, EDDB, NCI, host–guest, diradical,
  picture export and the guide.

## What's new in 1.15.14

- **Dragging several cluster files works smoothly**: the files are no longer downloaded *before* the drag starts
  (with several files a progress window popped up in the middle of the drag and broke it). Inside the window only
  the names travel and the transfer runs in the background; dropped on Explorer / Finder, the files are downloaded
  at the drop (once).
- **Progress for many files**: the Files tab shows "3 / 12 done…" and the number of items at the end.

## What's new in 1.15.13

- **Files tab: a drop always lands in the folder that is open** on that side – letting go over a folder row no
  longer puts the files into that folder. (To put files into a sub-folder: open it first, then drop.)

## What's new in 1.15.12

- **Files tab: same name at the destination → you are asked** (uploads, downloads, drag & drop, moving into a
  sub-folder): **Overwrite**, **Keep both** (the new copy gets a number: `frag1_2.out` – no spaces, so it stays easy
  to use on the cluster), **Skip** or **Cancel**. With several clashes, tick "Do the same for the other … files".

## What's new in 1.15.11

- **StrainViz ▸ Jobs ▸ Remove…** takes a finished (or cancelled / failed) job off the list and moves its files out
  of your home folder into the scratch space: `/scratch/$USER/strainviz-removed-calculations/<date>_<molecule>_<job>/`
  (same sub-folders as in the project, plus a README.txt). The dialog lists exactly what is moved. Folders that a
  newer job of the same molecule still uses stay; the fragment .xyz files you prepared always stay, so you can
  submit again. Running jobs must be cancelled first.

## What's new in 1.15.10

- **StrainViz (ORCA): a fragment that runs out of memory is run again** – alone, with all cores, at the end of the
  job (more cores → less memory needed per core), instead of failing. Seen on RAMSES with 20 GB for 32 cores:
  "exited on signal 9 (Killed)" in LEANSCF.
- **Submit warns about too little memory** for ORCA (under 2 GB per core) and offers 4 GB per core.
- **The job log shows why a fragment failed**: the last lines of its ORCA output are copied into the log.

## What's new in 1.15.9

- **No more "not chemically valid / Explicit valence … is greater than permitted" errors.** Structures from
  .gjf/.com/.inp/.xyz/outputs are bonded by distance; bicyclo[1.1.1]pentane (staffane) bridgeheads – 1.9 Å apart
  across the cage – or close contacts in a scan / TS geometry gave a carbon 5 bonds and the file was refused.
  Now such too-long contacts are left out and the bond orders worked out again (the staffane comes out exactly
  as drawn); anything still unusual is shown as it is, with a note in the status bar instead of an error box.

## What's new in 1.15.8

- **Building the installer no longer fails with "AssertionError: input window"**: the self-test run by
  `build_windows.bat` used your own saved settings, so a Gaussian route you had saved without "#p" made it fail.
  The self-test now uses its own empty settings – it cannot fail because of your settings and never changes them.

## What's new in 1.15.7

- **StrainViz with ORCA runs much faster**: fragments now run side by side instead of one after the other –
  e.g. 24 cores and 5 fragments: 3 fragments at a time with 8 cores each (ORCA gains little from more than
  ~8 cores on a small fragment). Each fragment runs in node scratch (/scratch/$USER/JOBID) instead of the
  network home folder; the outputs are written to the project as before, .gbw/.tmp files stay in scratch.
  The job log says how the cores are split.

## What's new in 1.15.6

- **Atom numbers, ORCA or Gaussian**: the **# Labels** button in the corner of every 3D view (next to 🎨 View),
  the right-click menu, or *View ▸ Labels and atom numbers*. Show *Atom numbers* or *Element + number* (C1, O2 …),
  numbered **as ORCA (first atom = 0)** or **as Gaussian (first atom = 1)**. The choice is remembered and also used
  for measurements, the builder's atom table and the HOMA table. *Ctrl+Shift+N* switches the numbers on / off.

## What's new in 1.15.5

- **Never logs in again by itself**: when the cluster (or the VPN / sleep) closes the connection, the Cluster window
  and the StrainViz window now show *logged out at HH:MM*, stop polling, and stay logged out – no new login, so no
  Duo request without your click. Double-click the host (or Connect) to log in again.
- **Help ▸ Cluster login history…** lists every login / logout of Mol3D Bridge with its time – compare it with the
  times of Duo requests on your phone (a request at a time not listed there came from another program or PC).
- **Big files without "Not responding"**: files over 50 MB (.molden.input, .fchk, .cube, outputs) are read in the
  background with a progress window; over 300 MB it says that it can take a minute or two.
- **Molden files read 3–4× faster** (216 MB test file: 7 s → 2 s), with identical orbitals (checked on 41 files).

## What's new in 1.15.4

- **Tidy job folders**: after a cluster job, NAME/ keeps only what you read – ORCA: .out, .inp, .molden.input,
  .json (and DOCKER's .docker*.xyz), Gaussian: .log, .gjf, .fchk – plus the slurm .txt. Everything else (.gbw,
  .hess, .cis, .bibtex, .property.txt, the .sh script, .needs; Gaussian's .chk) stays in the scratch folder
  (/scratch/$USER/JOBID; the slurm file names it). Gaussian now also uses that scratch folder.
- **Terminal: select = copy, right-click = paste** (like PuTTY / Termius). Double-click copies a word,
  Shift+right-click opens the menu. Fixes the error "'QClipboard' object has no attribute 'Selection'" on Windows.
- **ORCA .json** can be dropped or opened: the orbitals come from the .molden.input of the same job (same MOs);
  without one the geometry is shown.

## What's new in 1.15.3

- **Remember password** at the cluster login: when the cluster asks for your password (or the passphrase of your
  SSH key), tick *Remember password*. The next login fills it in by itself – Duo still asks on your phone.
  Windows keeps it encrypted for your Windows account (DPAPI); macOS / Linux use the system keychain. It is never
  stored as plain text. A remembered password the cluster rejects (e.g. after a password change) is removed and
  you are asked again. *Settings ▸ Forget remembered cluster passwords…* removes them all.

## What's new in 1.15.2

- **More files can be dropped or opened**: Tripos **.mol2**, AIMAll / Multiwfn wavefunctions **.wfn** and **.wfx**
  (structure) and ORCA **.hess** (structure), next to the .log/.out/.inp/.gjf/.com/.fchk/.molden/.cube/.xyz/.pdb/
  .mol/.sdf/.cdx files that already worked. Binary **.chk** and **.gbw** files get a clear note on what to run
  (formchk / orca_2mkl) and which file to drop instead.
- **Flat molecules keep their coordinates**: a planar structure from an input file, .xyz, .pdb or wavefunction file
  (e.g. benzene, water) used to be rebuilt as a new 3D model; now its coordinates are kept exactly.
- Dropping several files at once opens the first one and says so in the status bar.

## What's new in 1.15.1

- **Bond orders on or off**: View ▸ *Show bond orders*, the right-click menu of any 3D view, or the View window.
  Off draws every bond as one stick (simple ball & stick); a built-in template *Simple ball & stick (single bonds
  only)* does the same. Saved with your templates.

## What's new in 1.15.0

- **View / appearance window for every 3D view** (Chemcraft-like): the small **🎨 View** button in the corner of
  every 3D view (main window, StrainViz structure / fragments / results, TS search, …), *View ▸ Appearance…*
  (Ctrl+Shift+A) or the right-click menu. Change the color of each element, bonds (colored like the atoms or one
  color), atom size, bond thickness, shine (highlight strength), highlight size, shadow depth, opacity of atoms and
  bonds, background, outlines and label size – live.
- **Templates**: built-in looks (glossy default, Chemcraft-like matte, publication with outlines, thin sticks,
  space filling, dark, see-through, grey bonds) and your own (*Save as template…*). *Apply to all views* gives every
  open view the same look; *Use for new views* makes it the start look of every new window.
- **StrainViz – Jobs**: *Newest Gaussian / ORCA output* now shows the newest ORCA output for ORCA jobs (fragment
  runs and optimizations), not only Gaussian.
- **StrainViz – Submit** takes over the program, method, cores, memory, time and partition of the molecule's
  optimization from tab 1 (a green note says so; your later changes stay).
- **StrainViz – Fragments**: *Rotate* and *Select* buttons. Select: click atoms, drag a box, double-click a ring
  (right-drag still turns); Rotate: turn the molecule freely without marking anything.

## What's new in 1.14.0

* **StrainViz needs no manual installation any more.** On Connect without a StrainViz project, Mol3D Bridge
  offers to make one in ~/StrainViz-master (or the folder you typed):
  * *With the StrainViz code* (for the Gaussian engine) – the original StrainViz
    (github.com/CurtisColwell/StrainViz, MIT licence) is fetched with git on the cluster, or downloaded here
    and uploaded when the cluster cannot reach GitHub; StrainViz.bash is adapted (module from the job script,
    g16, python3).
  * *Folder only* – the ORCA engine needs no StrainViz code at all (Mol3D Bridge does the analysis).
  * *Set up StrainViz…* adds the code later.
* **StrainViz trimming fix (July 2026, issue #50).** Current StrainViz trims the atoms next to the capping
  hydrogens, which it did not do before; [5]CPP changes from 107.0 to 109.1 kcal/mol. Mol3D Bridge's analysis
  (ORCA engine) now follows the fixed version by default – identical to current StrainViz to 0.0004 kcal/mol per
  bond – with an option for the old behavior. Old scripts on the cluster are detected and can be updated with
  one click (the old ones are kept as scripts.before-DATE).

## What's new in 1.13.1

* **EDDB: Download and install** – one button in the EDDB window downloads runEDDB for your system (Windows,
  macOS, Linux; x86_64 or arm64) from the EDDB website, installs it into ~/runEDDB (no administrator rights,
  no browsing) and remembers it. Shown with runEDDB's terms first; *Update runEDDB* gets a newer version.

## What's new in 1.13.0

* **NCI analysis** (Analyses ▾ ▸ NCI analysis, or Calculate menu) – non-covalent interactions as in NCIPLOT /
  Multiwfn: reduced density gradient s and sign(λ2)ρ from the wavefunction (.fchk / .molden) on a 0.1 Å grid;
  the s = 0.5 surface in the 3D view colored blue (attractive, H-bonds) – green (van der Waals) – red
  (repulsive, ring strain); the classic s vs sign(λ2)ρ plot; NCIPLOT-style -dens / -grad cubes for VMD; option to
  compute only around the selected atoms. Checked on the water dimer (H-bond spike at ≈ −0.025 a.u.) and the
  benzene dimer.
* **Calculation guide** in the program: *About this…* in the Gaussian / ORCA input window (follows the chosen
  calculation) and in the EDDB, NCI, host–guest and diradical windows; Help ▸ Calculation guide lists all
  entries – what it is in plain words, a molecular example, how to set it up here, references.
* **Manual** (Mol3D Bridge manual.pptx / .pdf): Part 1 using the program, Part 2 the calculations explained,
  with a page on why to move to ORCA.

## What's new in 1.12.0

* **Host–guest binding** (Calculations ▸ *Analyses ▾* ▸ Host–guest binding, or Calculate menu):
  * *Load guest from file…* puts a guest in the center of the host on screen (principal axes aligned);
    any two separate molecules on screen are recognized as host (larger) and guest; charges / multiplicities
    per partner.
  * **1 Dock** – ORCA 6 DOCKER input (GFN2-xTB, GFN-FF or quick; optional rigid host); the guest .xyz is
    written and uploaded with the job. Open NAME.docker.xyz afterwards.
  * **2 Binding energy** – Gaussian `counterpoise=2` with `Fragment=` labels (optionally `opt`), or ORCA: five
    single points in one `$new_job` input (complex, host and guest each with the partner's ghost atoms `Sym:`,
    host and guest alone).
  * **3 Results** – open the finished .log / .out: ΔE(CP), uncorrected ΔE and BSSE in kcal/mol; a table over
    guests, copied with one click (Excel / Origin).
* **Diradical character** (Analyses ▾ ▸ Diradical character, or Calculate menu): Yamaguchi y0, y1 and the
  number of unpaired electrons (Head-Gordon N_U, Takatsuka N_D) from natural-orbital occupations –
  broken-symmetry UHF/UKS .fchk or .molden (UNOs computed from the alpha and beta orbitals; checked against
  PySCF), natural-orbital Molden files, ORCA CASSCF / MP2-natural-orbital outputs, Gaussian logs with
  pop=naturalorbital. Add each result to a series (e.g. by ring size) – table and plot of y0 / y1.
* New calculation type **Diradical character – broken-symmetry UHF/UKS**: Gaussian `U… guess=mix stable=opt
  pop=naturalorbital`; ORCA `UKS` with `%scf BrokenSym 1,1 end` from the triplet.

## What's new in 1.11.0

* **Builder like GaussView** (toolbar *✚ Builder*, Edit ▸ Builder, Ctrl+Shift+U, key **B**): element buttons and a
  periodic table, 36 functional groups, 17 rings / molecules. *Place on click*: click an H to replace it with the
  piece, an atom to change its element, a bond to cycle single → double → triple, empty space for a new piece (or
  to start a molecule from nothing). Hydrogens follow every change; *Tidy new atoms* relaxes only what changed.
* **Selected atoms:** make element, attach a group, delete (Del), add hydrogens, bond order (— = ≡ aromatic,
  break), **bond / angle / dihedral with a live slider** (Ctrl+G; move the last side, the first side, both halves,
  or only the atom), **atom list** (Ctrl+Shift+L: element, x, y, z, frozen – editable), mirror image, inversion.
* **Frozen atoms** (blue dashed rings): held in Minimize and written into inputs as Gaussian freeze codes (-1) and
  ORCA `%geom Constraints {C i C}`.
* **Aromaticity:** *NICS probes* (ghost atoms at ring centers, ±1 Å or a 0–3 Å scan; Gaussian `Bq`, ORCA `H:` with a
  dummy basis) and *HOMA / BLA* for every ring or a selected macrocyclic path.
* **Calculation defaults** (Settings or Cluster ▸ Calculation defaults…, Ctrl+Alt+D, toolbar *Defaults…*): one window
  for input-file defaults (method, solvent, %nprocshared/%mem, nprocs/%maxcore), cluster jobs for Gaussian / ORCA /
  ORCA 5 (cores, memory, time, partition, account, modules, folder, scratch, command), StrainViz, and this PC (xtb,
  EDDB). Save applies them to open windows; Export / Import shares one set with the group.
* **Stepwise CASSCF:** Gaussian – UHF natural orbitals, then CASSCF(n,m,UNO) via `--Link1--`; ORCA – RI-MP2 natural
  orbitals, then CASSCF (+ NEVPT2) via `$new_job` / `%moinp`. Roots and state averaging.
* **Two-step jobs:** optimization + frequencies, then a single point at a higher level (e.g. DLPNO-CCSD(T)) in one
  submission. On the cluster, every step gets the same cores, memory and checkpoint, and later steps read the
  job's own files.
* *TS search…* moved to the Calculations row of the toolbar.

## What's new in 1.10.1

Calculations and the cluster are easy to find: a second toolbar row *Calculations: Gaussian input · ORCA input · EDDB | Cluster: Cluster login · Terminal · Files · Jobs | StrainViz*, and a top-level **Cluster** menu (Ctrl+Shift+T terminal, Ctrl+Shift+F files, Ctrl+Shift+J jobs, Ctrl+Shift+V StrainViz).

## What's new in 1.10.0

* **Bonds for the picture:** click a bond (or two atoms) and right-click: *Hide bond* or *Draw a bond*
  (Edit ▸ Bonds, Ctrl+Shift+X / Ctrl+Shift+B) – e.g. hydrogen bonds, metal–ligand contacts, or a cluttered
  bond left out. Only the drawing changes; coordinates, calculations and saved files do not.
  *Show bonds as calculated* undoes it.
* **Depth fog on/off:** *View ▸ Depth fog* (key **F**, toolbar *Fog*) – off draws every atom in full
  color. Remembered, and used by every 3D view and picture.
* **Input window by calculation type** (Gaussian and ORCA): single point, optimization, + frequencies,
  frequencies, transition state, IRC, relaxed scan (bond/angle/dihedral from the atoms you clicked), TDDFT
  (excited states; excited-state optimization), NMR, NBO, EPR (ORCA), stability (Gaussian); solvent SMD /
  CPCM. **Templates**: *Save as template…* keeps method, job type, solvent, options and resources under a
  name – choose it next time for the same conditions. **Several structures…** writes or submits the same
  calculation for all conformers or a set of files.
* **EPR runs with ORCA 5**: EPR inputs (`%eprnmr`) go to the cluster as *ORCA 5* jobs –
  `module load chem/ORCA/5.0.4-gompi-2022a`, `${EBROOTORCA}/bin/orca`, as in runorca504.sh.
* **File browser:** click *Name*, *Size* or *Modified* to sort, click again to invert (folders stay on top).
  Drag files from the cluster side straight into Explorer / Finder (they are downloaded first), and from
  Explorer onto the cluster side.
* **EDDB on this PC** (*Calculate ▸ EDDB on this PC (runEDDB)…*): runs the free runEDDB program of the
  Szczepanik group on the open .fchk / .molden / ORCA .json – or on the structure on screen, which runEDDB
  computes itself with GFN2-xTB – for the whole molecule or one ring, π only if wanted, and shows the
  EDDB (EDLB, BDF) cubes. runEDDB is not bundled; the *Download and install* button in the EDDB window
  fetches the right package for your computer from https://aromaticity.uj.edu.pl/runeddb/ and puts it into
  ~/runEDDB (after you accept its academic-use terms).

## What's new in 1.9.0

* **Cluster window like Termius** (*Cluster* menu, or the blue *Cluster login* button in the second toolbar row,
  Ctrl+Shift+T): saved hosts, one login (key + passphrase + Duo) shared by every terminal, the file
  browser, the jobs and the StrainViz window. Real terminals (xterm-256color: colors, vim/less/top,
  scrollback, copy/paste). A two-pane file browser: drag and drop between this PC and the cluster (also
  from Explorer), double-click a `.log` / `.out` / `.fchk` / `.xyz` on the cluster to open it here (its
  `.fchk` / `.molden` comes along for the orbitals), edit text files in place.
* **Gaussian and ORCA jobs:** *Submit to cluster…* in the Gaussian and ORCA input dialogs, or the Jobs
  tab (from the structure on screen, a local input, or an input already on the cluster). Job scripts follow
  `rungjf.sh` and `runorca600.sh` (modules, scratch folder, `formchk`, `orca_2mkl -molden`, results moved
  into `NAME/`). `%NProcShared`/`%Mem` and `%pal`/`%maxcore` are set to match the SLURM request. The job
  list shows state, optimization step and energy; *Open result in Mol3D* downloads and opens it.
* **StrainViz with ORCA:** in the StrainViz window choose *Program: ORCA* and any ORCA keywords
  (`r2SCAN-3c`, `wB97X-D4 def2-TZVP`, …) – for the optimization and for the fragment runs. Mol3D Bridge
  does the StrainViz analysis itself from the ORCA gradients (Wilson B-matrix projection onto bonds,
  angles and dihedrals). On the StrainViz [5]CPP example (Gaussian outputs) it reproduces the original
  StrainViz.py to < 0.001 kcal/mol per bond (`tests/test_strain_engine.py`).
* **Faster:** orbitals and densities on the grid 10–40× faster (Gaussians factorize along x, y, z, so each
  shell is three 1-D tables and one matrix product); isosurfaces 3× faster (exact vertex welding on grid
  edges); conformer minimization on all CPU cores; the GPU view keeps the scene on the graphics card while
  rotating; the terminal stays responsive when a command prints megabytes.
* American spelling throughout (optimization, color).

## What's new in 1.8.0

* **Orbitals, densities, EDDB:** open a `.fchk` (Gaussian: `formchk job.chk`) – any MO, the total or
  spin density is computed on a grid and drawn as a smooth isosurface – or any `.cube` / `.cub` file
  (cubegen, orca_plot, Multiwfn, **RunEDDB** EDDB files). Iso value, colors, opacity, grid quality,
  *Save as .cube*; pictures as with every 3D view. Orbital values were checked against an independent
  implementation (iodata + gbasis) for s–h shells, Cartesian and spherical, to 1e-8.
* **TDDFT spectra window** (*Excited states ▸ Spectra & MO diagram…*): UV-vis and CD with separate
  energy shifts and widths, length/velocity gauge, experimental overlay, CSV / Excel export, the **live
  Excel workbook** and the **ChemDraw MO diagram** of `orca_mo_diagram.py` – now for ORCA and Gaussian.
* **IR:** line width and scaling factor, export of the spectrum and the mode list (CSV / Excel).
* **StrainViz color scale:** a fixed min/max (per strain type) kept for every molecule, so several
  molecules can be compared on the same scale; color maps StrainViz, blue–white–red, viridis.

## What's new in 1.7.0

* **Publication pictures:** *File ▸ Save picture…* (Ctrl+Shift+P), or right-click any 3D view (main
  window, TS search, StrainViz). Cropped to the molecule, exactly as oriented; width in cm (single /
  double column presets) and DPI (default 600), PNG / TIFF, or vector **SVG / PDF**; white or transparent
  background; black CYLview-style outlines; one cylinder per bond or double/triple bonds; depth cueing
  on/off; StrainViz pictures get the color bar. *Copy picture* puts a high-resolution image on the
  clipboard for PowerPoint / Word / ChemDraw.
* Nicer 3D drawing everywhere: bonds are shaded cylinders that start at the atom surface.

## What's new in 1.6.0

* **The whole StrainViz study in one window:** structure from the main window → Gaussian optimization
  on the cluster → fragment editor (pick atoms to delete, automatic capping H, symmetric copies,
  coverage check) → upload → StrainViz → jobs → colored results. Tested end to end; for [5]CPP the
  fragment editor reproduces the five fragments of the StrainViz example exactly.

## What's new in 1.5.1

* **Cluster login with Termius keys:** the *SSH key…* dialog takes the private key as pasted text or a
  file (OpenSSH, PEM, PuTTY .ppk v2/v3), the passphrase and – to check – the public key. Clear messages
  for a wrong passphrase, a public key given instead of the private one, or a key the cluster rejects.
* **ORCA / Gaussian outputs (preview):** open a `.out` / `.log` file – optimization and scan steps with
  an energy plot, frequencies with animated vibrations and an IR spectrum, excited states with UV-vis /
  CD spectra, orbital energies.
* Fixed: bonds were not drawn for perfectly planar molecules.

## What's new in 1.5.0

* **StrainViz on the cluster** (*Cluster ▸ StrainViz*, toolbar *StrainViz…*, Ctrl+Shift+V): a window
  that logs in to RAMSES (or any SLURM cluster) over SSH – key + Cisco Duo – and lets you upload
  molecules, submit StrainViz jobs, follow them live and see the strain colors. See below.
* The terminal interface *svui* no longer shows garbled characters on login nodes without a
  UTF-8 locale.

## What's new in 1.4.0

* **StrainViz results in color** – open the export of the new cluster interface *svui* (or a
  StrainViz output folder): bonds colored by strain like VMD, Total/Bond/Angle/Dihedral, totals,
  warnings and the most strained bonds. Totals are identical to StrainViz's own output.

## What's new in 1.3.5

* **Builds and downloads work behind virus scanners and network filters.** The xtb download (and the
  one-click pysisyphus installation) failed with `CERTIFICATE_VERIFY_FAILED` on some PCs, because
  Python checked certificates itself instead of asking Windows. Mol3D Bridge now uses the operating
  system's certificate check, like pip (verification stays on).
* If xtb still cannot be downloaded, the build **finishes without it** instead of stopping, and an
  xtb file downloaded in the browser is picked up automatically (checksum-verified) – in the build
  and via *xtb settings ▸ Use downloaded file…*.
* No more license warnings during installation (modern `pyproject.toml` license fields).

## What's new in 1.3.4

* **Ctrl+D for ChemDraw: exact view, rotatable in 3D, correct enantiomer – all three at once.**
  The real cause of the mirror images is now known and fixed: ChemDraw stores 3D coordinates in the
  order x, y, z (checked in Revvity's open-source ChemDraw file-format code) with +z pointing into
  the screen (checked against the R/S labels ChemDraw 23.8 itself wrote into a 3D file). Earlier
  versions wrote z, y, x, which ChemDraw read as the mirror image (for DMA-2: R,R instead of S,S).
  Ctrl+D now sends the exact view with wedges plus correctly encoded 3D coordinates.

## What's new in 1.3.3

* **ChemDraw keeps your view angle.** ChemDraw re-orients 3D molfiles on paste. Ctrl+D now also puts
  ChemDraw's own data of exactly the current view (with wedges) on the clipboard, which ChemDraw
  reads first – the pasted drawing looks exactly like the view in Mol3D Bridge (checked to 0.0°,
  never mirrored). Ctrl+C already did this. Same for the copies in the TS window.

## What's new in 1.3.2

* **ChemDraw sometimes showed the mirror image** after a 3D copy (Ctrl+D). The copy used to embed
  extra 3D coordinates inside the ChemDraw (CDX) data, whose handedness convention is not
  documented consistently. Ctrl+D now hands ChemDraw a standard 3D MDL molfile with wedges – a
  format whose handedness is unambiguous – so the drawing and the 3D data always agree. (The old
  route is still available: *Settings ▸ ChemDraw 3D copy: embed 3D positions in CDX data*, off.)
* **No more crossed double bonds:** exocyclic C=C bonds next to stereocenters (e.g. in
  DMA-type fluorenylidene/anthrylidene systems) were written as “either” (crossed). Every copy now
  takes E/Z from the actual geometry.

## What's new in 1.3.1

* Quick installation guide; pysisyphus license (GPL v3) and citations checked and stated in the
  README, `THIRD_PARTY_NOTICES.md`, the pysisyphus dialog and every `summary.txt`.

## What's new in 1.3.0

* **TS results are stored automatically** in a results folder you choose (default
  `Documents\Mol3D Bridge\TS results`), one clearly named folder per run with a summary, the TS,
  both minima, the IRC path, an SD file with energies, the inputs and the full pysisyphus output.
  Stopped and failed runs are kept too (marked in the folder name). *Open a saved run…* reopens
  any of them.

## What's new in 1.2.4

* TS window: the **active structure** (the one you last clicked) has a blue frame and a blue
  title; Copy, Paste, Swap and Relabel act on it.
* **Copy 3D / Paste** in both structures (also Ctrl+C / Ctrl+V): copies the exact 3D structure
  with hydrogens and atom numbers – between reactant and product, to the main window, or to
  ChemDraw / ReShiki. **→ Copy to product / ← Copy to reactant** does it in one click.
* Numbering check: the bonds that change are drawn dashed in orange (formed on the reactant side,
  broken on the product side) and the warning stays a warning – the calculation no longer asks
  to renumber; you swap atoms as you see fit.

## What's new in 1.2.3

* Windows: pysisyphus stopped with `OSError: [WinError 1314] A required privilege is not held`
  (it creates a symbolic link, which Windows only allows with administrator rights or Developer
  Mode). Mol3D Bridge now starts pysisyphus through a small launcher that skips that optional link.

## What's new in 1.2.2

* **One-click pysisyphus installation** in the TS window, like the xtb download, and automatic
  detection of pysisyphus installed with pip (also when its folder is not on PATH).

## What's new in 1.2.1

* Windows: pysisyphus crashed with `UnicodeEncodeError: 'charmap' codec` when it printed
  formulas such as C₅₄H₃₆. pysis is now always started in UTF-8 mode.

## What's new in 1.2.0

* **Transition-state search with pysisyphus** in its own window: reactant and product side by side,
  atom-number display, automatic and manual renumbering, the full pysisyphus input as a form and
  as YAML, live output monitor with the growing reaction path, and the TS plus both IRC minima as
  results.

## What's new in 1.1.0

* **Python API** (`from mol3d_bridge import Molecule3D`) and **`m3b` command-line tool**:
  build, minimize (MMFF94/MMFF94s/UFF/GFN2-xTB/GFN-FF), conformer search, set internal
  coordinates, export XYZ/MOL/SDF/PDB/ORCA/Gaussian — no window needed.
* Runs on **Python 3.9 and newer** (tested on 3.9, 3.12, 3.13). The desktop window is an optional
  extra (`pip install "mol3d-bridge[gui]"`).
* Licensing prepared for public release: author and copyright, full license texts in `licenses/`,
  license files of the exact bundled package versions collected into every installer
  (`third_party_licenses/`), Qt/xtb source information, trademark notice.

## What's new in 1.0.2

* **ChemDraw asked "Change Settings?" and, with *Don't Change Settings*, wanted a document 9212
  pages wide.** The ChemDraw data declared a default bond length of 0.0002 pt (RDKit writes the
  value in raw 1/65536-pt units), so ChemDraw scaled the structure up ~67,000x. Copies now declare
  the real bond length and are drawn at it.
* New *Settings > ChemDraw bond length for copies...*: 14.4 pt (ACS Document 1996, default), 30 pt
  (ChemDraw "New Document") or custom - set it to your document style.

## What's new in 1.0

* Real desktop application with installers, icon, About box, file associations, crash log
  (*Help ▸ Open log / data folder*).
* **Paste no longer minimizes.** The structure is built in 3D and shown oriented like your
  drawing; press **Ctrl+M** when you want to minimize (or switch on *Settings ▸ Minimize
  automatically after pasting*).
* **Strained / unusual structures fixed** (e.g. cycloparaphenylenes such as
  `C1(C2=CC=C(C3=CC=C(C4=CC=C5C=C4)C=C3)C=C2)=CC=C(C6=CC=C5C=C6)C=C1`): 3D building now tries
  ETKDG, then more tolerant distance geometry, each with a time limit – it can no longer hang –
  and as a last resort starts from the drawing itself.
* **ChemDraw / ReShiki pre-cleaned drawings:** coordinates in other units (points, 1/65536 pt
  from 3D CDX) are rescaled, drawings that only carry a few depth hints are no longer mistaken
  for 3D models, invalid structures give a clear message, and pasting while a calculation runs is
  refused instead of colliding with it.

## Workflow

| Step | ChemDraw / ReShiki | Mol3D Bridge |
|---|---|---|
| 1 | select the structure, **Ctrl+C** | **Ctrl+V** → hydrogens added, 3D model built and shown like your drawing - **not** minimized |
| 2 | | rotate / measure / **Ctrl+M** minimize again / **Ctrl+K** conformer search |
| 3 | | rotate to the view you want (or **Ctrl+0** = best flat view), **Ctrl+C** |
| 4 | **Ctrl+V** → 2D drawing in that orientation, wedges/hashes from real depth | |
| 5 | | **Ctrl+E** → ORCA input, **Ctrl+Shift+G** → Gaussian input (preview, copy, save) |

### Adjusting the starting structure (Edit atoms mode, key **E**)

| Action | How |
|---|---|
| Rotate view | left-drag (Rotate mode) or right-drag (Edit mode); wheel = zoom |
| Select atoms | click, Shift+click to add, drag a box on empty space, double-click = whole molecule, Ctrl+A |
| Select a substituent | select the atom that stays, then the atom of the group → **Ctrl+Shift+S** |
| Move | drag a selected atom (screen plane); **Alt+drag** = depth; arrow keys / PgUp/PgDn nudge |
| Rotate a group | **Shift+drag** on a selected atom (rotates around the group's center) |
| Exact values | select 2/3/4 atoms in order → **Ctrl+G** sets distance / angle / dihedral (last atom's side moves) |
| Minimize from your geometry | **Ctrl+M** (Edit ▸ *Hold selected atoms fixed* freezes them; *Relax after each move* minimizes automatically) |
| Undo | **Ctrl+Z** (every drag is one undo step) |

Attached hydrogens move with their atoms (toggle in the Edit menu). After a move the
force-field energy of the unminimized geometry is shown, and you are warned if an edit inverted a
stereocenter or C=C relative to the drawing. *Rebuild* (Ctrl+B) throws the edits away and re-embeds
the pasted drawing.

### Copy keeping 3D (like Chem3D's copy to ChemDraw)

* **Ctrl+D – for ChemDraw:** the drawing is the current view (with wedges), and every atom also
  carries its 3D position (CDX `3DPosition`), as ChemDraw/Chem3D store 3D structures. Rotating it
  in 3D in ChemDraw keeps the real geometry. (*Settings ▸ ChemDraw 3D copy: use CDX 3D positions*
  off = a 3D molfile instead.)
* **Ctrl+Shift+D – for ReShiki:** a 3D molfile (x/y = current view, z = depth). ReShiki keeps the
  z value as atom depth; its 3D tool then starts from this geometry. (No CDX is put on the clipboard
  here on purpose: ReShiki reads CDX first but keeps depth only from molfiles.)
* Both are checked when copying: stereo decoded from the written 3D coordinates must match the model.
* If ChemDraw ever shows the mirror image after a 3D rotation, tick *Settings ▸ ChemDraw 3D copy:
  invert depth*.
* Pasting **into** Mol3D Bridge: 3D positions inside ChemDraw data are ignored (the drawing and its
  wedges are used and the model is rebuilt) unless a real 3D molfile is on the clipboard too.

Other copies: **Ctrl+Shift+C** clean 2D depiction (stereo from the 3D model),
**Ctrl+Alt+C** 3D molfile, Edit ▸ Copy XYZ, **Ctrl+Shift+I** picture of the 3D view.

## Clipboard formats

Read (best first) and written, matching what ChemDraw writes and ReShiki reads/writes:

| | Windows | macOS | Linux |
|---|---|---|---|
| CDX | `ChemDraw Interchange Format` | `com.revvity.chemdraw.cdx-clipboard` (+ PerkinElmer/CambridgeSoft aliases) | `chemical/x-cdx` |
| CDXML | `ChemDraw XML`, `chemical/x-cdxml` (read) | `com.revvity.cdxml` … (read) | `chemical/x-cdxml` (read) |
| Molfile | `MDLCT` (length-prefixed), `chemical/x-mdl-molfile` | `com.mdli.molfile` | `chemical/x-mdl-molfile` |
| SMILES | `SMILES` | `org.opensmiles.smiles` | `chemical/x-daylight-smiles` |
| Text | SMILES (or molfile, see Settings), also accepts pasted MOL / CDXML / InChI / XYZ text | | |

CDX reading/writing uses RDKit's ChemDraw support (`Chem.HasChemDrawCDXSupport()`).
If your RDKit lacks it, MOL + SMILES are still used, and in ChemDraw
*Edit ▸ Copy As ▸ MOL Text* always works.

## Methods

| Method | Needs | Typical time (30 atoms) | Notes |
|---|---|---|---|
| MMFF94 / MMFF94s | nothing (RDKit) | < 0.2 s | default; organic molecules |
| UFF | nothing | < 0.2 s | automatic fallback when MMFF lacks parameters (metals) |
| GFN2-xTB | `xtb` program | ~1–3 s | semi-empirical QM; much better starting geometries for DFT, charged species, metals |
| GFN-FF | `xtb` program | < 1 s | xtb's general force field |

**xtb setup:** Calculate ▸ *xtb settings…* → *Download xtb 6.7.1* (official GitHub release,
SHA-256 verified; Windows/Linux). On macOS: `conda install -c conda-forge xtb`, then *Browse…*.
Settings: threads, ALPB implicit solvent, convergence level, charge / unpaired electrons
(auto from the structure). Frozen atoms (*Hold selected atoms fixed*) are passed to xtb as `$fix`.
Cite: Bannwarth, Ehlert, Grimme, *J. Chem. Theory Comput.* 2019, 15, 1652 (doi:10.1021/acs.jctc.8b01176).

**Animated optimization:** every minimization is shown step by step with a live energy curve
(ΔE vs step, log scale). Force fields use FIRE with a small step cap (0.02 Å per atom per step,
Settings ▸ *Force-field step size*) followed by a BFGS polish, so the result is the true minimum;
xtb steps are streamed from `xtbopt.log` and interpolated. The playback is timed by the wall
clock (Settings ▸ *Animation length*, default 5 s; geometries that barely move take ~1 s). You can
rotate/zoom while it runs; **Esc / ■ Stop** skips the animation (or stops xtb and keeps the last
step). *Settings ▸ Animate optimizations* off = instant.

**Conformer search** = N ETKDG starts minimized with MMFF (duplicates pruned at 0.25 Å RMSD,
sorted by energy). With GFN2-xTB selected you are offered *Refine all conformers with xtb*,
which re-optimizes and re-ranks them.

## Cluster: terminal, files and Gaussian / ORCA jobs

the *Cluster* menu or the second toolbar row – *Terminal* (Ctrl+Shift+T), *Files* (Ctrl+Shift+F), *Jobs* (Ctrl+Shift+J).

* **Hosts** (left): RAMSES login 1 and 4 are preset; *Edit…* sets user name, SSH key (the Termius key
  works: OpenSSH, PEM or PuTTY `.ppk`; the passphrase is asked for and kept only while the program runs)
  and the folder the file browser starts in. Double-click to log in; Duo is asked once.
* **Terminal:** `+ Terminal` (Ctrl+Shift+T inside the window) opens more shells on the same login.
  Copy: select with the mouse (or Ctrl+Shift+C), paste: Ctrl+Shift+V / middle click; Shift+PageUp for
  the scrollback.
* **Files:** this PC on the left, the cluster on the right. Drag files or folders across (or from
  Explorer onto the cluster side), or use → / ←. Right-click: open in Mol3D Bridge, edit as text, submit an
  input as a job, rename, delete, open a terminal here.
* **Jobs:** program, input (written from the structure on screen, opened from a file, or sent from the
  Gaussian / ORCA dialog), job name, cluster folder, cores, memory, time, partition, modules. *Show job
  script* shows exactly what is submitted. The input goes to `FOLDER/NAME.gjf` / `.inp`; at the end the
  job moves `NAME.*` into `FOLDER/NAME/` (like rungjf.sh / runorca600.sh). ORCA runs in the scratch
  folder and copies `.gbw .xyz .trj .hess .json .molden.input` back, also when the time limit is near.
  The job list is kept on the cluster (`~/.mol3d/jobs.json`), so every PC sees it.

## StrainViz on the cluster (RAMSES)

*Cluster ▸ StrainViz…* (or *StrainViz…* in the second toolbar row) opens a window on your PC that does everything
on the cluster for you over SSH – no terminal needed.

**Before the first use**

1. The cluster needs StrainViz in your home folder (`~/StrainViz-master` with `StrainViz.bash`,
   `scripts/`, `input/`, `output/`), as for running it by hand.
2. Off campus, start the **UzK VPN** first – RAMSES is only reachable from the university network.
3. Your SSH key – the one whose public key is registered for RAMSES. Click **SSH key…** and either
   choose the private key file (OpenSSH, PEM or PuTTY `.ppk`) or **paste the private key text**
   (in Termius: Keychain ▸ your key ▸ *Private key*). Enter the passphrase; optionally paste the
   public key too, and the dialog confirms that both belong together. A pasted key can be saved as
   `~/.ssh/mol3d_cluster_key` for next time; the passphrase is never saved.

**Connect.** Host `ramses1.itcc.uni-koeln.de` (or `ramses4…`), your user name, the SSH key →
*Connect*. On the first connection the window shows the server's key fingerprint – compare it with
the one Termius showed you and confirm. Then the Duo question appears: click *Duo Push* (approve on
the phone) or type a passcode. A key passphrase is asked for the same way. Nothing is stored except
host, user name, key *path* and folder.

The window walks through the whole study:

**1 Structure & optimization** – *Take the structure from the main window* (draw/paste it there and
pre-optimize with MMFF94 or GFN2-xTB first), or open an .xyz / .mol / Gaussian or ORCA output. Give it a
name and click *Optimize on the cluster*: Gaussian `opt` (+ `freq`, to prove a true minimum) at the level
of theory StrainViz will use, as its own SLURM job in `optimizations/NAME/`. StrainViz only handles
neutral singlets (it writes `0 1` into every input) – the tab checks that. Already optimized? *Already
optimized – make fragments with it*.

**2 Fragments** – when the optimization job has finished, *Use optimized structure* (tab 4) brings its
final geometry here (with a warning if it did not converge or has imaginary frequencies). Mark the atoms
to **delete** for one fragment – click atoms, Shift-drag a box, double-click a ring; their H atoms go
with them – and click *Make fragment + symmetric copies*: every cut bond gets a capping H along the old
bond, and all symmetry-equivalent fragments are made at once (StrainViz: "symmetrically deleting
portions"). For [5]CPP, marking one phenylene gives exactly the five fragments of the StrainViz example.
The list notes cut double/aromatic bonds, capping H that come too close to other atoms and fragments
that fall apart; *Color by coverage* shows atoms that are in no fragment. Atoms that stay keep their
coordinates exactly (StrainViz maps fragments onto the molecule by coordinates). *Upload to the cluster*
writes `input/NAME.xyz` and `input/NAME/frag*.xyz` (old fragment files there are removed); *Save files on
this PC* keeps a copy.

**3 Submit StrainViz** – the molecules in `input/` with StrainViz's checks, the job settings and *Submit*.
The job does the same as `strainviz_job.sh` (module `chem/Gaussian`, `bash StrainViz.bash`). *New
molecule…* still uploads hand-made .xyz files.

**Gaussian or ORCA.** *Program* in the job settings chooses the engine for the optimization and the
StrainViz runs. With ORCA the job runs the same two calculations per fragment as StrainViz.bash (capping H
optimized with all other atoms fixed, then the free relaxation) in `orca/NAME/`; when it has finished,
Mol3D Bridge downloads the outputs, does the StrainViz analysis and writes `output/NAME_ORCA/` in the
usual StrainViz format – so results from Gaussian and ORCA sit side by side.

**4 Jobs** – optimizations and StrainViz runs: state, progress (optimization step and force; capping-H
optimizations and strain calculations), run time, node, the live log or newest Gaussian output, errors,
imaginary frequencies and negative strain energies. *Cancel job* runs `scancel`. Jobs from *svui* show
up too (shared `.svui/jobs.json`).

**5 Results** – every `output/NAME/` run, downloaded to *Documents\Mol3D Bridge\StrainViz results\NAME*
and shown with the strain colors, totals and most strained bonds; *Open in the main window* continues
there. *Cluster ▸ Send this structure to StrainViz* starts a new study from the main window.

## StrainViz results in color

*File ▸ Open StrainViz result…* (Ctrl+Shift+O, or drag the file into the window) opens a finished
StrainViz run (C. E. Colwell et al., *Chem. Sci.* **2020**, 11, 3923):

* the `NAME_strainviz.zip` that the cluster interface **svui** exports (Results tab, `e`), or
* any file of a StrainViz `output/NAME/` folder (`total_force.txt`, `NAME.xyz`).

Bonds are colored green → yellow → red by strain, exactly like StrainViz's VMD scripts (lowest to
highest bond of the shown type). The StrainViz panel switches between **Total / Bond / Angle /
Dihedral**, shows the color scale in kcal/mol, the totals, warnings from the run (e.g. negative
strain energies) and the most strained bonds – click one to select it. Atom numbers in the panel
follow StrainViz (from 1). *Normal colors* goes back to the usual view.

## Orbitals, densities and EDDB

*File ▸ Open* a `.fchk` / `.fch` file: the **Surfaces** panel lists the orbitals around the HOMO–LUMO gap
(*Show all orbitals* for the rest), the total density and, for open shells, the spin density. Picking one
computes it on a grid (*Grid*: draft / normal / fine) and draws the isosurface (orbitals ± in two colors).
For an ORCA calculation, write cube files with `orca_plot` and open those. Any `.cube` / `.cub` file
works the same way – RunEDDB's EDDB files, cubegen, Multiwfn. *Auto* picks an iso value that encloses
~85 % of the orbital / density; for densities the panel shows the integral and the fraction inside the
surface. Opacity below 100 % draws the surfaces translucent over the molecule. Right-click the view for a
publication picture. In the panel of an opened `.log` / `.out`, *Orbitals ▸ Show orbitals in 3D* opens
the `.fchk` with the same name.

## TDDFT spectra

In the panel of a TDDFT output, *Excited states ▸ Spectra & MO diagram…* opens a window with the
UV-vis and CD spectra (Gaussian broadening in energy, ε and Δε in M⁻¹ cm⁻¹; negative shift = red shift),
the transitions, an optional experimental spectrum (two-column CSV/text, scaled to the calculation), and
exports: CSV, Excel, the Excel workbook with live formulas (shifts, widths and gauge editable in Excel;
charts and MO diagram labels follow) and the ChemDraw MO diagram (.cdxml – open in ChemDraw, copy to
PowerPoint; or right-click the MO diagram tab to copy a picture).

## Gaussian and ORCA inputs

*Gaussian input…* (Ctrl+Shift+G) / *ORCA input…* (Ctrl+E) in the second toolbar row (also under Calculate and Cluster): choose the
**calculation** (single point, optimization, frequencies, TS, IRC, relaxed scan, TDDFT, excited-state
optimization, NMR, NBO, EPR, stability), the **method / basis** (list or typed), the **solvent** (SMD /
CPCM), charge and multiplicity (checked against the electron count), cores and memory. The route line /
keyword line is built from these and stays editable; *Your additions* are appended (gen basis, extra
`%` blocks …). For a scan, click the 2–4 atoms in the 3D view before opening the window. *Templates* keep a
whole setting under a name. *Save…*, *Copy*, *Several structures…* (all conformers or files) and *Submit to
cluster…*.

## Notes / limits

* Atoms can be moved but not added/deleted: change connectivity in ChemDraw/ReShiki and paste again.
* Stereo is checked both ways (drawing → 3D, 3D → drawing); a warning appears in the status bar
  if a projection makes a C=C or stereocenter ambiguous — rotate or use *clean 2D*.
* Atom indices (View ▸ Labels ▸ Atom index) are 0-based, the same numbering ORCA uses
  for `%geom Constraints`.
* MM geometries are a starting point; optimize with ORCA (e.g. r2SCAN-3c or GFN2-xTB) afterwards.

Files: `mol3d_bridge.py` (GUI), `m3b_core.py` (chemistry, scriptable without GUI),
`m3b_clipboard.py` (ChemDraw/ReShiki clipboard bridge).
