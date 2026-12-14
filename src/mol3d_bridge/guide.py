"""Calculation guide: a simple explanation, a molecular example, how to set it up in Mol3D Bridge and the key
references – for every calculation and analysis. Shown in the input window and the analysis windows (the
"About this calculation" button) and used for the manual."""
from __future__ import annotations

import html

# key → dict(title, what, example, setup, tips, refs). refs: (citation, url or "")
GUIDE = {
    "opt": dict(
        title="Geometry optimization",
        what="The program moves the atoms downhill on the energy surface until the forces are (almost) zero. "
             "The result is the nearest stable structure – a minimum. It is not necessarily the most stable "
             "conformer; that needs a conformer search first.",
        example="Butane started in the eclipsed form ends in the nearest staggered (gauche or anti) minimum.",
        setup=["Build or paste the structure; Minimize (Ctrl+M) gives a good start for free.",
               "Gaussian input… or ORCA input… ▸ Calculation: Optimization (+ frequencies).",
               "Pick the method and solvent, then Submit to cluster…"],
        tips="Always follow with a frequency calculation (next topic). Use the same method and basis for both.",
        refs=[("C. Peng, P. Y. Ayala, H. B. Schlegel, M. J. Frisch, J. Comput. Chem. 1996, 17, 49 "
               "(optimization in redundant internal coordinates)", "")]),
    "freq": dict(
        title="Frequencies – why after every optimization",
        what="A frequency calculation computes the curvature of the energy surface (the Hessian). All real "
             "frequencies = a true minimum. One imaginary frequency (printed as a negative number) = a saddle "
             "point, i.e. a transition state. The frequencies also give the zero-point energy, enthalpy and "
             "Gibbs free energy, and the IR / Raman spectrum.",
        example="Ethane: all frequencies real at the staggered minimum; the eclipsed form has one imaginary "
                "frequency – the CH3 rotation that leads back to staggered.",
        setup=["Calculation: Optimization + frequencies (one job), or Frequencies on an optimized structure.",
               "Open the output: imaginary modes are listed first and can be animated; IR spectrum in Spectra."],
        tips="An unwanted imaginary frequency at a 'minimum': displace along that mode (animate it, pick a frame) "
             "and optimize again.",
        refs=[("J. W. Ochterski, Thermochemistry in Gaussian, Gaussian, Inc. white paper, 2000", "")]),
    "ts": dict(
        title="Transition states and the imaginary frequency",
        what="A transition state (TS) is the highest point on the lowest path between reactant and product: a "
             "maximum along the reaction coordinate, a minimum in all other directions. It has exactly one "
             "imaginary frequency; animating it shows the atoms moving towards reactant and product.",
        example="HCN ⇌ HNC: at the TS the H sits bridging C and N; the imaginary mode moves H from C towards N.",
        setup=["Get a good guess first: a relaxed scan, the TS search on this PC (pysisyphus), or by hand.",
               "Calculation: Transition state (+ frequencies) – Gaussian opt=(ts,calcfc), ORCA OptTS with an "
               "exact Hessian.",
               "Check: exactly one imaginary frequency, and its animation is the reaction. Then run an IRC."],
        tips="More than one imaginary frequency: the structure is a higher-order saddle – follow the extra mode.",
        refs=[("K. Fukui, Acc. Chem. Res. 1981, 14, 363 (reaction path)", ""),
              ("C. Peng, P. Y. Ayala, H. B. Schlegel, M. J. Frisch, J. Comput. Chem. 1996, 17, 49", "")]),
    "irc": dict(
        title="IRC – does the TS connect the right minima?",
        what="The intrinsic reaction coordinate follows the steepest-descent path from the TS down both sides. "
             "If one end is the reactant and the other the product, the TS is the right one.",
        example="Diels–Alder TS of butadiene + ethylene: one direction ends in the two molecules, the other in "
                "cyclohexene.",
        setup=["Start from the optimized TS (with its Hessian). Calculation: IRC.",
               "Open the output: the path plays as an animation with its energy curve."],
        tips="", refs=[("K. Fukui, Acc. Chem. Res. 1981, 14, 363", "")]),
    "pysis": dict(
        title="TS search on this PC (pysisyphus)",
        what="Give a reactant and a product with the same atom order. A growing string of structures is "
             "built between them and relaxed (GFN2-xTB by default); its highest point is refined to the TS "
             "and checked by an IRC. A fast, cheap first guess for the DFT TS on the cluster.",
        example="Claisen rearrangement of allyl vinyl ether: reactant and product in, TS and the two IRC ends out.",
        setup=["Calculate ▸ Transition-state search (Ctrl+T, or TS search… in the toolbar).",
               "Load reactant and product (pre-optimize them), start; follow the string as it grows.",
               "Send the TS to Gaussian / ORCA (Transition state) for the final structure."],
        tips="The atom order must be the same in both structures (build the product by editing the reactant). "
             "Path method “Direct MaxFlux (DMF)” is an alternative to the growing string: the whole path is "
             "optimized at once as a smooth curve and its highest point becomes the TS guess – often more "
             "robust for difficult or concerted reactions. Installed with one click (PyDMF + cyipopt).",
        refs=[("J. Steinmetzer, S. Kupfer, S. Gräfe, Int. J. Quantum Chem. 2021, 121, e26390 (pysisyphus)",
               "https://doi.org/10.1002/qua.26390"),
              ("S.-i. Koda, S. Saito, J. Chem. Theory Comput. 2024, 20, 2798 (direct MaxFlux, DMF)",
               "https://doi.org/10.1021/acs.jctc.3c01246"),
              ("S.-i. Koda, S. Saito, J. Chem. Theory Comput. 2024, 20, 7176 and 2025, 21, 3513 "
               "(FB-ENM initial path)", "https://doi.org/10.1021/acs.jctc.4c00792"),
              ("B. Peters, A. Heyden, A. T. Bell, A. Chakraborty, J. Chem. Phys. 2004, 120, 7877 "
               "(growing string method)", ""),
              ("C. Bannwarth, S. Ehlert, S. Grimme, J. Chem. Theory Comput. 2019, 15, 1652 (GFN2-xTB)", "")]),
    "scan": dict(
        title="Relaxed scan",
        what="One bond, angle or dihedral is set to a series of values; everything else is optimized at each "
             "step. The energy curve shows barriers and gives starting structures for TS searches.",
        example="Biphenyl: scan the central dihedral 0–180° – minima near ±45°, barriers at 0° (planar) and 90° (perpendicular).",
        setup=["Click 2, 3 or 4 atoms, then Gaussian / ORCA input ▸ Relaxed scan (steps and step size are "
               "suggested).", "Open the output: energy curve and the structure at each point."],
        tips="Take the highest point as the start for a TS optimization.", refs=[]),
    "td": dict(
        title="TDDFT – excited states, UV-vis and CD",
        what="Time-dependent DFT gives vertical excitation energies (where absorption bands are) and their "
             "oscillator strengths (how intense) – rotatory strengths for CD. Range-separated functionals "
             "(ωB97X-D, CAM-B3LYP) are safer for charge-transfer states.",
        example="Pyrene: the weak S1 (¹Lb) and strong S2 (¹La) bands; [n]CPPs: the HOMO→LUMO transition is "
                "symmetry-forbidden, so the strong band is S0→S2/S3.",
        setup=["Calculation: TDDFT – excited states; set the number of states (20 is a good start).",
               "Open the output ▸ Spectra: broadened UV-vis / CD, overlay of the experiment, MO diagram.",
               "Excited-state optimization (fluorescence): TDDFT – excited-state optimization, root = state."],
        tips="Compare shapes and trends rather than absolute wavelengths (errors of 0.2–0.3 eV are typical).",
        refs=[("E. Runge, E. K. U. Gross, Phys. Rev. Lett. 1984, 52, 997", ""),
              ("A. Dreuw, M. Head-Gordon, Chem. Rev. 2005, 105, 4009", ""),
              ("R. L. Martin, J. Chem. Phys. 2003, 118, 4775 (natural transition orbitals)", "")]),
    "nics": dict(
        title="NICS – nucleus-independent chemical shift",
        what="A 'ghost' atom without nucleus or electrons is placed in or above a ring and its NMR shielding is "
             "computed. A ring current induced by the magnetic field shields the center: negative NICS = "
             "aromatic, positive = antiaromatic. NICS(1)zz (1 Å above, component along the ring normal) is "
             "the most reliable single value; a NICS scan (0–3 Å) shows the whole profile.",
        example="Benzene: clearly negative (aromatic). Cyclobutadiene: positive (antiaromatic). Homoaromatic "
                "rings and macrocycles: NICS scans and NICSzz across the cavity.",
        setup=["Builder ▸ Aromaticity ▸ NICS probes… (select the ring atoms, or all rings).",
               "Gaussian / ORCA input ▸ NMR shieldings – the probes are written as Bq (Gaussian) or H: with "
               "a dummy basis (ORCA).",
               "NICS = −(isotropic shielding at the probe); NICSzz = −(zz component)."],
        tips="Use the same level for all rings you compare; B3LYP or PBE0 with 6-311+G(d,p) / def2-TZVP is common.",
        refs=[("P. v. R. Schleyer, C. Maerker, A. Dransfeld, H. Jiao, N. J. R. van Eikema Hommes, "
               "J. Am. Chem. Soc. 1996, 118, 6317 (NICS)", ""),
              ("H. Fallah-Bagher-Shaidaei, C. S. Wannere, C. Corminboeuf, R. Puchta, P. v. R. Schleyer, "
               "Org. Lett. 2006, 8, 863 (NICSzz)", ""),
              ("A. Stanger, J. Org. Chem. 2006, 71, 883 (NICS scan)", "")]),
    "homa": dict(
        title="HOMA – aromaticity from bond lengths",
        what="The harmonic oscillator model of aromaticity compares each bond length with an ideal aromatic "
             "value: HOMA = 1 for benzene-like equalized bonds, ≤ 0 for localized single/double bonds. Free – "
             "it only needs the geometry.",
        example="Benzene ≈ 0.98–1.0; cyclohexene strongly negative; the bonds along a CPP hoop show how "
                "quinoidal it is.",
        setup=["Builder ▸ Aromaticity ▸ HOMA / BLA (every ring; select the atoms of a macrocyclic path to "
               "get its HOMA too)."],
        tips="Use optimized (DFT) geometries, not force-field ones.",
        refs=[("J. Kruszewski, T. M. Krygowski, Tetrahedron Lett. 1972, 13, 3839", ""),
              ("T. M. Krygowski, J. Chem. Inf. Comput. Sci. 1993, 33, 70", "")]),
    "eddb": dict(
        title="EDDB – electron density of delocalized bonds",
        what="EDDB splits the electron density into localized (atoms, bonds) and delocalized parts. The number "
             "of electrons delocalized around a ring – EDDB(ring) – is a measure of aromaticity, and the "
             "EDDB isosurface shows where they are.",
        example="Benzene: most of its six π electrons are delocalized around the ring. In macrocycles the EDDB "
                "path shows whether delocalization runs around the whole ring (global) or stays in the arenes "
                "(local).",
        setup=["Run a single point that writes a .fchk (Gaussian) or .molden / .json (ORCA) – or use the "
               "structure on screen (runEDDB's own GFN2-xTB).",
               "Calculate ▸ EDDB on this PC: whole molecule, or one ring / path (click its atoms in order); "
               "π only if you like.", "The EDDB surface appears like an orbital; EDLB / BDF maps optional."],
        tips="runEDDB is free for academic use – the Download and install button in the EDDB window fetches and "
             "installs it in one click.",
        refs=[("D. W. Szczepanik, M. Andrzejak, J. Dominikowska, B. Pawełek, T. M. Krygowski, H. Szatylowicz, "
               "M. Solà, Phys. Chem. Chem. Phys. 2017, 19, 28970", "https://doi.org/10.1039/C7CP06114E"),
              ("EDDB / runEDDB website", "https://aromaticity.uj.edu.pl/eddb")]),
    "diradical": dict(
        title="Diradical character (y0)",
        what="Some closed-shell molecules have two electrons that are only weakly paired – between a normal "
             "bond and two radicals. Natural-orbital occupations measure this: the highest occupied natural "
             "orbital (HONO) holds 2 electrons in a normal molecule and 1 in a pure diradical, the LUNO 0 or 1. "
             "Yamaguchi's index y0 turns this into 0 (closed shell) … 1 (pure diradical).",
        example="H2 pulled apart: y0 = 0 at 0.74 Å, 0.71 at 2.5 Å, 0.98 at 4 Å (BS-UHF/6-31G, computed with "
                "Mol3D Bridge). Large [n]acenes and quinoidal nanohoops gain diradical character with size.",
        setup=["Gaussian / ORCA input ▸ Diradical character – broken-symmetry UHF/UKS (Gaussian guess=mix "
               "stable=opt; ORCA BrokenSym 1,1).",
               "Open the .fchk / .molden: Analyses ▾ ▸ Diradical character → y0, y1, unpaired electrons.",
               "Add each molecule to the series (label = ring size) for a y0 plot."],
        tips="Compare y0 at one fixed level (often UHF or LC-UBLYP); DFT values are smaller than UHF ones.",
        refs=[("K. Yamaguchi, Chem. Phys. Lett. 1975, 33, 330 (diradical index)", ""),
              ("M. Nakano et al., Phys. Rev. Lett. 2007, 99, 033001 (y and nonlinear optics)", ""),
              ("M. Head-Gordon, Chem. Phys. Lett. 2003, 372, 508 (number of unpaired electrons)", ""),
              ("L. Noodleman, J. Chem. Phys. 1981, 74, 5737 (broken symmetry)", "")]),
    "casscf": dict(
        title="CASSCF – more than one configuration",
        what="DFT and Hartree–Fock describe a molecule by one electron configuration. Bond breaking, diradicals, "
             "many excited states and transition metals need several at once. CASSCF picks an active space – "
             "n electrons in m orbitals, written CAS(n,m) – and mixes all configurations inside it.",
        example="H2 dissociation: RHF goes far too high; CASSCF(2,2) (σ and σ*) dissociates correctly. "
                "Butadiene π system: CAS(4,4).",
        setup=["Gaussian / ORCA input ▸ CASSCF – stepwise: step 1 makes natural orbitals (Gaussian UHF NOs, ORCA "
               "MP2 natural orbitals), step 2 runs CASSCF from them.",
               "Choose electrons / orbitals: orbitals with occupations clearly between 2 and 0 in step 1.",
               "Check the active orbitals in the output (and in the orbital viewer)."],
        tips="Start small (2,2), (4,4); every added orbital pair multiplies the cost.",
        refs=[("B. O. Roos, P. R. Taylor, P. E. M. Siegbahn, Chem. Phys. 1980, 48, 157", "")]),
    "nevpt2": dict(
        title="NEVPT2 and state-averaged CASSCF",
        what="CASSCF gets the 'static' correlation right but misses the 'dynamic' correlation of all other "
             "electrons; NEVPT2 adds it by perturbation theory – needed for reliable energies. "
             "SA-CASSCF optimizes one set of orbitals for several states at once (equal weights by default) so "
             "that ground and excited states are treated alike – needed for excitation energies and crossings.",
        example="Ethylene twisting or photoswitches: SA-CASSCF(2,2) with 2–3 roots gives S0/S1 along the "
                "twist; NEVPT2 on top gives the energies.",
        setup=["CASSCF – stepwise (ORCA): tick + NEVPT2; roots > 1 = state averaging."],
        tips="", refs=[("C. Angeli, R. Cimiraglia, S. Evangelisti, T. Leininger, J.-P. Malrieu, J. Chem. Phys. 2001, "
                        "114, 10252 (NEVPT2)", ""),
                       ("H.-J. Werner, W. Meyer, J. Chem. Phys. 1981, 74, 5794 (state-averaged MCSCF)", "")]),
    "optsp": dict(
        title="Two steps: cheap geometry, accurate energy",
        what="Geometries change little with the method; energies change a lot. So optimize (and run "
             "frequencies) with an efficient DFT method, then compute the energy once with an accurate method at "
             "that geometry. DLPNO-CCSD(T) gives near-coupled-cluster accuracy for molecules with 100+ atoms.",
        example="Barrier of a Diels–Alder reaction: r2SCAN-3c geometries, DLPNO-CCSD(T)/cc-pVTZ energies.",
        setup=["Calculation: Two steps – choose the step-2 level; one submission runs both."],
        tips="", refs=[("C. Riplinger, F. Neese, J. Chem. Phys. 2013, 138, 034106 (DLPNO-CCSD(T))", ""),
                       ("S. Grimme, A. Hansen, S. Ehlert, J.-M. Mewes, J. Chem. Phys. 2021, 154, 064103 "
                        "(r2SCAN-3c)", "")]),
    "docker": dict(
        title="Docking a guest – ORCA DOCKER",
        what="Finding where a guest sits in a host by hand is guesswork. DOCKER tries many positions and "
             "orientations, optimizes each with GFN2-xTB (or GFN-FF) and keeps the best complex.",
        example="NH4+ in 18-crown-6; C60 in [10]CPP; small aromatics in a cyclo-pyrenylene.",
        setup=["Host and guest on screen (Analyses ▾ ▸ Host–guest binding ▸ Load guest from file…).",
               "Tab 1 Dock: level, rigid host or not ▸ Submit. Open NAME.docker.xyz afterwards.",
               "Re-optimize the best complex with DFT before computing the binding energy."],
        tips="", refs=[("ORCA 6 manual: DOCKER", "https://faccts.de/docs/orca/6.0/manual/contents/typical/docker.html"),
                       ("C. Bannwarth, S. Ehlert, S. Grimme, J. Chem. Theory Comput. 2019, 15, 1652 (GFN2-xTB)",
                        "")]),
    "binding": dict(
        title="Binding energy and counterpoise (BSSE)",
        what="ΔE(bind) = E(complex) − E(host) − E(guest). With finite basis sets each partner 'borrows' basis "
             "functions of the other in the complex, which makes binding look too strong – the basis set "
             "superposition error (BSSE). The counterpoise correction computes each partner with the other's "
             "basis functions present (ghost atoms) and removes it.",
        example="Water dimer: with a small basis such as 6-31G(d) the uncorrected binding is clearly too strong; "
                "with def2-TZVP the BSSE becomes much smaller.",
        setup=["Analyses ▾ ▸ Host–guest binding ▸ 2 Binding energy (Gaussian counterpoise=2 or the ORCA "
               "5-step input) ▸ 3 Results: ΔE(CP), uncorrected ΔE and BSSE."],
        tips="Use dispersion-corrected methods (D3/D4, ωB97X-D, ωB97M-V) – binding in host–guest systems is "
             "mostly dispersion.",
        refs=[("S. F. Boys, F. Bernardi, Mol. Phys. 1970, 19, 553", ""),
              ("Gaussian: Counterpoise keyword", "https://gaussian.com/counterpoise/")]),
    "nci": dict(
        title="NCI – seeing non-covalent interactions",
        what="Where two molecules (or two parts of one) touch, the electron density is low but almost flat – "
             "its reduced gradient s drops. NCI draws these low-s regions as surfaces and colors them by "
             "sign(λ2)ρ: blue = attractive (hydrogen bonds), green = van der Waals (π-stacking, CH–π), red = "
             "repulsive (steric clash, ring strain).",
        example="Water dimer: a small blue disk on the O–H···O hydrogen bond. Benzene dimer: a broad green "
                "sheet between the rings and red caps in the ring centers. Host–guest complexes: green "
                "surfaces show where the guest touches the host.",
        setup=["Run any single point that writes a .fchk or .molden (the complex).",
               "Analyses ▾ ▸ NCI analysis ▸ Compute: surface in the 3D view, s vs sign(λ2)ρ plot below.",
               "Big molecules: select the contact atoms and tick 'Only the region around the selected atoms'.",
               "Save cubes (VMD) writes the NCIPLOT-style -dens / -grad cubes."],
        tips="Mol3D Bridge uses the wavefunction density (like Multiwfn); gradient and Hessian by finite "
             "differences on a 0.1 Å grid.",
        refs=[("E. R. Johnson, S. Keinan, P. Mori-Sánchez, J. Contreras-García, A. J. Cohen, W. Yang, "
               "J. Am. Chem. Soc. 2010, 132, 6498 (NCI)", ""),
              ("J. Contreras-García et al., J. Chem. Theory Comput. 2011, 7, 625 (NCIPLOT)", ""),
              ("T. Lu, F. Chen, J. Comput. Chem. 2012, 33, 580; T. Lu, J. Chem. Phys. 2024, 161, 082503 "
               "(Multiwfn)", "")]),
    "strainviz": dict(
        title="StrainViz – where is the strain?",
        what="The molecule is cut into small fragments that keep the strained geometry; each fragment is "
             "relaxed and the energy released is assigned to its bonds, angles and dihedrals. The result is a "
             "map: bonds colored by how much strain they carry.",
        example="[5]CPP: the strain is spread over the bent phenylene rings; larger [n]CPPs carry less per bond.",
        setup=["Cluster ▸ StrainViz ▸ Connect. No project on the cluster yet: Mol3D Bridge offers to make one – "
               "with the StrainViz code (Gaussian engine) or as a plain folder (ORCA engine, nothing to install).",
               "Structure & optimization, fragments, submit, follow the jobs, results – with Gaussian or ORCA."],
        tips="StrainViz fixed its fragment-end trimming in July 2026 (issue #50): numbers change slightly "
             "([5]CPP 107.0 → 109.1 kcal/mol). Set up StrainViz… updates old scripts; the ORCA analysis uses the "
             "fixed version unless you untick 'trim the capped ends'.",
        refs=[("C. E. Colwell, T. W. Price, T. Stauch, R. Jasti, Chem. Sci. 2020, 11, 3923", ""),
              ("StrainViz code (MIT licence)", "https://github.com/CurtisColwell/StrainViz")]),
    "conformers": dict(
        title="Conformer search and xtb",
        what="Flexible molecules have many minima. A conformer search makes many 3D starting structures "
             "(ETKDG), minimizes them with a force field or GFN2-xTB and keeps the different ones, ranked by "
             "energy. Take the lowest few to DFT.",
        example="Ibuprofen: dozens of side-chain conformers within a few kcal/mol.",
        setup=["Calculate ▸ Conformer search (Ctrl+K); method in the toolbar (MMFF94 … GFN2-xTB).",
               "Refine all conformers with xtb; pick them in the conformer list; Several structures… sends "
               "them all to Gaussian / ORCA."],
        tips="", refs=[("S. Riniker, G. A. Landrum, J. Chem. Inf. Model. 2015, 55, 2562 (ETKDG)", ""),
                       ("C. Bannwarth, S. Ehlert, S. Grimme, J. Chem. Theory Comput. 2019, 15, 1652", "")]),
    "solvent": dict(
        title="Solvent models (SMD, CPCM)",
        what="Implicit solvation surrounds the molecule by a polarizable continuum instead of explicit solvent "
             "molecules. CPCM gives the electrostatics; SMD adds non-electrostatic terms and is the usual "
             "choice for solvation free energies.",
        example="Zwitterionic glycine is only a minimum in (implicit) water, not in the gas phase.",
        setup=["Any input window ▸ Solvent: SMD or CPCM + the solvent."], tips="",
        refs=[("A. V. Marenich, C. J. Cramer, D. G. Truhlar, J. Phys. Chem. B 2009, 113, 6378 (SMD)", "")]),
    "epr": dict(
        title="EPR – g-tensor and hyperfine couplings",
        what="For radicals: the g-tensor (position of the EPR line) and the hyperfine couplings (splitting by "
             "magnetic nuclei, e.g. ¹H, ¹⁴N) are computed from the spin density.",
        example="Nitroxide radicals (TEMPO): ¹⁴N hyperfine coupling and g-anisotropy.",
        setup=["ORCA input ▸ EPR (runs with ORCA 5 on the cluster); multiplicity 2 for a radical."], tips="",
        refs=[("ORCA manual: EPR and NMR properties", "")]),
}

JOB_TOPIC = {"opt": "opt", "optfreq": "freq", "freq": "freq", "ts": "ts", "irc": "irc", "scan": "scan",
             "td": "td", "tdopt": "td", "nmr": "nics", "nbo": None, "epr": "epr", "stable": "diradical",
             "diradical": "diradical", "casscf": "casscf", "optsp": "optsp", "sp": None, "custom": None}


def html_for(key):
    g = GUIDE.get(key)
    if not g:
        return ""
    e = html.escape
    steps = "".join(f"<li>{e(s)}</li>" for s in g["setup"])
    refs = "".join(f"<li>{e(t)}" + (f" – <a href='{u}'>{e(u)}</a>" if u else "") + "</li>" for t, u in g["refs"])
    return (f"<h3>{e(g['title'])}</h3><p>{e(g['what'])}</p>"
            f"<p><b>Example.</b> {e(g['example'])}</p>"
            f"<p><b>In Mol3D Bridge</b></p><ol>{steps}</ol>"
            + (f"<p><b>Tip.</b> {e(g['tips'])}</p>" if g.get("tips") else "")
            + (f"<p><b>References</b></p><ul style='font-size:9pt'>{refs}</ul>" if refs else ""))


def show(parent, key):
    """A small window with the guide entry."""
    from PySide6.QtWidgets import QDialog, QDialogButtonBox, QTextBrowser, QVBoxLayout
    d = QDialog(parent)
    d.setWindowTitle("About this calculation")
    d.resize(600, 560)
    lay = QVBoxLayout(d)
    t = QTextBrowser()
    t.setOpenExternalLinks(True)
    t.setHtml(html_for(key) or "<p>No guide entry.</p>")
    lay.addWidget(t)
    bb = QDialogButtonBox(QDialogButtonBox.Close)
    bb.rejected.connect(d.reject)
    lay.addWidget(bb)
    d.exec()


def guide_button(parent, key_or_fn, text="About this calculation…"):
    """A QPushButton that opens the guide entry (key, or a function returning the current key)."""
    from PySide6.QtWidgets import QPushButton
    b = QPushButton(text)
    b.setToolTip("What it is, a molecular example, how to set it up here, and references")
    b.clicked.connect(lambda: show(parent, key_or_fn() if callable(key_or_fn) else key_or_fn))
    return b
