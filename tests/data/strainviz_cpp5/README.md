[5]CPP example of StrainViz (https://github.com/CurtisColwell/StrainViz, input/example-molecule, MIT License,
Copyright (c) 2019 Curtis E. Colwell): the molecule, its five fragments (dummy1–5, renamed frag1–5) and their
Gaussian outputs, plus ref/ = the result of the original scripts/StrainViz.py on exactly these files.
Used to check that Mol3D Bridge's own analysis (strain_engine.py, which also serves ORCA) gives the same numbers.

ref/ was made with StrainViz before its July 2026 fix of the fragment-end trimming (issue #50, PR #52) – Mol3D
Bridge reproduces it with trim=False (total 107.045 kcal/mol). ref_fixed/ is the current StrainViz master
(commit 40f5977) on the same files – reproduced with trim=True, the default (total 109.149 kcal/mol).
