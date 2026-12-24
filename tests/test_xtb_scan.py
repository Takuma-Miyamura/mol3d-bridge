"""1.17.0: relaxed scans with xtb (input, reading the result, scanned coordinate) and TS optimization of a guess."""
import os
from mol3d_bridge import core, dmf, qcout, ts

D = os.path.join(os.path.dirname(__file__), "data", "xtb_scan")


def test_scan_input():
    t = core.xtb_scan_input([0, 1, 2, 3], -180, 180, 37, force=1.0)
    assert "dihedral: 1,2,3,4,-180.0000" in t and "1: -180.0000,180.0000,37" in t and t.strip().endswith("$end")
    assert "distance: 3,5," in core.xtb_scan_input([2, 4], 1.5, 3.0, 16)
    assert "angle: 1,2,3," in core.xtb_scan_input([0, 1, 2], 100, 130, 7)


def test_read_xtb_scan():
    p = os.path.join(D, "xtb.out")
    assert qcout.sniff(p) == "xtb"
    r = qcout.load(p)
    assert r.program == "xtb" and r.method.startswith("GFN2-xTB") and r.normal
    assert len(r.frames) == 13 and len(r.scan_points()) == 13 and r.kind() == "scan (13 points)"
    c = qcout.scan_coordinate(p)
    assert c == {"kind": "dihedral", "atoms": [0, 1, 2, 3]}
    vals = [qcout.measure(f.coords, c["kind"], c["atoms"]) for f in r.frames]
    assert abs(abs(vals[0]) - 180) < 1 and abs(vals[6]) < 1          # n-butane: anti … eclipsed … anti
    e = [f.energy for f in r.frames]
    assert e.index(max(e)) == 6 and min(e) == e[0]


def test_guess_mode_yaml():
    s = ts.TSSettings()
    y = dmf.tsopt_yaml(s, ts.GUESS_FILE)
    assert f"fn: {ts.GUESS_FILE}" in y and "tsopt:" in y and "irc:" in y
