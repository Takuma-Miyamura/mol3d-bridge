"""Job progress counts imaginary frequencies of the LAST frequency block only
(ORCA OptTS with Hessian recalculation prints many blocks)."""
import os, shlex, subprocess
from mol3d_bridge import qcout

D = os.path.join(os.path.dirname(__file__), "data")

def _run(path, prog):
    return int(subprocess.run(qcout.imag_count_cmd(shlex.quote(path), prog), shell=True,
                              capture_output=True, text=True).stdout.strip())

def test_orca_last_block(tmp_path):
    p = os.path.join(D, "orca_tsopt_multi_freq.out")
    assert open(p).read().count("imaginary mode") > 1
    assert _run(p, "ORCA") == 1

def test_gaussian_last_block(tmp_path):
    p = tmp_path / "g.log"
    p.write_text(" Harmonic frequencies (cm**-1), IR\n Frequencies --   -300.1   -50.2   20.0\n"
                 " Harmonic frequencies (cm**-1), IR\n Frequencies --   -812.4    12.2   20.0\n"
                 " Frequencies --     40.0    50.0   60.0\n")
    assert _run(str(p), "Gaussian") == 1

def test_no_freq(tmp_path):
    p = tmp_path / "x.out"; p.write_text("nothing\n")
    assert _run(str(p), "ORCA") == 0 and _run(str(p), "Gaussian") == 0
