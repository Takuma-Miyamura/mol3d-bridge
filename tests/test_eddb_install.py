"""runEDDB one-click install: package choice and unpacking (with a stand-in zip, no network)."""
import os
import sys
import zipfile

import pytest

from mol3d_bridge import eddb


def test_package_names():
    assert eddb.package_name("Windows", "AMD64") == "runEDDB_windows_x86_64.zip"
    assert eddb.package_name("Darwin", "arm64") == "runEDDB_macos_arm64.zip"
    assert eddb.package_name("Linux", "aarch64") == "runEDDB_linux_arm64.zip"


@pytest.mark.skipif(sys.platform.startswith("win"), reason="stand-in is a shell script")
def test_install_takes_only_the_program(tmp_path):
    z = tmp_path / "pkg.zip"
    with zipfile.ZipFile(z, "w") as f:
        f.writestr("runEDDB_linux_x86_64/runEDDB", "#!/bin/sh\necho runEDDB help\n")
        f.writestr("runEDDB_linux_x86_64/install.sh", "#!/bin/sh\n")
        f.writestr("../outside.txt", "x")
    target = tmp_path / "home" / "runEDDB"
    p = eddb.install(target=str(target), url=z.as_uri())
    assert os.listdir(target) == ["runEDDB"] and os.access(p, os.X_OK)
    assert not (tmp_path / "outside.txt").exists()
