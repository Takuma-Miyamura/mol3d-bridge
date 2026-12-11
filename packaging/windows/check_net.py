"""Before the build downloads anything: can this PC reach pypi.org? Explains the usual problems in plain words."""
import datetime
import ssl
import sys
import urllib.error
import urllib.request

URL = "https://pypi.org/simple/pip/"
try:
    urllib.request.urlopen(URL, timeout=20).read(100)
    sys.exit(0)
except Exception as ex:  # noqa: BLE001
    msg = str(ex)
    now = datetime.datetime.now()
    print()
    print(" Cannot download the Python packages needed for the build:")
    print("   " + msg[:300])
    print()
    if "not yet valid" in msg or "has expired" in msg:
        print(f" The clock of this PC says {now:%Y-%m-%d %H:%M}. That date is wrong, so the security certificates")
        print(" of pypi.org look invalid. Fix the date and time:")
        print("   Settings > Time & language > Date & time > 'Set time automatically' ON, then 'Sync now'.")
        print(" Then run this file again.")
    elif isinstance(getattr(ex, "reason", None), ssl.SSLError) or "CERTIFICATE_VERIFY_FAILED" in msg:
        print(" The secure connection is being inspected (university network, VPN or antivirus 'HTTPS scanning').")
        print(" Try another network (e.g. phone hotspot) or switch off HTTPS scanning in the antivirus, then run again.")
    else:
        print(" No internet connection to pypi.org (offline, proxy or firewall). Connect and run this file again.")
    print()
    sys.exit(1)
