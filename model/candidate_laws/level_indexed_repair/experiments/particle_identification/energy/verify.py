"""Read the archived experiments using Python's standard library. Use --native to reacquire."""

import argparse
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
READERS = (
    "rest_pair/verify.py",
    "rest_pair/resolution/check.py",
    "recoil/read.py",
    "recoil/controls.py",
    "guide_balance/check.py",
    "guide_balance/reactions/check.py",
    "guide_balance/reactions/relay.py",
    "guide_balance/reactions/contrasts/check.py",
    "guide_balance/reactions/in_flight/check.py",
    "guide_balance/reactions/in_flight/donor_readout/check.py",
    "guide_balance/reactions/donor_balance/check.py",
    "pooled_work/readout.py",
    "storage_clock/check.py",
    "storage_clock/phase_choice/check.py",
    "storage_clock/contact_probe/check.py",
    "flight/check.py",
    "flight/phase_read.py",
    "flight/returns/read.py",
    "flight/direction/read.py",
    "dwell/read.py",
)
NATIVE = (
    "recoil/acquire.py",
    "recoil/clocks.py",
    "recoil/serial.py",
    "recoil/common.py",
    "guide_balance/measure.py",
    "guide_balance/reactions/relay_native.py",
    "guide_balance/reactions/in_flight/acquire.py",
    "guide_balance/reactions/in_flight/donor_readout/acquire.py",
    "pooled_work/native.py",
    "storage_clock/acquire.py",
    "storage_clock/phase_choice/acquire.py",
    "storage_clock/contact_probe/acquire.py",
    "flight/measure.py",
    "flight/quadratures.py",
    "flight/returns/acquire.py",
    "flight/returns/priority.py",
    "flight/returns/standards.py",
    "flight/direction/forecast.py",
    "flight/direction/acquire.py",
    "dwell/acquire.py",
)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", action="store_true")
    args = parser.parse_args()
    for name in READERS:
        subprocess.run([sys.executable, "-I", "-S", "-B", str(HERE / name)], check=True)
    if args.native:
        subprocess.run(
            [sys.executable, "-IB", str(HERE / "rest_pair/verify.py"), "--native-only"],
            check=True,
        )
        subprocess.run(
            [sys.executable, "-B", str(HERE / "flight/returns/acquire.py"), "--fine"],
            check=True,
        )
        for name in NATIVE:
            subprocess.run([sys.executable, "-B", str(HERE / name)], check=True)
