"""Read the archived experiments using Python's standard library. Use --native to reacquire."""

import argparse
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
READERS = (
    "recoil/read.py",
    "recoil/controls.py",
    "guide_balance/check.py",
    "flight/check.py",
    "flight/phase_read.py",
    "flight/direction/read.py",
    "dwell/read.py",
)
NATIVE = (
    "recoil/acquire.py",
    "recoil/clocks.py",
    "recoil/serial.py",
    "recoil/common.py",
    "guide_balance/measure.py",
    "flight/measure.py",
    "flight/quadratures.py",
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
        for name in NATIVE:
            subprocess.run([sys.executable, "-B", str(HERE / name)], check=True)
