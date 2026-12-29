"""Replay the price comparisons and transport bound with the standard library."""

from pathlib import Path
import subprocess
import sys

import pytest

JOINT = Path(__file__).parent / "experiments/particle_identification/joint"


@pytest.mark.parametrize("reader", [
    "junction/transport/all_lengths.py",
    "junction/transport/reach/check.py",
    "junction/transport/handoff/readback.py",
    "rest_transfer/read.py",
])
def test_transport(reader):
    subprocess.run([sys.executable, "-IBS", str(JOINT / reader)], check=True)


@pytest.mark.parametrize("reader", [
    "quotient.py", "small.py", "books.py", "ordinary/check.py", "ordinary/pairs.py",
    "ordinary/standard.py",
])
def test_exterior_grants_and_separate_panels(reader):
    script = JOINT.parent / "charge/neighbourhood/panels" / reader
    subprocess.run([sys.executable, "-IBS", str(script)], check=True)
