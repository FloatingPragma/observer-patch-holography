"""Verify the Row 3 review packet from the checkout that contains it."""

import argparse
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
RER = HERE.parents[5]
ROW3 = "model.candidate_laws.reciprocal_seam.openwave.row_03"
ROW2 = "model.candidate_laws.reciprocal_seam.openwave.row_02"


def verify_hashes():
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        expected, relative = line.split("  ", 1)
        actual = sha256((RER / relative).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Evidence has changed: {relative}")


def replay(material=None, ports=None, cache=None, lean=False):
    verify_hashes()
    native = ["--material", str(material.resolve())] if material else []
    signed_catalogue = ["--cache", str(cache.resolve())] if cache else []
    with_ports = native + ["--ports", str(ports.resolve())] if ports else []
    release_archive = ["--level202-material", str(material.resolve())] if material else []
    operations = [
        (f"{ROW3}.release_clock", ["--verify", *release_archive]),
        (f"{ROW3}.exchange_clock.interference", with_ports),
        (f"{ROW3}.exchange_clock.lepton_candidate", native + signed_catalogue),
        (f"{ROW3}.local_clock_fringe.observer_readout", []),
        (f"{ROW3}.exchange_clock.field_feedback", native + signed_catalogue),
        (f"{ROW2}.defect_comparison.electron_decision.rest_readout.four_lines", []),
    ]
    environment = os.environ.copy()
    environment.setdefault("OPENBLAS_NUM_THREADS", "1")
    environment.setdefault("VECLIB_MAXIMUM_THREADS", "1")
    for module, options in operations:
        subprocess.run([sys.executable, "-B", "-m", module, *options], cwd=RER,
                       env=environment, check=True)
    if lean:
        proof = HERE.parent / "exchange_clock" / "RepairInterference.lean"
        subprocess.run(["lake", "build", "+Geometry.TimelikeClassForceLaw",
                        "+Geometry.ProperTimeInternalAction", "+Geometry.MassShellKinematics",
                        "+Time.ClockComparison"], cwd=RER / "Lean", check=True)
        subprocess.run(["lake", "env", "lean", str(proof)], cwd=RER / "Lean", check=True)
    print("Row 3 evidence verified. Filing verdict: HOLD.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--material", type=Path)
    parser.add_argument("--ports", type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if bool(args.material) != bool(args.ports) or (args.cache and not args.material):
        parser.error("--material and --ports must be supplied together; --cache requires --material")
    replay(args.material, args.ports, args.cache, args.lean)
