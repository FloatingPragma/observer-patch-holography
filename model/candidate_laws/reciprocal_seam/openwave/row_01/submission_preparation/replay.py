"""Check the deposited Row 1 controls and optionally reauthenticate the archive."""

import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
RER = HERE.parents[5]
ROW = "model.candidate_laws.reciprocal_seam.openwave.row_01"


def replay(material, lean):
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        expected, name = line.split("  ", 1)
        if sha256((RER / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Checksum changed: {name}")
    archive = ["--material", str(material.resolve())] if material else []
    for module, args in (("charge_sector", archive), ("lepton_cut", archive),
                         ("primary_charge_transport", ["--verify"]),
                         ("fragmentation.measure", ["--verify", *archive])):
        subprocess.run([sys.executable, "-B", "-m", f"{ROW}.{module}", *args], cwd=RER, check=True)
    if lean:
        names = ["ChargeSector.lean", "PrimaryChargeTransport.lean", "closed_cut/ClosedCut.lean",
                 "seam_field/SeamField.lean", "fragmentation/Fragmentation.lean"]
        for name in names:
            subprocess.run(["lake", "env", "lean", "-DwarningAsError=true",
                            str(HERE.parent / name)], cwd=RER / "Lean", check=True)
    print("Row 1 evidence replayed. Filing verdict: HOLD.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--material", type=Path)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    replay(args.material, args.lean)
