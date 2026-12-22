"""Verify the research packet in the OPH repository containing this script."""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
OW = Path("model/candidate_laws/mamenas_visser/openwave")
PREFIX = ".".join(OW.parts)
ENV = {**os.environ, "OPENBLAS_NUM_THREADS":"1", "VECLIB_MAXIMUM_THREADS":"1",
       "OMP_NUM_THREADS":"1", "PYTHONDONTWRITEBYTECODE":"1", "PYTHONHASHSEED":"0"}
SCIENCE = (
    ("row_09.physical_decay", "--check"),
    ("row_09.emission_flight", "--check"),
    ("row_09.emission_flight.terminal_energy", "--check"),
    ("row_22.native_separation", "--check"),
    ("row_22.native_separation.walls",),
    ("row_30.native_record", "--check"),
)
STUDIES = (OW/"row_09/physical_decay", OW/"row_09/emission_flight",
           OW/"row_22/native_separation", OW/"row_30/native_record")
LEAN = ("row_09/physical_decay/PhysicalDecay.lean","row_09/emission_flight/FlightRecords.lean",
        "row_22/native_separation/StaticColour.lean","row_30/native_record/NativeReturn.lean")


def digest(path):
    with path.open("rb") as data:
        return hashlib.file_digest(data, "sha256").hexdigest()


def manifest():
    rows = (HERE/"MANIFEST.sha256").read_text().splitlines()
    seen = set()
    for line in rows:
        expected, name = line.split("  ",1)
        file = ROOT/name
        if file.resolve().is_relative_to(ROOT) and name not in seen and digest(file) == expected:
            seen.add(name)
        else:
            raise ValueError(f"Invalid or duplicate packet entry: {name}")
    print(f"Verified {len(rows)} packet and source hashes", flush=True)


def execute(args, folder=ROOT):
    start = time.perf_counter()
    command = [str(x) for x in args]
    print("+", " ".join(command), flush=True)
    subprocess.run(command, cwd=folder, env=ENV, check=True)
    print(f"  {time.perf_counter()-start:.2f} s", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--hashes-only", action="store_true")
    mode.add_argument("--repo-checks", action="store_true",
                      help="also check the three generated reports, complete law suite and four new Lean files plus the phase-shell theorem")
    args = parser.parse_args()
    manifest()
    if args.hashes_only:
        return
    py = [sys.executable, "-B", "-W", "error"]
    for script in sorted((HERE/"scripts").glob("*.py")):
        execute([*py, "-I", script])
    for module, *options in SCIENCE:
        execute([*py, "-m", f"{PREFIX}.{module}", *options])
    for script in (STUDIES[0]/"verify.py",STUDIES[2]/"verify.py"):
        execute([*py, "-I", script])
    if args.repo_checks:
        for name, expected in json.loads((HERE/"INTEGRATION.json").read_bytes())["files"].items():
            if digest(ROOT/name) != expected:
                raise ValueError(f"The integrated release tree differs at {name}")
        for command in (["-m","model","evaluate","--check"], ["tools/check_private_links.py"],
                        ["tools/check_docs_policy.py"]):
            execute([*py, *command])
        tests = [OW,"openwave/mamenas_visser"]
        execute(["lake","env","lean","-j1","-DwarningAsError=true",
                 "Screen/OPHScreen/ClockedMatterWaveRecords.lean"], ROOT/"Lean")
        for name in LEAN:
            execute(["lake","env","lean","-j1","-DwarningAsError=true",Path("..")/OW/name], ROOT/"Lean")
    else:
        tests = STUDIES
    execute([sys.executable, "-B","-m","pytest","-q","-p","no:cacheprovider",*tests])


if __name__ == "__main__":
    main()
