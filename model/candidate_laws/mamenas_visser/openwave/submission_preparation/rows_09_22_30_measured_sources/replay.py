"""Recheck the exact measured-source studies using their original acquisition programs."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
OW = Path("model/candidate_laws/mamenas_visser/openwave")
PREFIX = ".".join(OW.parts)
CASES = ("row_09/closed_impulse", "row_09/frequency_cone", "row_22/anchored_colour", "row_30/sector_fringe")
ENV = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
           PYTHONDONTWRITEBYTECODE="1")


def verify_rows(path, root):
    count = 0
    for line in path.read_text().splitlines():
        expected, name = line.split("  ", 1)
        location = root / name
        if Path(name).is_absolute() or ".." in Path(name).parts:
            raise ValueError("unexpected receipt path")
        if hashlib.sha256(location.read_bytes()).hexdigest() != expected:
            raise SystemExit(f"source or receipt mismatch: {name}")
        count += 1
    if not count:
        raise SystemExit("empty receipt")
    print(f"Verified {count} files in {path.name}.", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=HERE.parents[5], help="restored research repository root")
    p.add_argument("--hashes-only", action="store_true")
    p.add_argument("--repo-checks", action="store_true", help="also run integrated reports, law tests and Lean")
    args = p.parse_args()
    root = args.source.resolve()
    verify_rows(HERE/"SCIENCE.sha256", root)
    # The outer transfer receipt and MANIFEST live alongside the incremental bundle.
    if (HERE/"MANIFEST.sha256").is_file():
        verify_rows(HERE/"MANIFEST.sha256", HERE)
    if args.hashes_only:
        return
    def run(cmd, cwd=root):
        print("+", " ".join(map(str, cmd)), flush=True)
        subprocess.run(list(map(str,cmd)), cwd=cwd, check=True, env=ENV)
    py = [sys.executable, "-B", "-W", "error"]
    for module, extra in (("row_09.closed_impulse", []), ("row_09.closed_impulse.twist", []),
                          ("row_09.frequency_cone", ["--check"]), ("row_22.anchored_colour.measure", []),
                          ("row_22.anchored_colour.verify", []), ("row_30.sector_fringe", ["--check"])):
        run([*py, "-m", PREFIX+"."+module, *extra])
    tests = [OW/x for x in CASES]
    if args.repo_checks:
        run([*py, "-m", "model", "evaluate", "--check"])
        run([*py, "tools/check_private_links.py"])
        run([*py, "tools/check_docs_policy.py"])
        for proof in (OW/"row_09/closed_impulse/Impulse.lean", OW/"row_09/frequency_cone/FrequencyCone.lean",
                      Path("Lean/Screen/EndpointGroundWork.lean"), OW/"row_30/sector_fringe/SectorFringe.lean"):
            run(["lake","env","lean","-j1","-DwarningAsError=true",root/proof], root/"Lean")
        tests = [OW, Path("openwave/mamenas_visser"), Path("model/evaluation")]
    run([*py, "-m", "pytest", "-q", "-p", "no:cacheprovider", *tests])


if __name__ == "__main__":
    main()
