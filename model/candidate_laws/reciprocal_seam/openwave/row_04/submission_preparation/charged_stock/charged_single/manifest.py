"""Bind the package in this folder, the proposal text PR.md beside it and their exact research sources.

From the OPH root, run this script to verify MANIFEST.sha256. --write explicitly
reconstructs it after a review of the changed files. Paths in the manifest are
relative to the OPH root. The manifest itself is excluded; the audit and review
files are included, so they refer to the manifest by path and embed no hash of it.
"""

import argparse
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ROW = ROOT / "model/candidate_laws/reciprocal_seam/openwave/row_04"
TARGET = HERE / "MANIFEST.sha256"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    paths = {p for base in (HERE, ROW / "full_local_state") for p in base.rglob("*")
             if p.is_file() and p != TARGET and p.suffix != ".pyc"}
    paths.add(HERE.parent / "PR.md")
    paths.update(ROW / name for name in ("README.md", "QuietSelector.lean", "QUIET_SELECTOR.md",
                                       "quiet-selector.json", "charged-profile.json"))
    paths.update(ROOT / name for name in (
        "Lean/lean-toolchain",
        "Lean/lake-manifest.json",
        "Lean/EventAlgebra/StrictBirthReaders.lean",
        "model/candidate_laws/reciprocal_seam/SPEC.md",
        "model/candidate_laws/reciprocal_seam/electric.py",
        "model/candidate_laws/contrast_memory_spherical_v1/law.py",
        "model/experiments/joined_seam/replay.py"))
    content = "".join(f"{sha256(p.read_bytes()).hexdigest()}  {p.relative_to(ROOT)}\n"
                      for p in sorted(paths, key=lambda x: str(x.relative_to(ROOT))))
    if args.write:
        TARGET.write_text(content)
        print(f"Wrote the new proposal manifest for {len(paths)} files; historical manifests were not changed.")
    else:
        if TARGET.read_text() != content:
            raise ValueError("Proposal manifest differs; review changed files before explicit reconstruction")
        print(f"Verified all {len(paths)} current proposal and research-source hashes.")


if __name__ == "__main__":
    main()
