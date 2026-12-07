"""Compile checksum-verified, research-only OpenWave packets at one Git commit."""

import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parents[5]
OW = Path("model/candidate_laws/reciprocal_seam/openwave")
REPOSITORY = "https://github.com/FloatingPragma/observer-patch-holography"
PAPER = "paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf"


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def compile_row(row, commit, output):
    draft = OW / f"row_{row}/submission_preparation"
    manifest = (draft / "EVIDENCE.sha256").as_posix()

    def at_pin(path):
        return git("show", f"{commit}:{path}")

    files = {manifest: at_pin(manifest)}
    for line in files[manifest].decode().splitlines():
        digest, name = line.split("  ", 1)
        contents = at_pin(name)
        if sha256(contents).hexdigest() != digest:
            raise ValueError(f"OW-{row} checksum mismatch for {name} at {commit}")
        files[name] = contents
    name = (draft / "PR_DRAFT.md").as_posix()
    files[name] = at_pin(name)
    files["README.txt"] = (
        f"OW-{row} | Reciprocal Seam research packet | 20261203-electric-seams-v1\n\n"
        f"Start with {name}. It identifies the named observers, preparations, "
        "results, controls, theorem domain and standing under the official criterion.\n"
        f"Source and dependencies: {REPOSITORY}/tree/{commit}\n"
        f"Gravity paper: {REPOSITORY}/blob/{commit}/{PAPER}\n"
        f"Browsable packet: {REPOSITORY}/blob/{commit}/{name}\n"
        "To rerun, check out that commit and follow the commands in the linked "
        "experiment records. The full slice and Collider runtime have separate "
        "download instructions in the source checkout. To verify the files "
        "included here, extract the archive and run LC_ALL=C shasum -a 256 -c SHA256SUMS "
        "from the extraction directory.\n"
    ).encode()
    files["SHA256SUMS"] = "".join(
        f"{sha256(data).hexdigest()}  {name}\n" for name, data in sorted(files.items())
    ).encode()
    path = output / f"ow-{row}-research.zip"
    with ZipFile(path, "w") as archive:
        for name, data in sorted(files.items()):
            info = ZipInfo(name)
            info.external_attr = 0o100644 << 16
            archive.writestr(info, data, compress_type=ZIP_DEFLATED)
    print(f"OW-{row}: {len(files)} files, {path.stat().st_size:,} bytes, {path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--commit", default="HEAD")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--row", type=int, choices=(19, 26, 27), help="compile only this row")
    args = parser.parse_args()
    commit = git("rev-parse", "--verify", f"{args.commit}^{{commit}}").decode().strip()
    args.output.mkdir(parents=True, exist_ok=True)
    rows = (19, 26, 27) if args.row is None else (args.row,)
    for row in rows:
        compile_row(row, commit, args.output)
