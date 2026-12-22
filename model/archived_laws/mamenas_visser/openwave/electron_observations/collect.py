"""Collect and verify the local science kits, findings and current row downloads."""

import argparse
import io
import json
from pathlib import Path
from zipfile import ZipFile

from model.candidate_laws.mamenas_visser.openwave.electron_followup import science

HERE = Path(__file__).resolve().parent
RER = HERE.parents[4]
PREFIX = HERE.relative_to(RER).as_posix()


def include(files, path, checksum=None):
    data = path.read_bytes()
    if checksum and science.hash_bytes(data) != checksum:
        raise ValueError(f"Changed member: {path}")
    files[path.relative_to(RER).as_posix()] = data


def contents():
    files = {}
    for path in HERE.rglob("*"):
        parts = path.relative_to(HERE).parts
        if (
            path.is_file()
            and path != HERE / "BUNDLE.zip"
            and all(not p.startswith(".") and p != "__pycache__" for p in parts)
        ):
            include(files, path)
    for name in (
        "SCIENCE.bundle",
        "SCIENCE.json",
        "verify_science.py",
        "UPSTREAM.json",
        "PIN.md",
    ):
        include(files, HERE.parent / "electron_submission" / name)
    for older in ("electron_closure", "electron_followup"):
        for name in ("SCIENCE.zip", "SCIENCE.json", "DELIVERY.json", "RECOVER.md"):
            include(files, HERE.parent / older / name)
    for name in (
        "docs/OPENWAVE_SUBMISSION_GUIDELINES.md",
        "model/evaluation/openwave_criteria.json",
    ):
        include(files, RER / name)
    index = json.loads((HERE / "SCIENCE.json").read_bytes())
    delivery = json.loads((HERE / "DELIVERY.json").read_bytes())
    prefixes = tuple(
        (HERE.parent / k).relative_to(RER).as_posix() + "/" for k in index["studies"]
    )
    for name, checksum in index["files_sha256"].items():
        if name.startswith(prefixes):
            include(files, RER / name, checksum)
    links = []
    for row, detail in delivery["rows"].items():
        path = RER / detail["archive"]
        include(files, path, detail["sha256"])
        include(files, path.parent / "README.md")
        links.append(f"- [{row}]({detail['archive']})")
    files["README.md"] = (
        "# Mamenas–Visser electron measurements\n\n"
        "OW-01–03 are partial, OW-04 is demonstrated on its finite free releases, and OW-05–07 are open. "
        "The source-matched measurements and the remaining criteria are documented together. "
        f"[Report]({PREFIX}/README.md) · [Independent decisions]({PREFIX}/REVIEW.md) · [Reproduce]({PREFIX}/RECOVER.md)\n\n"
        + "\n".join(links)
        + "\n"
    ).encode()
    files["MANIFEST.sha256"] = "".join(
        f"{science.hash_bytes(b)}  {n}\n" for n, b in sorted(files.items())
    ).encode()
    return files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--copy-to", type=Path)
    args = parser.parse_args()
    files = contents()
    blob = science.archive_bytes(files)
    target = HERE / "BUNDLE.zip"
    if args.write:
        science.save(target, blob)
    if blob != target.read_bytes():
        raise ValueError("The local bundle differs from its inputs")
    with ZipFile(io.BytesIO(blob)) as archive:
        if set(archive.namelist()) != set(files) or any(
            archive.read(n) != b for n, b in files.items()
        ):
            raise ValueError("Portable bundle failed member verification")
    digest = science.hash_bytes(blob)
    if args.copy_to:
        if not args.copy_to.is_dir():
            raise ValueError("External destination is unavailable")
        path = (
            args.copy_to
            / f"mamenas-visser-openwave-electron-observations-20261129-{digest[:14]}.zip"
        )
        if not path.exists():
            with path.open("xb") as handle:
                handle.write(blob)
        if science.hash_bytes(path.read_bytes()) != digest:
            raise ValueError("USB read-back differs from the local archive")
        print(path)
    print(f"{len(files)} members, {len(blob)} bytes, SHA-256 {digest}")


if __name__ == "__main__":
    main()
