"""Collect the complete transport review and verify its optional USB copy."""

import argparse
import io
import json
from pathlib import Path
from zipfile import ZipFile

from model.candidate_laws.mamenas_visser.openwave.electron_followup import science
from model.candidate_laws.mamenas_visser.openwave.electron_observations.collect import (
    include,
)

HERE = Path(__file__).resolve().parent
RER = HERE.parents[4]
PREFIX = HERE.relative_to(RER).as_posix()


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
    include(
        files,
        HERE.parent / "electron_observations/BUNDLE.zip",
        "d85511d79454f10cec23ea333980e187ad33b3a603c75013081bc0f7293377dd",
    )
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
    for detail in delivery["rows"].values():
        path = RER / detail["archive"]
        include(files, path, detail["sha256"])
        include(files, path.parent / "README.md")
    files["README.md"] = (
        "# Mamenas–Visser electron transport measurements\n\n"
        "OW-01–03 are Partial, OW-04 is Demonstrated for finite free persistence, "
        "and OW-05–07 are Open. Six new studies preserve both observers' records and controls. "
        f"[Report]({PREFIX}/README.md) · [Independent findings]({PREFIX}/REVIEW.md) "
        f"· [Reproduction]({PREFIX}/RECOVER.md) · [Seven individual packets]({PREFIX}/DELIVERY.json)\n"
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
        raise ValueError("Local bundle differs from its checked source")
    with ZipFile(io.BytesIO(blob)) as archive:
        if set(archive.namelist()) != set(files) or any(
            archive.read(n) != b for n, b in files.items()
        ):
            raise ValueError("Portable bundle failed member verification")
    digest = science.hash_bytes(blob)
    if args.copy_to:
        if not args.copy_to.is_dir():
            raise ValueError(f"External destination is unavailable {args.copy_to}")
        path = (
            args.copy_to
            / f"mamenas-visser-openwave-electron-transport-20261129-{digest[:14]}.zip"
        )
        if not path.exists():
            with path.open("xb") as handle:
                handle.write(blob)
        if science.hash_bytes(path.read_bytes()) != digest:
            raise ValueError("USB copy failed read-back")
        print(path)
    print(f"{len(files)} members, {len(blob)} bytes, SHA-256 {digest}")


if __name__ == "__main__":
    main()
