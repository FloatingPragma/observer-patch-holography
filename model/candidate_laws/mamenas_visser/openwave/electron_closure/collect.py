"""Collect the seven verified packets and their scientific recovery kits in one portable archive."""

import argparse
from hashlib import sha256
import io
import json
from pathlib import Path
from zipfile import ZipFile

from model.candidate_laws.mamenas_visser.openwave.electron_followup.science import (
    archive_bytes,
    save,
)


HERE = Path(__file__).resolve().parent
RER = HERE.parents[4]


def digest(data):
    return sha256(data).hexdigest()


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--copy-to", type=Path, metavar="DIRECTORY")
    args = cli.parse_args()
    delivery = json.loads((HERE / "DELIVERY.json").read_bytes())
    source = json.loads((HERE / "SCIENCE.json").read_bytes())
    files = {}
    paths = [
        p
        for p in HERE.rglob("*")
        if p.is_file()
        and not any(
            part.startswith(".") or part == "__pycache__"
            for part in p.relative_to(HERE).parts
        )
        and p.name != "BUNDLE.zip"
    ]
    paths += [
        HERE.parent / "electron_followup" / s
        for s in ("SCIENCE.zip", "SCIENCE.json", "RECOVER.md", "DELIVERY.json")
    ]
    paths.append(RER / "docs/OPENWAVE_SUBMISSION_GUIDELINES.md")
    for study in source["studies"]:
        subdir = (HERE.parent / study).relative_to(RER)
        for name, checksum in source["files_sha256"].items():
            p = RER / name
            if Path(name).is_relative_to(subdir):
                if digest(p.read_bytes()) != checksum:
                    raise ValueError(f"Scientific input changed: {name}")
                paths.append(p)
    for row, info in delivery["rows"].items():
        p = RER / info["archive"]
        if digest(p.read_bytes()) != info["sha256"]:
            raise ValueError(f"Changed row archive: {row}")
        paths += [p, p.parent / "README.md"]
    for p in paths:
        files[p.relative_to(RER).as_posix()] = p.read_bytes()
    root = HERE.relative_to(RER).as_posix()
    rows = "\n".join(f"- [{k}]({v['archive']})" for k, v in delivery["rows"].items())
    files["README.md"] = (
        f"# Mamenas–Visser electron review\n\nThe seven locally reviewed full-credit decisions are HOLD. OW-04 is demonstrated on specified finite releases. OW-01–03 are partial and OW-05–07 are open.\n\n[Measurements and scope]({root}/README.md) · [Verified recovery]({root}/VERIFICATION.md) · [Independent scientific reviews]({root}/REVIEW.md)\n\n## Row packets\n\n{rows}\n\nExtract a row ZIP and run `python3 -I -B headline.py` in its OW-XX directory. The two common scientific ZIPs reproduce the current and previous acquisitions. [Clean recovery]({root}/RECOVER.md)\n"
    ).encode()
    files["MANIFEST.sha256"] = "".join(
        f"{digest(b)}  {n}\n" for n, b in sorted(files.items())
    ).encode()
    data = archive_bytes(files)
    target = HERE / "BUNDLE.zip"
    if args.write:
        save(target, data)
    if data != target.read_bytes():
        raise ValueError("Collected edition differs from the local bundle")
    with ZipFile(io.BytesIO(data)) as archive:
        if archive.testzip() is not None or set(archive.namelist()) != set(files):
            raise ValueError("Collected archive failed its member check")
    if args.copy_to:
        if not args.copy_to.is_dir():
            raise ValueError("Backup destination is unavailable")
        copy = (
            args.copy_to
            / f"mamenas-visser-openwave-electron-closure-20261129-{digest(data)[:14]}.zip"
        )
        if not copy.is_file():
            with copy.open("xb") as output:
                output.write(data)
        if digest(copy.read_bytes()) != digest(data):
            raise ValueError("External copy differs")
        print(copy)
    print(f"{len(files)} members, {len(data)} bytes, SHA-256 {digest(data)}")


if __name__ == "__main__":
    main()
