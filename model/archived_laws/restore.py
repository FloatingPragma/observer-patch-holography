"""Verify archived repair laws and optionally restore their original file layout."""

import argparse
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
import tarfile

ROOT = Path(__file__).resolve().parent


def check(name, entry, into=None):
    seen = set()
    for part in entry["parts"]:
        path = ROOT / name / part["file"]
        if path.parent != ROOT / name or path.suffix != ".tgz":
            raise ValueError(f"Unexpected part {path}")
        with path.open("rb") as stream:
            digest = sha256()
            for block in iter(lambda: stream.read(1048576), b""):
                digest.update(block)
            if stream.tell() != part["bytes"] or digest.hexdigest() != part["sha256"]:
                raise ValueError(f"Invalid size or SHA-256 for {path}")
            stream.seek(0)
            with tarfile.open(fileobj=stream, mode="r|gz") as package:
                for member in package:
                    key = PurePosixPath(member.name)
                    valid = (
                        member.isfile()
                        and key.parts[:3] == ("model", "candidate_laws", name)
                        and len(key.parts) > 3
                        and ".." not in key.parts
                        and "\\" not in member.name
                        and key not in seen
                        and member.mode in (0o644, 0o755)
                    )
                    if not valid:
                        raise ValueError(f"Unexpected archive member {member.name!r}")
                    seen.add(key)
                    if into is not None:
                        target = into.joinpath(*key.parts)
                        target.parent.mkdir(parents=True, exist_ok=True)
                        with target.open("xb") as output:
                            source = package.extractfile(member)
                            for block in iter(lambda: source.read(1048576), b""):
                                output.write(block)
                        target.chmod(member.mode)
    if len(seen) != entry["files"]:
        raise ValueError(f"Wrong file count in {name}")
    return len(seen)


def main():
    entries = json.loads((ROOT / "manifest.json").read_text())["laws"]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("law", nargs="?", choices=sorted(entries))
    parser.add_argument("--into", type=Path, help="extract to a new directory")
    args = parser.parse_args()
    if args.into is not None:
        args.into.mkdir(parents=True, exist_ok=False)
    names = [args.law] if args.law else sorted(entries)
    count = sum(check(name, entries[name], args.into) for name in names)
    print(f"Verified {count} files in {len(names)} entries")


if __name__ == "__main__":
    main()
