"""Check the packet offline. --write is for deliberate local re-indexing only."""

import argparse
from hashlib import sha256
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    root = Path(__file__).resolve().parent
    path = root / "MANIFEST.sha256"
    files = sorted(
        x
        for x in root.rglob("*")
        if x.is_file()
        and x != path
        and "__pycache__" not in x.parts
        and x.name != ".DS_Store"
    )
    data = "".join(
        f"{sha256(f.read_bytes()).hexdigest()}  {f.relative_to(root).as_posix()}\n"
        for f in files
    ).encode()
    if p.parse_args().write:
        path.write_bytes(data)
    if path.read_bytes() != data:
        raise SystemExit("Missing, extra, or modified packet files")
    print(len(files), "files verified")


if __name__ == "__main__":
    main()
