"""Check the historical packet locations and, optionally, the original Git tree."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
PIN = "0ad6dc968e7ac3d6b3dc486d33a6a3fa159b1dd5"
INVENTORY = "6e740cb5587bd4a85ea655230fc57563c0d10f42cbb0768add2e76493c0bc174"


def check(condition, error):
    if not condition:
        raise SystemExit(error)


def source_tree(paths):
    """Include every packet except the two index files and the active flight."""

    def git(*args, data=None):
        return subprocess.check_output(["git", *args], cwd=ROOT, input=data)

    tree = git("ls-tree", "-r", PIN, "--", "openwave").decode().splitlines()
    skip = {
        "openwave/" + p for p in ("AGENTS.md", "README.md", "4/PR.md", "4/README.md")
    }
    expected = {}
    for row in tree:
        metadata, path = row.split("\t")
        if path in skip or path.startswith("openwave/4/flight/"):
            continue
        mode, kind, oid = metadata.split()
        check((mode, kind) == ("100644", "blob"), path)
        expected[path] = oid
    check(paths == expected.keys(), "Different source path list")
    data = "".join(oid + "\n" for oid in expected.values()).encode()
    raw = git("cat-file", "--batch", data=data)
    i = 0
    for path, oid in expected.items():
        j = raw.index(b"\n", i)
        key, kind, count = raw[i:j].decode().split()
        check((key, kind) == (oid, "blob"), path)
        i = j + 1 + int(count)
        yield path, raw[j + 1 : i]
        check(raw[i : i + 1] == b"\n", path)
        i += 1
    check(i == len(raw), "Unexpected trailing Git output")


def verify(source):
    raw = (HERE / "ARCHIVE.json").read_bytes()
    check(sha256(raw).hexdigest() == INVENTORY, "Historical inventory differs")
    data = json.loads(raw)
    rows = data["entries"]
    check(data["source_commit"] == PIN and len(rows) == 348, "Wrong source or count")
    by_source = {row["source"]: row for row in rows}
    targets = {ROOT / row["archive"] for row in rows}
    check(len(by_source) == len(targets) == len(rows), "Duplicate path")
    folders = set()
    for row in rows:
        path = ROOT / row["archive"]
        check(path.resolve() == path and path.is_file(), str(path))
        body = path.read_bytes()
        check(
            len(body) == row["bytes"] and sha256(body).hexdigest() == row["sha256"],
            str(path),
        )
        parts = path.parts
        folders.add(Path(*parts[: parts.index("submission_preparation") + 2]))
    files = {
        p
        for folder in folders
        for p in folder.rglob("*")
        if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc"
    }
    check(files == targets, f"Unexpected file set: {sorted(files ^ targets)}")
    if source:
        for name, original in source_tree(by_source.keys()):
            check((ROOT / by_source[name]["archive"]).read_bytes() == original, name)
    print(
        f"Verified {len(rows)} files in {len(folders)} archives"
        + (f" against {PIN}" if source else " against the path and SHA-256 inventory")
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source",
        action="store_true",
        help="also read the original Git objects locally",
    )
    verify(parser.parse_args().source)
