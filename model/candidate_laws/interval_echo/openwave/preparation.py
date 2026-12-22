"""Verify and replay the frozen Interval Echo submission preparation workspace."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[3]
PACKET = HERE / "submission_preparation"
MANIFEST = HERE / "SUBMISSION_PREPARATION.json"


def verify():
    manifest = json.loads(MANIFEST.read_text())
    if manifest["schema"] != 1 or manifest["law"] != "interval_echo":
        raise ValueError("Expected the Interval Echo preparation manifest")
    expected = manifest["files"]
    observed = {
        path.relative_to(PACKET).as_posix()
        for path in PACKET.rglob("*")
        if path.is_file() and "__pycache__" not in path.parts
        and path.suffix != ".pyc" and path.name != ".DS_Store"
    }
    if observed != set(expected):
        raise ValueError(f"Preparation inventory differs: {sorted(observed ^ set(expected))}")
    for name, record in expected.items():
        path = (PACKET / name).resolve()
        if not path.is_relative_to(PACKET) or not path.is_file():
            raise ValueError(f"Invalid preparation path: {name}")
        data = path.read_bytes()
        if len(data) != record["bytes"] or sha256(data).hexdigest() != record["sha256"]:
            raise ValueError(f"Preparation bytes differ: {name}")
    print(f"Interval Echo: verified {len(expected)} preparation files.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", metavar="SCRIPT", help="Packet-relative Python script to replay")
    parser.add_argument("arguments", nargs=argparse.REMAINDER, help="Script arguments after --")
    args = parser.parse_args()
    verify()
    if not args.run:
        if args.arguments:
            parser.error("Script arguments require --run")
        return 0
    script = (PACKET / args.run).resolve()
    if not script.is_relative_to(PACKET) or script.suffix != ".py" or not script.is_file():
        parser.error("--run must name a Python file inside the preparation packet")
    forwarded = args.arguments
    if forwarded[:1] == ["--"]:
        forwarded = forwarded[1:]
    # Frozen scripts and documents use the original sibling checkout layout.
    # Copies keep generated receipts and caches outside the evidence directory.
    with TemporaryDirectory(prefix="interval-echo-preparation-") as temporary:
        workspace = Path(temporary)
        staged = workspace / "openwave"
        shutil.copytree(PACKET, staged, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
        (workspace / "reverse-engineering-reality").symlink_to(REPOSITORY, target_is_directory=True)
        return subprocess.run(
            [sys.executable, "-B", str(staged / script.relative_to(PACKET)), *forwarded],
            cwd=workspace,
            check=False,
        ).returncode


if __name__ == "__main__":
    sys.exit(main())
