"""Verify the local row packages without altering a checkout or contacting OpenWave."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile


HERE = Path(__file__).resolve().parent
RER = HERE.parents[4]
ROWS = (19, 26, 27, 28)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_file(path, expected):
    if not path.is_file() or digest(path) != expected:
        raise ValueError(f"Content differs at {path}")


def check_manifest(directory):
    for line in (directory / "MANIFEST.sha256").read_text().splitlines():
        expected, name = line.split("  ", 1)
        check_file(directory / name, expected)


def checked_path(parent, relative):
    parent = parent.resolve()
    path = (parent / relative).resolve()
    if not path.is_relative_to(parent):
        raise ValueError(f"Path outside package: {relative}")
    return path


def headline(script):
    return subprocess.run(
        [sys.executable, "-I", "-B", str(script)],
        cwd=script.parent,
        stdout=subprocess.PIPE,
        check=True,
        timeout=60,
    ).stdout


def verify_upstream(repository, manifest):
    preview = HERE / "upstream_preview"
    with tempfile.TemporaryDirectory() as tmp:
        env = {**os.environ, "GIT_INDEX_FILE": str(Path(tmp) / "index")}

        def git(*args):
            return subprocess.check_output(
                ["git", "-C", str(repository), *args], env=env
            )

        git("read-tree", manifest["base"])
        for name in ("01-task.patch", "02-reproductions.patch"):
            check_file(preview / name, manifest["patch_sha256"][name])
            git("apply", "--cached", "--check", str(preview / name))
            git("apply", "--cached", str(preview / name))
        if git("write-tree").decode().strip() != manifest["evidence_tree"]:
            raise ValueError("Upstream preview tree differs")
    print("Both patches reproduce the reviewed upstream tree.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--upstream",
        type=Path,
        help="Also apply both patches to a temporary index at the recorded upstream base.",
    )
    parser.add_argument(
        "--require-full",
        action="store_true",
        help="Return status 2 while any complete scientific row remains on HOLD.",
    )
    args = parser.parse_args()
    payload = json.loads((HERE / "PAYLOAD.json").read_text())
    delivery = json.loads((HERE / "DELIVERY.json").read_text())
    check_file(HERE / "PAYLOAD.json", delivery["reviewed_payload_sha256"])
    for name, value in payload["files_sha256"].items():
        check_file(checked_path(RER, name), value)
    for name, value in delivery["review_files_sha256"].items():
        check_file(checked_path(HERE, name), value)
    signed = json.loads((HERE / "review" / "REVIEW.json").read_text())
    if signed["payload_sha256"] != delivery["reviewed_payload_sha256"]:
        raise ValueError("The independent audit is for a different payload.")
    for row in ROWS:
        working = HERE.parent / f"row_{row}" / "submission"
        public = RER / "openwave" / "mamenas_visser" / f"row_{row}"
        check_manifest(working)
        check_manifest(public)
        for line in (working / "SOURCE_FILES.sha256").read_text().splitlines():
            expected, name = line.split("  ", 1)
            check_file(checked_path(RER, name), expected)
        original = headline(working / "headline.py")
        if headline(public / "headline.py") != original:
            raise ValueError(f"Staged replay differs for OW-{row}")
        archive_name = f"packages/OW-{row}.zip"
        archive = HERE / archive_name
        check_file(archive, delivery["archives_sha256"][archive_name])
        with tempfile.TemporaryDirectory() as tmp, zipfile.ZipFile(archive) as zipped:
            folder = Path(tmp)
            for name in zipped.namelist():
                checked_path(folder, name)
            zipped.extractall(folder)
            expanded = folder / f"OW-{row}"
            check_manifest(expanded)
            if headline(expanded / "headline.py") != original:
                raise ValueError(f"Isolated archive replay differs for OW-{row}")
        print(f"OW-{row}: source, staging, isolated download and headline agree.")
    if args.upstream:
        verify_upstream(
            args.upstream,
            json.loads((HERE / "upstream_preview/VERIFICATION.json").read_text()),
        )
    if args.require_full and any(
        r["verdict"] != "SUBMITTABLE" for r in payload["rows"].values()
    ):
        print(
            "HOLD on the complete official criteria. See the signed review.",
            file=sys.stderr,
        )
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
