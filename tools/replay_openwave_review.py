"""Run a retained OpenWave review script using its original path layout."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]
CANDIDATES = ROOT / "model/candidate_laws"
CACHES = shutil.ignore_patterns("__pycache__", "*.pyc", ".DS_Store", ".pytest_cache")
# These files were added to the separately frozen version of each packet.
LATER_FILES = {
    "plot.py",
    "release/01-registration.patch",
    "release/02-development-reproduction.patch",
    "release/candidate.bundle",
    "release/development-banks.zip",
}


def stage_review(law, workspace):
    for item in ROOT.iterdir():
        if item.name != "openwave":
            (workspace / item.name).symlink_to(item, target_is_directory=item.is_dir())

    candidate = CANDIDATES / law / "openwave"
    review = candidate / "review_packets"
    packet = workspace / "openwave" / law
    if law == "interval_echo":
        frozen = candidate / "submission_preparation"
        shutil.copytree(frozen / "review_09_30_local", packet / "review_09_30_local", ignore=CACHES)
        for row in ("row_09", "row_30"):
            shutil.copytree(frozen / row, packet / row, ignore=CACHES)
            for name in LATER_FILES:
                (packet / row / name).unlink()
    shutil.copytree(review, packet, dirs_exist_ok=True, ignore=CACHES)
    return packet


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("law", choices=("interval_echo", "mamenas_visser"))
    parser.add_argument("script", help="original packet-relative Python script")
    parser.add_argument("arguments", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    forwarded = args.arguments
    if forwarded[:1] == ["--"]:
        forwarded = forwarded[1:]
    with TemporaryDirectory(prefix="openwave-review-") as temporary:
        workspace = Path(temporary).resolve()
        packet = stage_review(args.law, workspace)
        script = (packet / args.script).resolve()
        if not script.is_relative_to(packet) or script.suffix != ".py" or not script.is_file():
            parser.error("script must name a Python file inside the review packet")
        pythonpath = [str(workspace)]
        if os.environ.get("PYTHONPATH"):
            pythonpath.append(os.environ["PYTHONPATH"])
        return subprocess.run(
            [sys.executable, "-B", str(script), *forwarded],
            cwd=workspace,
            env=os.environ | {"PYTHONPATH": os.pathsep.join(pythonpath)},
            check=False,
        ).returncode


if __name__ == "__main__":
    sys.exit(main())
