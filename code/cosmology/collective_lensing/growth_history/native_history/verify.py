"""Verify source bindings and cold native-history replay."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]


def manifest(path):
    members = {}
    for line in path.read_text().splitlines():
        digest, relative = line.split("  ", 1)
        assert relative not in members and not Path(relative).is_absolute()
        assert ".." not in Path(relative).parts
        assert sha256((path.parent / relative).read_bytes()).hexdigest() == digest, (
            relative
        )
        members[relative] = digest
    return members


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cold", action="store_true")
    args = cli.parse_args()
    files = manifest(HERE / "MANIFEST.sha256")
    parents = [
        manifest(HERE.parent / "MANIFEST.sha256"),
        manifest(HERE.parent.parent / "MANIFEST.sha256"),
    ]
    lineage = json.loads((HERE / "lineage.json").read_text())
    for relative, digest in lineage["sha256"].items():
        assert sha256((ROOT / relative).read_bytes()).hexdigest() == digest, relative
    print(
        "Verified",
        len(files),
        "native history members,",
        len(lineage["sha256"]),
        "source bindings and",
        [len(p) for p in parents],
        "unchanged owning members.",
        flush=True,
    )
    environment = {
        **os.environ,
        "OPENBLAS_NUM_THREADS": "1",
        "OMP_NUM_THREADS": "1",
        "PYTHONPATH": str(ROOT / "code") + os.pathsep + str(ROOT),
    }
    modules = ["bind", "checks"]
    if args.cold:
        modules = ["bind", "measure", "acquire", "embedding", "checks"]
    for module in modules:
        subprocess.run(
            [
                sys.executable,
                "-B",
                "-m",
                "cosmology.collective_lensing.growth_history.native_history." + module,
            ],
            cwd=ROOT,
            env=environment,
            check=True,
        )


if __name__ == "__main__":
    main()
