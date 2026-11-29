"""Verify frozen growth-history inputs and run fresh-process offline checks."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
ROOT = PARENT.parents[2]


def manifest(directory, name):
    result = {}
    for line in (directory / name).read_text().splitlines():
        digest, path = line.split("  ", 1)
        assert (
            path not in result
            and not Path(path).is_absolute()
            and ".." not in Path(path).parts
        )
        assert sha256((directory / path).read_bytes()).hexdigest() == digest, path
        result[path] = digest
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cold", action="store_true")
    args = cli.parse_args()
    files = manifest(HERE, "MANIFEST.sha256")
    old = manifest(PARENT, "MANIFEST.sha256")
    sources = {}
    for name in ["results.json", "certificate.json"]:
        d = json.loads((HERE / name).read_text())
        for relative, digest in d["sha256"].items():
            assert sha256((ROOT / relative).read_bytes()).hexdigest() == digest, (
                relative
            )
            if relative in sources:
                assert sources[relative] == digest
            sources[relative] = digest
    assert (
        json.loads((HERE / "results.json").read_text())["parent_manifest_sha256"]
        == sha256((PARENT / "MANIFEST.sha256").read_bytes()).hexdigest()
    )
    print(
        "Verified",
        len(files),
        "growth members,",
        len(sources),
        "source bindings and",
        len(old),
        "unchanged owning-package members.",
        flush=True,
    )
    if args.cold:
        environment = {
            **os.environ,
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "PYTHONPATH": str(ROOT / "code") + os.pathsep + str(ROOT),
        }
        for module in ["certify", "study"]:
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    "-m",
                    "cosmology.collective_lensing.growth_history." + module,
                ],
                cwd=ROOT,
                env=environment,
                check=True,
            )
        subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-q", str(HERE)],
            cwd=ROOT,
            env=environment,
            check=True,
        )


if __name__ == "__main__":
    main()
