"""Check frozen source bindings and optionally replay the package from fresh processes."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cold", action="store_true")
    args = parser.parse_args()
    entries = {}
    for line in (HERE / "MANIFEST.sha256").read_text().splitlines():
        digest, name = line.split("  ", 1)
        assert (
            name not in entries
            and not Path(name).is_absolute()
            and ".." not in Path(name).parts
        )
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
        entries[name] = digest
    source_bindings = {}
    for name in [
        "results.json",
        "shared_witness.json",
        "witness_records.json",
        "convergence.json",
    ]:
        for relative, digest in json.loads((HERE / name).read_text())["sha256"].items():
            assert sha256((ROOT / relative).read_bytes()).hexdigest() == digest, (
                relative
            )
            if relative in source_bindings:
                assert source_bindings[relative] == digest
            source_bindings[relative] = digest
    print(
        "Verified",
        len(entries),
        "package members and",
        len(source_bindings),
        "research source bindings.",
        flush=True,
    )
    if args.cold:
        environment = {
            **os.environ,
            "PYTHONPATH": str(ROOT / "code") + os.pathsep + str(ROOT),
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
        }
        for module in [
            "measure",
            "shared_witness",
            "acquire_witness",
            "convergence",
            "fetch",
        ]:
            subprocess.run(
                [sys.executable, "-B", "-m", "cosmology.collective_lensing." + module],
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
