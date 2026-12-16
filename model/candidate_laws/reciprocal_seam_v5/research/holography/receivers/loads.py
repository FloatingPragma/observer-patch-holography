"""Measure a public comparison that the first versions alone cannot recover."""

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

from .assess import HASH
from .contact_files import receipt
from .stream import HERE, PIN, ROW, digest


def count_paths(stage, rows, n, total, out=None):
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "loads"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(HERE / "loads.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        return json.loads(
            subprocess.check_output(
                [
                    str(exe),
                    str(rows),
                    str(stage),
                    str(n),
                    str(total),
                    *([str(out)] if out is not None else []),
                ],
                text=True,
            )
        )


def compute(rows, stage, out=None):
    total, expected = receipt()
    meta = json.loads((stage / "layout.json").read_text())
    n = rows.stat().st_size // ROW.itemsize
    assert digest(rows) == meta["source"] == HASH
    assert meta["manifest"] == PIN and meta["raw"] == expected
    assert digest(stage / "index.i32") == meta["index"]
    for k in ["neighbors.u32", "electric.i8"]:
        assert digest(stage / k) == expected[k]
    return {
        "manifest_sha256": PIN,
        "inputs": meta,
        "origins": n,
        "counts": count_paths(stage, rows, n, total, out),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("rows", type=Path)
    p.add_argument("stage", type=Path)
    p.add_argument("--out", type=Path, default=HERE / "loads.json")
    a = p.parse_args()
    result = compute(a.rows, a.stage)
    a.out.write_text(json.dumps(result, indent=2) + "\n")
    print(result["counts"])
