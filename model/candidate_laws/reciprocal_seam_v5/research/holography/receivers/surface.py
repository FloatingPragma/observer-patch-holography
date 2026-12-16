"""Replay all seven predicted first counts and ports, withholding the interior."""

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from .assess import HASH
from .contact_files import receipt
from .stream import HERE, PANEL, PIN, ROW, digest

PLAN = "0f9ca1266169641e9e0667b7c541cfe23c2f26a7df0b81adc86aac0e8275d45d"


def compute(p, root, width=None):
    n, expected = receipt()
    meta = json.loads((root / "layout.json").read_text())
    assert digest(HERE / "SURFACE_PLAN.md") == PLAN
    assert meta["manifest"] == PIN and meta["source"] == HASH and digest(p) == HASH
    assert meta["raw"] == expected and digest(root / "index.i32") == meta["index"]
    for name in ("neighbors.u32", "electric.i8"):
        assert digest(root / name) == expected[name]
    data = np.memmap(p, dtype=ROW, mode="r")
    offsets = data["k"].searchsorted(PANEL)
    assert np.array_equal(data["k"][offsets], PANEL)
    with tempfile.TemporaryDirectory() as tmp:
        kernel = "surface" if width is None else "collar"
        exe = Path(tmp) / kernel
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(HERE / f"{kernel}.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        answer = subprocess.check_output(
            [
                str(exe),
                str(p),
                str(root),
                str(len(data)),
                str(n),
                "all" if width is None else str(width),
                *map(str, offsets),
            ],
            text=True,
        )
    result = json.loads(answer)
    assert len(result["panels"]) == len(PANEL)
    if width is None:
        assert result["inner_edges"] == 201848905
    else:
        assert result["layers"][0] == len(data) and len(result["layers"]) == width + 1
    return {
        "manifest_sha256": PIN,
        "inputs": meta,
        "receivers": list(PANEL),
        "plan": PLAN if width is None else "follow-up without boundary arrivals",
        "results": result,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "surface.json")
    parser.add_argument("--collar", type=int)
    a = parser.parse_args()
    if a.collar is not None and a.out == HERE / "surface.json":
        a.out = HERE / "collar.json"
    out = compute(a.scratch, a.folder, a.collar)
    a.out.write_text(json.dumps(out, indent=2) + "\n")
