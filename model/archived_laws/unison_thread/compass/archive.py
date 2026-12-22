"""Generate the new bookings and read the common prefix on the two verified copies."""

import json
from pathlib import Path
import sys
import numpy as np
from ..passage import settle

HERE = Path(__file__).parent
ROOT = HERE / "view"
BOOK = (
    [(3, i) for i in range(1573001, 1573004)]
    + [(2, i) for i in range(1572001, 1572009)],
    HERE / "PLAN.md",
)
digest = settle.digest


def cases():
    return settle.cases(ROOT, BOOK)


def inputs(key):
    item = cases()[key]
    hashes = json.loads((ROOT / "hashes.json").read_bytes())
    for name in ("manifest.json", key + ".npz"):
        if digest(ROOT / name) != hashes[name]:
            raise ValueError("unexpected archive")
    with np.load(ROOT / (key + ".npz")) as src:
        info = json.loads(src["head"].tobytes())
        tape = {k: src[k] for k in ("lab", "lo", "hi")}
    if "seed" in info or info["passes"] != min(settle.END, item["writes"]):
        raise ValueError("wrong delivery")
    return info, tape


def answers(key):
    return settle.read(key, ROOT, BOOK)[2]


if __name__ == "__main__":
    if sys.argv[1] == "run":
        settle.generate(Path(sys.argv[2]), Path(sys.argv[3]), BOOK)
    elif sys.argv[1] == "export":
        settle.export(Path(sys.argv[2]), Path(sys.argv[3]), BOOK)
    else:
        raise ValueError("run or export")
