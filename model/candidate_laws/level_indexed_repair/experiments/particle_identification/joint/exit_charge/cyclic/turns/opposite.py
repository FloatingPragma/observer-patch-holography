"""Acquire the nine offset controls. Explore by the first terminal panel alone."""

import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "three.py"))
panel = run_path(str(HERE / "three_read.py"))["panel"]


def explore(mesh, mount, offsets):
    trials = {}
    view = json.loads(json.dumps(mount))

    def ask(word):
        case = LAB["run"](mesh, mount, word, False, offsets)
        assert trials.setdefault(word, case) == case
        return panel(view, {str(k): v for k, v in case["books"].items()}, 0)

    for i in range(11):
        ask("B"*i)
    queue = [""]
    seen = {ask("")}
    for prefix in queue:
        for c in "AB":
            word = prefix+c
            x = ask(word)
            if x not in seen:
                seen.add(x)
                queue.append(word)
                assert len(queue) <= 120
    return trials


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    mesh, mount = LAB["build"](opposite=True)
    offsets = {}
    for a, b in product(range(3), repeat=2):
        tag = f"{a}{b}"
        offsets[tag] = explore(mesh, mount, (a, b))
        print(tag, len(offsets[tag]), flush=True)
    raw = json.dumps(dict(mount=mount, offsets=offsets),
                     sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "opposite.json.gz"
    if sys.argv[1:] and not file.exists():
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("All nine couplings reproduced on a complete Level 2 sphere.")
