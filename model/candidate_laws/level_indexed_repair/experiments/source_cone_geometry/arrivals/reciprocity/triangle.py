"""Repeat the three predicted local orders together with native source bits."""

from dataclasses import replace
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from engine import VERSION, Settlement, prepare


def capture():
    a = prepare(level=3, stock=4, placement=1, seed=1477)
    assert VERSION == "level_indexed_repair/0.1"
    sites = [492, 1838, 1026, 2374, 898]
    assert a.active[sites].all()
    mark = np.zeros_like(a.mask)
    mark[sites] = [1, 2, 4, 8, 16]
    out = []
    for mode in ("ordinary", "priority", "hands", "zero"):
        b = prepare(level=3, stock=4, placement=1, seed=31091 if mode == "hands" else 1477,
                    reverse_priority=(mode == "priority"))
        if mode == "zero":
            b.hand[:] = 0
        trial = replace(b, sources=sites, mask=mark.copy())
        bank = Settlement(trial).advance()
        other = Settlement(trial).advance(reverse=True)
        assert bank.settled and other.settled and bank.fingerprint() == other.fingerprint()
        out.append([mode, bank.fingerprint(), [
            [h, b.priority[h].tolist(), bank.words(h)[:93].tobytes().hex()]
            for h in sites[:3]
        ]])
    return {"sources": sites, "runs": out}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--capture"]):
        raise SystemExit("Enable assertions. Use --capture only for new records.")
    output = capture()
    path = HERE / "triangle.json"
    if sys.argv[1:] and not path.exists():
        with path.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(output, f, indent=2)
            f.write("\n")
    assert json.loads(path.read_bytes()) == output
    print([x[1] for x in output["runs"]])
