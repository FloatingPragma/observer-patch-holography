"""Test eight equally funded openings and a common operation."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys
import json

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
# Offsets in matched exchanges, in apparatus order A,B,C,D.
PHASES = {
    "X+": (0, 2, 0, 6),
    "Y-": (0, 2, 6, 0),
    "X-": (0, 2, 4, 2),
    "Y+": (0, 2, 2, 4),
    "Z++": (0, 0, 2, 2),
    "Z+-": (0, 0, 6, 6),
    "Z-+": (0, 4, 2, 6),
    "Z--": (0, 4, 6, 2),
}


def measure(level, side):
    bare, ids = A["setup"](level, side, False, False)
    rows = {}
    for name, angles in PHASES.items():
        stock = bare.stock.copy()
        for i, r in enumerate(angles):
            u, v = ids[2 + 2 * i : 4 + 2 * i]
            outer = (r // 2 + 2) % 4
            stock[u] += 4 - outer
            stock[v] += outer
        assert stock.sum() == 2074
        a = replace(bare, stock=stock)
        for w in ("1111", "0000"):
            answer = A["run"](a, ids, w, False)
            assert answer == A["run"](a, ids, w, True)
            rows[name + w] = dict(stock=stock[ids].tolist(), **answer)
    return dict(level=level, side=side, ids=ids, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Keep assertions. --record writes a new archive.")
    tests = []
    for level in (2, 202):
        for side in (1, 2):
            tests.append(measure(level, side))
            print(level, side, len(tests[-1]["rows"]), flush=True)
    raw = json.dumps(tests, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "poles.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(sha256(raw).hexdigest(), flush=True)
