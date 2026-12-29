"""Acquire the held phase imitations on both physical collars."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "b_probe.py"))
LAB, DRIVE = BASE["LAB"], BASE["DRIVE"]
X, R, N = (BASE[k] for k in ("X", "R", "N"))


def take(width):
    old = LAB["load"](HERE.parent / "b_probe.json.gz")
    mesh, ids, _ = DRIVE["mount"](width, 1, "blank", "V-first")
    result = {}
    for label in old["references"]:
        hands = mesh.hand.copy()
        for u, digit in zip(BASE["ALL"], label, strict=True):
            hands[ids[u]] = int(digit)
        zero = LAB["SP"]["Settlement"](replace(mesh, hand=hands)).advance()
        assert BASE["doors"](BASE["bank_prices"](zero, ids)) == label
        tests = {
            key: BASE["probes"](zero, ids, dose)
            for key, dose in {"3R": [R] * 3, "X+46N": [X] + [N] * 46}.items()
        }
        control = LAB["reserve"](zero, [ids[R]] * 3)
        LAB["admit"](control, [ids[R]] * 3, limit=0)
        sides = LAB["peers"](R)
        turn = []
        for _ in range(3):
            paid = LAB["paid"](control, ids, R)
            assert paid is not None
            turn.append([R, sides[paid[0]], *paid])
        assert LAB["paid"](control, ids, R) is None
        result[label] = {"tests": tests, "turn": turn, "books": LAB["book"](control)}
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:] and not out.exists():
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "Both collars agree on six door standards, two imitations and all paired R-turn tickets."
    )
