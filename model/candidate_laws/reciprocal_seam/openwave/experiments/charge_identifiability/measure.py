"""Finite neutral-transition and reference checks. Python 3.10+ standard library."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
STOCK = ((0, 0, 0), (1, 0, 0), (1, 0, 0), (1, 0, 0),
         (0, 1, 0), (0, 0, 1), (0, 1, 1))


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def counts(word):
    return tuple(sum(STOCK[x][i] for x in word) for i in range(3))


def delta(before, after):
    return tuple(y - x for x, y in zip(before, after))


def branches(a, b):
    # Keep both settings of the private coin. All eight strict terms have
    # nonzero amplitude. Idle and full exchange are separate comparisons.
    yield "withhold", (a, b)
    yield "exchange", (b, a)
    if (a, b) in ((0, 6), (6, 0)):
        for _ in (0, 1):
            yield "repair", (4, 5)
            yield "repair", (5, 4)
    else:
        yield "repair", (a, b)


def equation(change):
    # Parent = -1. Per single the unknowns are c, -x, x-1.
    colour, upper, lower = change
    return colour, lower - upper, lower


def residual(change, c, x):
    a, b, y = equation(change)
    return a*c + b*x - y


def rank(rows):
    pivot = next(((a, b) for a, b, _ in rows if a or b), None)
    if pivot is None:
        return 0
    u, v = pivot
    return 2 if any(a*v != b*u for a, b, _ in rows) else 1


def gate_check():
    totals = dict(repair=0, exchange=0, withhold=0)
    for a, b in product(range(7), repeat=2):
        for kind, output in branches(a, b):
            totals[kind] += 1
            require(counts((a, b)) == counts(output), (a, b, output))
    blocks = [(1, 2, 3), (4, 5), (0,), (6,)]
    changes = {delta(STOCK[a], STOCK[b]) for block in blocks
               for a, b in product(block, repeat=2)}
    require(all(c == u + v == 0 for c, u, v in changes), changes)
    return dict(columns=147, terms=totals, closed_rank=0,
                allowed_block_changes=sorted(changes),
                flip_neutral_only_at_x=str(F(1, 2)))


def minimum():
    # Candidate value consulted only to classify prospective *controls*.
    sizes = []
    for n in range(1, 5):
        words = {counts(w) for w in product(range(7), repeat=n)}
        changes = {delta(a, b) for a, b in product(words, repeat=2)}
        silent = {d for d in changes if residual(d, F(1, 3), 0) == 0}
        r = rank([equation(d) for d in silent])
        sizes.append(dict(slots=n, inventories=len(words), differences=len(changes),
                          neutral_differences=len(silent), rank=r))
    require([row["rank"] for row in sizes] == [1, 1, 1, 2], sizes)
    return sizes


def controls():
    tests = {"weak": (0, 1, 0), "four_slots": (3, 0, 1), "double": (3, 1, 1)}
    out = {}
    for c, x in [(F(1, 3), 0), (F(37, 147), 0), (F(181, 723), 0),
                 (F(1, 3), F(1, 2)), (F(1, 6), F(1, 2))]:
        out[f"c={c},x={x}"] = {k: str(residual(d, c, x)) for k, d in tests.items()}
    return out


def bound(k, s):
    if k < 1 or not 0 < s <= 1:
        raise ValueError("Need at least one shift and a positive probability")
    return s**k / sum(s**i for i in range(k))


def variation(p, q):
    return sum(abs(x-y) for x, y in zip(p, q))/2


def witness(k, s):
    # Extremal *histograms*. Every initial bin except zero succeeds.
    tau = bound(k, s)
    p = [1-s] + [tau / s**(k-i) for i in range(1, k+1)]
    q = [x/s for x in p[1:]] + [F(0)]
    require(sum(p) == sum(q) == 1 and variation(p, q) == tau, (k, s))
    return dict(K=k, success=str(s), before=list(map(str, p)),
                returned=list(map(str, q)), min_variation=str(tau))


def report():
    paths = [HERE / "DESIGN.md", HERE / "measure.py",
             HERE.parents[2] / "SPEC.md", HERE.parents[2] / "electric.py",
             ROOT / "model/experiments/joined_seam/replay.py"]
    return {
        "domain": "Material supports and hypothetical neutral changes. No archive.",
        "sha256": {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest()
                   for p in paths},
        "branches": gate_check(), "census": minimum(), "residuals": controls(),
        "finite_bank": [witness(k, s) for k in (1, 2, 3, 4)
                        for s in (F(1), F(1, 2), F(1, 10))],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    path = HERE / "receipt.json"
    serialized = json.dumps(report(), indent=2) + "\n"
    if args.create:
        with path.open("x", encoding="utf-8") as f:
            f.write(serialized)
    else:
        require(path.read_text(encoding="utf-8") == serialized, "Receipt mismatch")
        print("Verified 147 material columns, neutral ranks and 12 finite-bank bounds.")
