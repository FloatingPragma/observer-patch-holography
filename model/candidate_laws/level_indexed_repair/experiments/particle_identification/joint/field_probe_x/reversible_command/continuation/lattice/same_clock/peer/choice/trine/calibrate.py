"""Infer source order frequencies from exterior products. No common clock."""

from fractions import Fraction as F
from gzip import decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
TICKETS = READ["D"]["TICKETS"]


def infer(products):
    """Fractions of 00, 01, 10, 11 from L+ trials alone."""
    z, left, right, both = products
    assert z == -F(1, 2)
    a, b, mismatch = (2 * right + 1) / 3, 2 * (1 - left) / 3, -2 * both
    joint = (a + b - mismatch) / 2
    weights = (1 - a - b + joint, b - joint, a - joint, joint)
    assert min(weights) >= 0
    return weights


def pooled(blocks, weights):
    return tuple(
        sum(w * v for w, v in zip(weights, col, strict=True))
        for col in zip(*blocks, strict=True)
    )


def census(rows, axis, sign):
    def pair(q, a, b):
        # Opposite orders were also run natively by acquire.py --opposite.
        return rows[axis, sign, q, a][:2] + rows[axis, sign, q, b][2:]

    means = []
    for a, b in product(range(2), repeat=2):
        observations = []
        for q in TICKETS:
            z, left, right, both = READ["compare"](pair(q, 0, 0))
            actual = READ["compare"](pair(q, a, b))
            assert actual == (
                z,
                right if b else left,
                left if a else right,
                z if a != b else both,
            )
            observations.append(actual)
        means.append(tuple(F(sum(col), 8) for col in zip(*observations, strict=True)))
    # Disagree only when both instructions coincide.
    misses = [q for q in TICKETS if q[1:] == (1, 1)]
    assert len(misses) == 2
    assert all(pair(q, 0, 1) == pair(q, 0, 0) for q in misses)
    return means


def check():
    READ["check"]()  # all three mounts agree through the individual signs
    labs = json.loads(decompress((HERE / "orders.json.gz").read_bytes()))
    rows = READ["audit"](labs[0])
    blocks = {key: census(rows, *key) for key in product("ZL", range(2))}
    cases = 0
    half = F(1, 2)
    for i, j, k in product(range(9), repeat=3):
        if i + j + k > 8:
            continue
        weights = tuple(F(n, 8) for n in (i, j, k, 8 - i - j - k))
        lp = pooled(blocks["L", 0], weights)
        recovered = infer(lp)
        assert recovered == weights
        zp = (1, -half, -half, recovered[1] + recovered[2])
        assert pooled(blocks["Z", 0], weights) == zp
        assert pooled(blocks["Z", 1], weights) == tuple(-x for x in zp)
        assert pooled(blocks["L", 1], weights) == tuple(-x for x in lp)
        cases += 1

    # Conditional matrix interpretation. Infer the reference from Z alone.
    before, after = blocks["L", 0][0], blocks["L", 0][-1]
    p = (1 + before[0]) / 2
    assert p == (1 + after[0]) / 2 == F(1, 4)
    base, amplitude = p**2 + (1 - p) ** 2, 2 * p * (1 - p)
    assert base + amplitude == (1 + before[1]) / 2
    assert base - amplitude == (1 + after[1]) / 2
    alt = F(2, 5) * p
    odds = (1 - p) / p
    assert (1 - alt) / alt == odds**2 == 9
    return cases, odds


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
