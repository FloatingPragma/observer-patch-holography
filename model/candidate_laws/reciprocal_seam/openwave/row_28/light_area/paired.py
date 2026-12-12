"""Local versions of the paired short-record filters on the complete spheres."""

import argparse
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import zip_longest
import json
from math import comb, isqrt

import sympy as sp

from . import read

PATH = read.HERE / "paired.json"
INPUT = read.HERE / "record.json"
WINDOWS = (16, 32, 64)


@cache
def single(m):
    """Chebyshev coefficients of 8 binom(m+4,4) z³ (1-z)^m at x = 1−4z."""
    row = [1]
    for j in range(m + 3):
        new = [0] * (len(row) + 2)
        a, b = (1, 6) if j < m else (-1, 2)
        for i, c in enumerate(row):
            new[i] += a * c
            new[i + 1] += b * c
            new[i + 2] += a * c
        row = new
    n = m + 3
    assert row == row[::-1] and sum(row) == 0
    return [
        F(8 * comb(m + 4, 4) * v * (1 if j == 0 else 2), 8**n)
        for j, v in enumerate(row[n:])
    ]


def paired(m, area):
    """Cancel the term linear in 4/(m+5) before dividing by 2A_i."""
    return [
        ((2 * m + 5) * b - (m + 5) * a) / (2 * area * m)
        for a, b in zip_longest(single(m), single(2 * m), fillvalue=F(0))
    ]


def ceil_sqrt(x):
    """Upper square root with error at most 10^−20."""
    assert x >= 0
    if not x:
        return F(0)
    return F(isqrt(int(x * 10**40)) + 1, 10**20)


def enclose(coeff, moments):
    """Project short blocks of omitted powers onto known phase correlations."""
    assert len(moments) == 25
    estimate = sum(a * b for a, b in zip(coeff, moments))
    plain = sum(map(abs, coeff[25:]))
    left, right = estimate - plain, estimate + plain
    error = sum(map(abs, coeff[49:]))
    for start in range(25, min(len(coeff), 49), 4):
        block = range(start, min(start + 4, len(coeff)))
        window = range(block[-1] - 24, 25)
        gram = sp.Matrix([[moments[abs(j - k)] for j in window] for k in window])
        u = sp.Matrix([moments[j] for j in window])
        v = sp.Matrix([sum(coeff[k] * moments[k - j] for k in block) for j in window])
        norm = sum(
            coeff[k] * coeff[q] * moments[abs(k - q)] for k in block for q in block
        )
        if not gram.det():
            error += sum(abs(coeff[k]) for k in block)
            continue
        cross = sp.Matrix.hstack(u, v)
        proj = cross.T * gram.inv() * cross
        estimate += F(proj[0, 1])
        error += ceil_sqrt((1 - F(proj[0, 0])) * (norm - F(proj[1, 1])))
    lo = max(left, estimate - error)
    hi = min(right, estimate + error)
    assert lo <= hi
    return lo, hi, plain


def outward(x, lower):
    # Keep the receipt compact. Bounds are on the coefficient of π.
    scale = 10**14
    return str(F(x * scale // 1 if lower else -(-x * scale // 1), scale))


def measure():
    raw = json.loads(INPUT.read_bytes())
    rows = []
    for panel in raw["panels"]:
        area = F(panel["corners"], 6)
        y = list(map(F, panel["electric"]))
        assert len(y) == 24 and F(panel["measured_step_squared"]) == F(1, 9)
        moments = read.chebyshev(read.electric_moments(y, area))
        results = {}
        for m in WINDOWS:
            coeff = paired(m, area)
            lo, hi, plain = enclose(coeff, moments)
            results[str(m)] = dict(
                interval_over_pi=[outward(lo, True), outward(hi, False)],
                simple_tail_over_pi=outward(plain, False),
                last_reading_gain_over_pi=outward(
                    abs(coeff[24]) * 4**24 / (18 * area), False
                ),
            )
        rows.append(dict(face=panel["face"], weight=str(area), windows=results))
    return dict(
        release=raw["release"],
        manifests_sha256=raw["manifests_sha256"],
        input_sha256=sha256(INPUT.read_bytes()).hexdigest(),
        sites=rows,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    result = measure()
    if args.create:
        with PATH.open("x") as f:
            f.write(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(PATH.read_bytes())
    print(result["input_sha256"])
