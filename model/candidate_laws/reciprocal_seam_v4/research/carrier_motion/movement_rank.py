"""Certify three displacements directly from the deposited field readings.

Use only the 10 self frequencies and the 24 cross frequencies of the six
test settings against four references. No position or filter is an input.
Every bound on the recorded decimals is by integer arithmetic.
"""

import json
from decimal import Decimal
from itertools import product
from math import isqrt

from .registration import HERE, digest

FILE = HERE / "field_ranging.json"
UNIT = 10**12


def normalize(table):
    # Self normalization with an enclosure of width one unit. The receipt
    # has at most ten decimal places. Keep the inputs as exact integers.
    def fixed(t):
        q = int(UNIT * t)
        assert q == UNIT * t and q > 0
        return q

    c = [fixed(table[j][j]) for j in range(10)]
    return [
        [isqrt((UNIT * fixed(table[i][j])) ** 2 // (c[i] * c[j])) for j in range(4)]
        for i in range(4, 10)
    ]


def reciprocal(r, error, inward=False):
    # r/UNIT <= normalized reading <= (r+1)/UNIT.
    # Outer bounds certify exclusion. Inner bounds test failure of the
    # exclusion on readings guaranteed to be within the tolerance.
    assert r > error
    if inward:
        return -(-(UNIT**2) // (r + error)), UNIT**2 // (r + 1 - error)
    return UNIT**2 // (r + 1 + error), -(-(UNIT**2) // (r - error))


def extrema(measured, error, inward=False):
    box = []
    for i in (0, 2, 4):
        for j in range(4):
            a, b = reciprocal(measured[i][j], error, inward)
            c, d = reciprocal(measured[i + 1][j], error, inward)
            box.append((c - b, d - a))
    # The determinant is linear in each row, hence affine in each of
    # the twelve reciprocal differences. The shared first entry of a
    # row must use the same corner in all three columns.
    out = []
    for row in product(*box):
        a, b, c, d, e, f, g, h, i = [
            row[k] - row[k + j] for k in (0, 4, 8) for j in (1, 2, 3)
        ]
        out.append(a * (e * i - h * f) - b * (d * i - f * g) + c * (d * h - e * g))
    return min(out), max(out)


def run():
    data = json.loads(FILE.read_text(), parse_float=Decimal)
    assert data["settings"]["launches"] == [209, 1631, 5229]
    rows = []
    for table in data["covariance"]:
        r = normalize(table)
        lo, hi = extrema(r, UNIT // 2000)
        inside = extrema(r, 6 * UNIT // 10000, True)
        assert hi < 0 and inside[0] < 0 < inside[1]
        rows.append(
            {
                "normalized_lower": r,
                "outer": [str(lo), str(hi)],
                "inner": [str(w) for w in inside],
            }
        )
    return {
        "input_sha256": digest(FILE),
        "manifest_sha256": data["manifest_sha256"],
        "unit": UNIT,
        "denominator": str(8 * UNIT**3),
        "corners": 4096,
        "outer_error_units": UNIT // 2000,
        "inner_error_units": 6 * UNIT // 10000,
        "teams": rows,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
