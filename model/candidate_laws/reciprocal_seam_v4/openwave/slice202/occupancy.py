"""Exact occupation probabilities on the same 24 holders at aligned release."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import isqrt
from pathlib import Path

from . import split


HERE = Path(__file__).parent
WIDTH = 24
UNIT = 10**14


def mass(c):
    a, b, r, s = c
    return a * a + 6 * b * b + r * r + 6 * s * s, 2 * (a * b + r * s)


def enclose(num, den):
    # The ratio is fractional linear in sqrt(6). A positive denominator
    # at both rational endpoints makes its extrema occur at the endpoints.
    scale = 10**80
    root = isqrt(6 * scale * scale)
    bounds = []
    for r in (root, root + 1):
        top = scale * num[0] + r * num[1]
        bottom = scale * den[0] + r * den[1]
        assert bottom > 0 and 0 <= top <= bottom
        bounds.append(Fraction(top, bottom) * UNIT)
    lo = min(bounds).__floor__()
    hi = max(bounds).__ceil__()
    assert hi - lo <= 1
    return [lo, hi]


def possible(w, length):
    i, j, k = w
    # Earliest two cuts meeting the lower width and covering each preceding tag.
    a = max(length, i + 1)
    b = max(a + length, j + 1)
    return a <= j and b <= min(k, WIDTH - length)


def read():
    raw = (HERE / "guide.json").read_bytes()
    assert sha256(raw).hexdigest() == split.run.GUIDE_SHA
    guide = json.loads(raw)
    assert guide["manifest_sha256"] == split.run.guide.PIN
    cols = [split.column(j) for j in (1, 2, 3)]
    weights = {}
    for i, j, k in combinations(range(WIDTH), 3):
        z = split.multiply(split.multiply(cols[0][i], cols[1][j]), cols[2][k])
        weights[i, j, k] = mass(z)
    total = tuple(map(sum, zip(*weights.values(), strict=True)))

    def measure(event):
        chosen = [w for w in weights if event(*w)]
        n = [sum(weights[w][i] for w in chosen) for i in (0, 1)]
        return dict(words=len(chosen), bounds=enclose(n, total))

    return dict(
        manifest_sha256=guide["manifest_sha256"],
        guide_sha256=split.run.GUIDE_SHA,
        offsets=guide["source_offsets"][1022:1046],
        denominator=UNIT,
        one_per_eight=measure(lambda i, j, k: i < 8 <= j < 16 <= k),
        one_in_first=measure(lambda i, j, k: i < 8 <= j),
        first_pair=measure(lambda i, j, k: i == 0 and j == 1),
        widths=[
            dict(
                minimum=h,
                short_span=measure(lambda i, j, k: k - i <= h),
                outside_all_partitions=measure(
                    lambda i, j, k: not possible((i, j, k), h)
                ),
            )
            for h in range(1, 9)
        ],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    out = Path(__file__).with_suffix(".json")
    result = read()
    if args.write:
        out.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(out.read_bytes())
    print("Verified occupation probabilities and all eight width constraints")
