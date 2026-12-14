"""Long two-tag comparison using integer exchanges and an exact sweep recurrence."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import tag_intervals
from ..rest_reference.eligible import require
from ..row_26 import flat_strength

OUT = Path(__file__).with_suffix(".json")
DATES = (128, 2**14, 2**20)


def rotation(n):
    """First column of [[1,-63],[1,1]]^n. Denominator 8^n."""
    if not n:
        return 1, 0
    c, s = rotation(n // 2)
    c, s = c * c - 63 * s * s, 2 * c * s
    return (c - 63 * s, c + s) if n % 2 else (c, s)


def seeds(p, tag):
    """First ray = first colour by symmetry. Keep each outcome subnormalized."""
    eye = np.eye(3, dtype=object)
    ray = np.diag([1, 0, 0]).astype(object)
    swap = np.eye(9, dtype=object).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    a, b = p.numerator, p.denominator
    pair = (b + a) * np.eye(9, dtype=object) + (b - 3 * a) * swap
    real = np.kron(ray if tag else eye, pair)
    imag = real * 0
    scale = 12 * b * (1 if tag else 3)
    idx = np.arange(27).reshape(3, 3, 3)
    gates = [idx.swapaxes(i, i + 1).ravel() for i in (1, 0)]

    def visit(j, r, i):
        # Conjugation by I+iS. The common denominator doubles each visit.
        u = gates[j % 2]
        return r + r[u][:, u] + i[:, u] - i[u], i + i[u][:, u] + r[u] - r[:, u]

    for j in range(3):
        real, imag = visit(j, real, imag)
    hit = (np.arange(27) % 3 == 0).astype(int)
    out = []
    for mask in (hit, 1 - hit, np.ones(27, dtype=int)):
        keep = np.outer(mask, mask)
        r, i = real * keep, imag * keep
        # Common denominator 2 * scale * 2^8 for trace and three odd weights.
        f = int(r.trace()) * 64
        odd = []
        for j in range(3, 8):
            r, i = visit(j, r, i)
            if j % 2:
                odd.append(int(r.trace() - r[gates[0]].trace()) * 2 ** (7 - j))
        out.append((f, *odd, 512 * scale))
    return out


def matches(seed, power, n):
    """Joint first outcome and second test, in order blank then tag."""
    f, u, v, w, den = seed
    c, s = power
    m = 8**n
    a = 4 * u - v + 4 * w
    b = 7 * u - a
    odd = a * m + b * c + (56 * v - 8 * a - b) * s
    total = 7 * den * m
    require(0 <= odd <= 7 * f * m <= total, "invalid conditional sign")
    return [f / (3 * den), (35 * f * m + 3 * odd) / (12 * total)]


def run():
    paths = (flat_strength.OUT, tag_intervals.OUT)
    src, short = [json.loads(p.read_bytes()) for p in paths]
    require(src["source"] == short["source"] and src["fraction"] == 0.01, "source")
    p = 3 - 4 * Fraction(str(src["repeat_at_16"]))
    banks = [seeds(p, tag) for tag in (False, True)]
    first = [b[0][0] / b[0][-1] for b in banks]
    empty = [1 / 3, 1 / 3]
    rows = []
    for date in DATES:
        n = (date - 4) // 2
        power = rotation(n)
        row = dict(send=date, read=date + 3)
        for key, bank in zip(("after_blank", "after_tag"), banks, strict=True):
            h, m, u = [matches(seed, power, n) for seed in bank]
            row[key] = dict(
                hit_and_match=h,
                miss_and_match=m,
                second_match=[empty] * 3 + [[h[0] + m[0], h[1] + m[1]]],
                without_first_read=u,
            )
        rows.append(row)
    return dict(
        source=src["source"],
        inputs={p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        fraction=src["fraction"],
        first_match=[empty] * 3 + [first],
        second=rows,
        conditional_rim_ratio_lower=1 - 1 / max(DATES),
        conditional_rim_ratio_upper=1 + 1 / max(DATES),
        proper_clock_ratio=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
