"""Reading a split without selecting an outcome on the two mobile releases."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

ROOT = Path(__file__).parent
OUT = Path(__file__).with_suffix(".json")
# Delta odd, delta stationary F, all with the allowances of the two inputs.
LIMITS = {"N": (120, 168, 109), "P": (138, 273, 77)}


def entropy(p):
    return -sum(t * log(t) for t in p if t > 0)


def three(prob, error=0.1):
    """Three independent binary reports given the outcome. Keep all eight."""
    words = list(product(range(2), repeat=3))
    cond = [
        [error ** (k := w.count(1 - s)) * (1 - error) ** (3 - k) for w in words]
        for s in (0, 1)
    ]
    a, b = cond
    total = [(1 - prob) * x + prob * y for x, y in zip(a, b, strict=True)]

    def h(ids):
        cells = {}
        for w, p in zip(words, total, strict=True):
            key = tuple(w[i] for i in ids)
            cells[key] = cells.get(key, 0) + p
        return entropy(cells.values())

    cmi = h([0, 1]) + h([1, 2]) - h([1]) - h([0, 1, 2])
    tv = sum(abs(x - y) for x, y in zip(a, b, strict=True)) / 2
    overlap = sum(sqrt(x * y) for x, y in zip(a, b, strict=True))
    return cmi, tv, overlap


def certify(row, side):
    # Four frequencies bound expectation on every normalized two-line input.
    def above(v, c):
        a, b, x, y = v
        assert (
            min(a, b) > c
            and 4 * (a - c) * (b - c) > (2 * x - a - b) ** 2 + (2 * y - a - b) ** 2
        )

    lo, hi, f = LIMITS[side]
    eps = 4 * 20000
    a, b = row[:4], row[4:]
    above(a, 61_000_000 + eps)
    above([-x for x in a], -102_000_000 + eps)
    delta = [y - x for x, y in zip(a, b, strict=True)]
    above(delta, lo * 10**6 + 2 * eps)
    above([-x for x in delta], -hi * 10**6 + 2 * eps)
    assert F(f, hi * 3) > (F(216, 1000) if side == "N" else F(94, 1000))


def example(p, q, s):
    cmi, tv, overlap = three(s)
    odds = log((1 - p) / p)
    return dict(
        split=s,
        blank=p,
        complete_copy=q,
        cmi_nats=round(cmi, 12),
        total_variation=round(tv, 12),
        from_cmi=round(1 - sqrt(1 - (cmi / log(2)) ** 2), 12),
        from_variation=round(1 - sqrt(1 - tv**2), 12),
        from_table=round(1 - overlap, 12),
        phase_models=[
            dict(
                fraction=round(lam, 12),
                odd=round(p + lam * (q - p), 12),
                modular_nats=round(lam * (q - p) * odds, 12),
            )
            for lam in (1 - overlap, 1 + overlap)
        ],
    )


def read():
    names = ["split_mark", "singlet_cuts", "slot_floor", "band_cost"]
    raw = [(ROOT / f"{name}.json").read_bytes() for name in names]
    hashes = {name: sha256(b).hexdigest() for name, b in zip(names, raw, strict=True)}
    marks, cuts, floors, band = map(json.loads, raw)
    assert marks["cuts_sha256"] == hashes["singlet_cuts"]
    assert floors["band_sha256"] == hashes["band_cost"]
    for d in (cuts, floors, band):
        assert d["holders"] == marks["holders"] and d["manifest"] == marks["manifest"]
    unit = marks["unit"]
    assert cuts["unit"] == unit == 10**9
    end = marks["layers"][2].index(8) + 1
    data = {}
    for side in LIMITS:
        assert len(marks[side]) == 4
        for i, visits in enumerate(marks[side]):
            row = visits[(2 - i) % 4][end]
            certify(row, side)
            if i == 0:
                s = cuts[side]["stops"][0]["split"][0]
                data[side] = example(row[0] / unit, row[4] / unit, s / unit)
    return dict(
        manifest=marks["manifest"],
        end_holders=marks["holders"][-2:],
        inputs_sha256=hashes,
        first_line_offset_zero=data,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
