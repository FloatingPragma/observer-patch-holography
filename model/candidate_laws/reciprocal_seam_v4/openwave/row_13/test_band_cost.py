"""Check energy and memory margins using the stored raw frequencies."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import band_cost as b


def receipt():
    return json.loads(Path(b.__file__).with_suffix(".json").read_bytes())


def test_native():
    b.verify(b.read(), receipt())


def bounded_overlap(entries, unit):
    """Sylvester's test for diag(103/(3370−f)) − B − .0002 I."""
    rates = [F(x, unit) for x in entries]
    t = [
        F(103, 3370 - f) - rates[j] - F(2, 10000)
        for j, f in enumerate([3123, 3204, 3218])
    ]
    p, q, r = t

    def element(i, j, k):
        s = (rates[i] + rates[j]) / 2
        return rates[k] - s, s - rates[k + 1]

    u, v = element(0, 1, 3)
    w, x = element(0, 2, 5)
    y, z = element(1, 2, 7)
    assert p > 0 and p * q > u * u + v * v
    # Off diagonals of the tested matrix are negatives of the reported entries.
    real = (u * y - v * z) * w + (u * z + v * y) * x
    assert (
        p * q * r
        > p * (y * y + z * z) + q * (w * w + x * x) + r * (u * u + v * v) + 2 * real
    )


def test_all_earlier_offsets_and_costs():
    d = receipt()
    old = Path(b.a.__file__).with_suffix(".json").read_bytes()
    assert d["cuts_sha256"] == sha256(old).hexdigest()
    rows = json.loads(old)
    unit = d["unit"]
    assert unit == rows["unit"] == 10**9
    assert all(
        x > floor * 10**6 + 10**5
        for x, floor in zip(d["costs"], (3123, 3204, 3218), strict=True)
    )
    # A raw probability error 2e-5 makes the three-column norm error < .0002.
    entry_error = F(2, 100000)
    assert (1 + 2 * 3) * entry_error < F(2, 10000)
    for panel, row in zip(d["split"], rows["P"]["stops"], strict=True):
        assert all(
            abs(x - y) <= 2
            for x, y in zip([panel[k] for k in [0, 1, 3, 4]], row["split"], strict=True)
        )
        bounded_overlap(panel, unit)
    assert 3852 * 1000 - (3852 - 3005) * 362 > 3545 * 1000
    for name, lo, hi in [("N", 333, 362), ("P", 303, 408)]:
        for row in rows[name]["stops"]:
            a, c, x, y = row["split"]
            rad = (a - c) ** 2 + (2 * x - a - c) ** 2 + (2 * y - a - c) ** 2
            left = a + c - 2 * (lo * 10**6 + 20000)
            right = 2 * (hi * 10**6 - 20000) - a - c
            assert min(left, right) > 0 and min(left, right) ** 2 > rad
        assert hi < 500 and hi + lo < 1000


def test_split_control_and_marker():
    x, y = receipt()["rival"]

    def cost(panel):
        return sum(v[0] + np.pi / 2 * sum(v[1:]) for v in panel["visits"]) / b.UNIT

    assert cost(x) < 2.981 and cost(y) > 3.538
    assert abs(x["even"] - y["even"]) <= 1 and x["even"] / b.UNIT < 0.55
    for low, top in [(333, 362), (303, 408)]:
        assert (0.5 + (1 - low / 1000) / 4) < 0.675
        # Jordan blocks for the two projections. A pointer can perfectly
        # mark a preparation already confined to either side of the split.
        for h in (low / 1000, top / 1000):
            q = np.diag([1, 0])
            v = np.sqrt([h, 1 - h])
            s = np.outer(v, v)
            z = np.eye(2)
            delta = (z - q) / (1 - 2 * h) - (2 * s - z)
            np.testing.assert_allclose(np.linalg.eigvalsh(delta)[0], 0, atol=1e-14)
            marked = s @ q @ s + (z - s) @ q @ (z - s)
            assert np.linalg.eigvalsh(marked)[1] <= 1 - low / 1000 + 1e-14
