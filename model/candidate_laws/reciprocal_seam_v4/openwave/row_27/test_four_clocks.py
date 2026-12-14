"""Independent shortest paths, exact margins, and controls that give the same bins."""

from fractions import Fraction as F
from itertools import permutations
import json
from math import acos, ceil, sqrt

import numpy as np

from . import four_clocks as m


def test_four_clocks():
    data = m.run()
    saved = json.loads(m.OUT.read_bytes())
    assert data["source"] == saved["source"]
    chart, *_ = m.b.fc.echo.sphere_input.build(False)
    k = m.b.fc.graph(chart, 1)
    sites = [47, 39, 41, 7]

    def first(i, j):
        if k[i].get(j):
            return 1, k[i][j] / 3
        return 2, sum(
            k[i][r] * k[j][r] / (27 * chart.areas[r]) for r in k[i].keys() & k[j].keys()
        )

    assert len(data["round_trips"]) == 12
    for pair, row, rec in zip(
        permutations(sites, 2), data["round_trips"], saved["round_trips"], strict=True
    ):
        i, j = pair
        assert (
            [i, j] == [row["sender"], row["mirror"]] == [rec["sender"], rec["mirror"]]
        )
        d, amp = first(i, j)
        assert 2 * d == row["first_bin"] == rec["first_bin"]
        assert d == (2 if abs(sites.index(i) - sites.index(j)) == 2 else 1)
        assert abs(amp**2 - row["signed_contrast"]) < 1e-13
        assert abs(amp**2 - rec["signed_contrast"]) < 1e-13
        assert amp**2 > m.THRESHOLD + 2e-6
    for sample, stored in zip(
        data["marks"]["readings"], saved["marks"]["readings"], strict=True
    ):
        d, amp = first(sample["sender"], 47)
        assert sample["receiver_counts"] == stored["receiver_counts"] == [d, 128 + d]
        shots = sample["two_signed_samples_per_tag"]
        assert max(abs(shots[t + d - 1] - amp) for t in (0, 2)) < 1e-13
        np.testing.assert_allclose(
            shots, stored["two_signed_samples_per_tag"], rtol=0, atol=1e-13
        )


def test_endpoint_delays_and_clocks():
    r = F(129, 127)
    eps = F(3335, 100000)
    assert (3 / r - eps) ** 2 > 2 * (2 * r + eps) ** 2
    assert (3 / r - eps - F(1, 100000)) ** 2 < 2 * (2 * r + eps + F(1, 100000)) ** 2
    # With no remote waits even arbitrary clock rates leave 9 > 8.
    assert F(3, 2) ** 2 > 2


def test_rounded_flat_square_and_direct_spherical_controls():
    # Test the direct timing prescription and also quantize the reflection.
    for diagonal in (False, True):
        n = 4 if diagonal else 2
        length = 0.9 * (sqrt(2) if diagonal else 1)
        assert ceil(2 * length) == (3 if diagonal else 2)
        assert ceil(ceil(length) + length) == n
        assert ceil(length) == n // 2
        # A static round optical surface of radius .6, unit-vector height .12.
        z = 0.12
        arc = 0.6 * acos((2 * z * z - 1) if diagonal else z * z)
        assert ceil(2 * arc) == n and ceil(arc) == n // 2
