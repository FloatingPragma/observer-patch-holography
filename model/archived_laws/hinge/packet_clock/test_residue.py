"""An independent coefficient formula, distance bounds and replay."""

from itertools import combinations, product
import json
from math import comb
from pathlib import Path

import pytest

from .residue import forecast, gain_clock, unit_scale
from .residue_trial import collect


def test_preparations_and_unprepared_homes():
    trial = collect()
    assert trial == json.loads(Path(__file__).with_name("residue.json").read_text())
    c = trial["prepared"]["scores"]
    assert c["eligible"] == c["read"] == c["bearing"] == c["full_refused"] == 876
    assert c["clean"] == c["late"] == c["wide_refused"] == 876
    assert c["windows"] == c["right"] == 9636 and not c["wrong"] + c["refused"]
    for row in trial["ordinary"]:
        for name in ("odd", "even"):
            r = row[name]
            assert r["homes"] == r["forecast"]
            assert r["windows"] == r["right"] + r["ties"] == 15 * r["homes"]
            assert not r["wrong"]
        assert row["odd"]["ties"] == 0
    assert sum(r["even"]["ties"] for r in trial["ordinary"]) == 1725


def test_general_fixed_gain_distance():
    # Expand (1+9t)/((1-9t)^2-Xt) directly instead of advancing the wave.
    rows = [
        [
            (
                9 ** (j - r)
                * (comb(j + r + 1, 2 * r + 1) + comb(j + r, 2 * r + 1))
                % 256
                if j >= r
                else 0
            )
            for r in range(4)
        ]
        for j in range(23)
    ]
    low = 7
    for a, b, c in product(range(0, 256, 4), range(0, 256, 16), range(0, 256, 64)):
        y = tuple((x + p * a + q * b + r * c) % 256 for x, p, q, r in rows)
        assert forecast(y[:4], 23) == y
        sets = [y[k : k + 7] for k in range(16)]
        low = min(
            low,
            min(sum(i != j for i, j in zip(u, v)) for u, v in combinations(sets, 2)),
        )
        if (a, b, c) == (12, 16, 0):
            assert y[:7] == y[16:23]
            assert (
                min(
                    sum(i != j for i, j in zip(u[:6], v[:6]))
                    for u, v in combinations(sets, 2)
                )
                == 2
            )
    assert low == 3


def separation(seq, mod):
    sets = [seq[k : k + 4] for k in range(12)]
    return min(
        sum((x * v[j] - y * u[j]) % mod != 0 for x, y in zip(u, v))
        for u, v in combinations(sets, 2)
        for j in range(4)
    )


def test_prepared_gain_distance():
    # On a parity cell of the four-site quotient use the two components M and BM.
    for a in (-1, 1, 3):
        b = -2 * (a + 1)
        p, q = 15 * a + 4 * b, 15 * b + 32 * a
        z = [a]
        for _ in range(46):
            z.append(p)
            a, b, p, q = p, q, 6 * p + 4 * q - 81 * a, 6 * q + 32 * p - 81 * b
        assert forecast(z[:4], 47) == tuple(v % 256 for v in z)
        assert separation(z, 256) == 3 and separation(z, 128) == 2
        assert all((u * z[32] - v * z[0]) % 256 == 0 for u, v in zip(z, z[32:]))
        for k, pos, damage in product(range(12), range(4), [0, 12, -131, 773]):
            w = [32 * y for y in z[k : k + 4]]
            w[pos] = damage
            assert gain_clock([6 * y for y in z[:4]], w) == k
    assert gain_clock((0,) * 4, (1,) * 4) is None
    assert unit_scale((2, 4, 8, 16)) is None
    with pytest.raises(ValueError):
        forecast([1, 1, 1, 1], 11)
