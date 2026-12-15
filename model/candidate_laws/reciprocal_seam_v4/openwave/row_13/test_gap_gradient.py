"""Check the delayed tag support and both reversible writes independently."""

from itertools import product
import json

import numpy as np
import pytest

from . import gap_gradient as q
from .test_tagged_open import bounds

DATA = json.loads(q.OUT.read_bytes())


def test_delayed_tag_support():
    holders, slots = q.m.first.n.chart()
    assert DATA["holders"] == holders[424:]
    assert DATA["incident_slots"] == slots[423:].tolist()
    assert max(slots[423:]) <= 4

    def split(s):
        a = sorted(s)
        return a[3] > a[2] + 1 and a[6] > a[5] + 1

    live = {frozenset(range(446, 456)) - {h} for h in range(446, 456)}
    for n in range(1, 13):
        for k in np.flatnonzero(slots == 1 + (n - 1) % 7):
            if k < 443:
                continue
            edge = {k, k + 1}
            if n >= 10:
                assert k in {445, 450, 454, 446, 449}
                for s in live:
                    if len(s & edge) == 1:
                        assert split(s) == split(s ^ edge)
                    if split(s) and edge <= s:
                        assert sorted(s).index(k) not in (2, 5)
            live |= {s ^ edge for s in live if len(s & edge) == 1}
        assert min(map(min, live)) >= 444
        if n in (9, 12):
            holes = {tuple(sorted(set(range(444, 456)) - s)) for s in live if split(s)}
            assert holes == {(h, 448, 452) for h in range(444, 446 if n == 9 else 448)}


@pytest.mark.parametrize("side", "NP")
def test_exact_strokes(side):
    # Independent sum over occupied pairs, including the fixed charge at the left.
    origin = -3 if side == "P" else 0

    def cost(pos, charges):
        a = [(423, origin), *zip(pos, charges, strict=True)]
        assert sum(z for _, z in a) == 0
        return -sum(
            u * v * (y - x) for i, (x, u) in enumerate(a) for y, v in a[i + 1 :]
        )

    for stroke in DATA[side]["strokes"]:
        d, h = stroke["spread"], stroke["shift"]
        wide, moved = q.permutation(d, h)
        for p in (wide, moved):
            assert sorted(p) == list(range(32))
        for hole, i, weak in product(
            range(444, 448), range(3), product(range(3), repeat=3)
        ):
            a = [x for x in range(444, 456) if x not in (hole, 448, 452)]
            b = [x - 2 * d for x in a[:3]] + [x - d for x in a[3:6]] + a[6:]
            c = b[:3] + [x + h for x in b[3:6]] + b[6:]
            assert c == sorted(set(c)) and (
                not d or (c[3] - c[2] >= 3 and c[6] - c[5] >= 3)
            )
            np.testing.assert_array_equal(wide[np.array(b) - 424], np.array(a) - 424)
            np.testing.assert_array_equal(moved[np.array(c) - 424], np.array(a) - 424)
            charges = [1] * 9
            for j, k in enumerate(weak):
                charges[3 * j + k] = 0 if (i == j) == (side == "N") else -3
            x, y, z = (cost(p, charges) for p in (a, b, c))
            u, v = (
                ((5, 3), (2, 0), (5, -3))[i]
                if side == "N"
                else ((2, 12), (-13, -3), (-16, 0))[i]
            )
            assert (
                [y - x, z - y]
                == [d * u, h * v]
                == stroke["minority"][i]["stroke_units"]
            )


@pytest.mark.parametrize("side", "NP")
def test_free_inputs_and_all_trial_cost(side):
    ref = DATA[side]
    _, slots = q.m.first.n.chart()
    fresh = q.run(side, slots)
    assert DATA["scale"] == 10**12
    assert DATA["manifest"] == json.loads(q.m.OUT.read_bytes())["manifest"]
    assert (
        ref["first"]
        == json.loads(q.m.OUT.read_bytes())[side]["first"]
        == json.loads(q.m.first.OUT.read_bytes())[side]["free_both"]
    )
    assert bounds(ref["first"])[0] > (0.00618 if side == "N" else 0.00423)
    np.testing.assert_allclose(ref["first"], fresh["first"], rtol=0, atol=1)
    for s, z in zip(ref["strokes"], fresh["strokes"], strict=True):
        for key in ("spread", "shift", "mean_spread", "mean_shift"):
            np.testing.assert_allclose(s[key], z[key], atol=1, rtol=0)
        for a, b in zip(s["minority"], z["minority"], strict=True):
            for key in a:
                np.testing.assert_allclose(a[key], b[key], atol=1, rtol=0)
            assert bounds(a["weak_centre"])[0] > (1.06e-5 if side == "N" else 6.10e-6)
        np.testing.assert_allclose(
            sum(np.array(a["frequency"]) for a in s["minority"]),
            ref["first"],
            atol=2,
            rtol=0,
        )
    _, _, f, r, still = ref["strokes"]
    assert all(x == 0 for x in still["mean_shift"])
    assert np.array_equal(f["mean_shift"], -np.array(r["mean_shift"]))
    limits = (
        ((0.61767, 0.97831), (-0.19140, -0.08041))
        if side == "N"
        else ((-1.33082, -1.10421), (0.00890, 0.08968))
    )
    for key, (low, high) in zip(("mean_spread", "mean_shift"), limits, strict=True):
        a, b = bounds(f[key])
        assert low < a < b < high
