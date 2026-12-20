"""Delivery custody, agreement on the moving arm, and conditional discrimination."""

from itertools import product
import json

import numpy as np
import pytest

from ..reading_check import check_readings
from . import compare as c
from . import pair as r


@pytest.fixture(scope="module")
def arms():
    return r.pair()


@pytest.fixture(scope="module")
def responses(arms):
    return [r.readouts(h, t) for h, t, _ in arms]


def test_source_and_release(arms):
    meta, _ = r.pulse.read()
    (a, t, sa), (b, u, sb) = arms
    assert [meta[k]["receipt"]["writes"] for k in ["00", "10"]] == [652, 311]
    assert a["initial_loads"] == b["initial_loads"]
    np.testing.assert_array_equal(
        r.sphere._codes(a)[:, :60], r.sphere._codes(b)[:, :60]
    )
    np.testing.assert_array_equal(sa[:20], sb[:20])
    for key in ("lo", "hi"):
        np.testing.assert_array_equal(t[key][:20], u[key][:20])
        mask = t[key][20] != u[key][20]
        np.testing.assert_array_equal(np.flatnonzero(mask), [1796])
    np.testing.assert_array_equal(t["lab"][:21], u["lab"][:21])
    for h, v, s in arms:
        row = r.pulse.route(h, v["lab"])
        assert row["origin"] == 1194 and row["t"] == 23 and row["j"] == 541
        assert row["same"] == [] and row["cancel"] == [23, 945, 541, 538]
        assert int(s[22, 541]) == -1


def test_observed(arms, responses):
    target = c.focused(arms, responses)
    measured = c.all_signs(arms, responses)
    census = r.census(*responses)
    expected = json.loads((r.HERE / "results.json").read_bytes())
    for name, entry in (("target", target), ("matched", measured), ("census", census)):
        check_readings(entry, expected[name])
    assert all(error < c.EPS for _, _, error in responses)
    assert measured["max_contrast_change_same_contacts"] < 1e-12
    assert census["unambiguous"]["total"] == 1
    assert target["best_success"] < target["ideal_detector_success"] < 1
    assert all(row[-1] != row[-2] for row in measured["changed_ranks"])


def test_strongest_opposition(arms, responses):
    answer = c.all_signs(arms, responses)["odds_floor"]
    (a, p, _), (_, q, _) = responses
    rest = [i for i, r0 in sorted(a.items()) if i != r.FOCUS and r0["t"] >= 21]
    assert len(rest) == 21
    # Compute the worst case over all 2^21 assignments in two independent blocks.
    for left, right, side in [(p, q, "plus"), (q, p, "minus")]:

        def score(i, outcome):
            x, y = left[i], right[i]
            if not outcome:
                x, y = 1 - x, 1 - y
            return np.log(x - c.EPS) - np.log(y + c.EPS)

        floor = score(r.FOCUS, side == "plus")
        for ids in (rest[:10], rest[10:]):
            bits = np.array(list(product([0, 1], repeat=len(ids))))
            weights = np.array([[score(i, k) for k in range(2)] for i in ids])
            floor += weights[np.arange(len(ids)), bits].sum(1).min()
        np.testing.assert_allclose(np.exp(floor), answer[side], atol=1e-12, rtol=0)
        assert floor > 0
