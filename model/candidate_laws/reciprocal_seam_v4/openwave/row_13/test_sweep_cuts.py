"""Path witnesses and a separate full terminal report calculation."""

import json
from functools import lru_cache
from pathlib import Path
from math import pi

import numpy as np
from scipy.linalg import expm

from ...runner import check
from . import sweep_cuts as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay_and_controls():
    check(m.read(), DATA)
    a, b = DATA["negative_last_occupied"]
    np.testing.assert_allclose(a, [0, 0, 0, 1, 1, 1], atol=1e-13, rtol=0)
    assert b[0] > 0.17 and b[3] < 0.51
    for stem in ("left", "right"):
        assert DATA[stem][-1]["new"] == 13860
        assert DATA["binary_" + stem]["minimum_separation"] > 1.92e-6
    assert m.branch_floor() ** 11 > m.F(3, 10000)


def test_rank_witnesses_and_prefix_orientations():
    classes = set()
    for path in DATA["visits"]:
        x = list(DATA["root"])
        for row in path:
            i = row["edge"]
            x[i], x[i + 1] = x[i + 1], x[i]
            assert "".join(x) == row["layout"]
            same = [(a, b) for a, b in enumerate(x[:-1]) if b != "L" and x[a + 1] == b]
            assert len(same) <= 1
            if same:
                k, b = same[0]
                classes.add((b, x[:k].count(b)))
    assert classes == {("C", i) for i in range(5)} | {("N", i) for i in range(3)}
    for stem in ("left", "right"):
        order = DATA["binary_" + stem]["order"]
        for step in DATA[stem]:
            k = step["cut"]
            assert order[:: step["direction"]].index(k) < order[
                :: step["direction"]
            ].index(k + 1)
        for item in DATA["binary_" + stem]["steps"]:
            k = item["edge"]
            z = order[:: item["direction"]]
            assert z.index(k + 1) < z.index(k)
            assert item["layout"][k - 1 : k + 3] == "CCBB"


@lru_cache(None)
def odds(left, right):
    h = np.diag([left**2, right**2]) / 108 + (pi / 4) * np.array([[1, -1], [-1, 1]])
    p = abs(expm(-1j * h)[1, 0]) ** 2
    assert 0.48 < p < 0.50000000000001
    return p


def branches(q, order):
    # Given a full starting charge layout, final cuts specify all swaps
    # of unequal charges. Equal-charge rotations drop out after summing
    # the unobserved internal outcomes.
    law = {tuple(q): 1.0}
    for k in order:
        step = {}
        for x, p in law.items():
            y = x[:k] + x[k : k + 2][::-1] + x[k + 2 :]
            assert x not in step and y not in step
            if x == y:
                step[x] = p
                continue
            a, b = sum(x[: k + 1]), sum(y[: k + 1])
            t = odds(a, b)
            step[x] = p * (1 - t)
            step[y] = p * t
        law = step
    return law


def test_terminal_no_binary_crossings():
    for stem in ("binary_left", "binary_right"):
        order = DATA[stem]["order"]
        for i, r in enumerate(DATA[stem]["alternating"]):
            q = [u for i in range(6) for u in (1, -3 if i in r["lower"] else 0)]
            law = branches(q, order)
            assert abs(sum(law.values()) - 1) < 2e-13
            bits = np.array(list(law)) == 1
            unchanged = (
                np.cumsum(bits - (np.array(q) == 1).astype(int), axis=1)[:, order] == 0
            )
            p = np.array(list(law.values())) @ np.cumprod(unchanged, axis=1)
            np.testing.assert_allclose(p, r["stay"][1:], atol=2e-14, rtol=0)
            if stem == "binary_left":
                hits = (unchanged[:, :4] == [True, False, True, False]).all(axis=1)
                measured = np.array(list(law.values())) @ hits
                assert abs(measured - DATA["short_control"]["rates"][i]) < 2e-14
    assert DATA["short_control"]["separation"] > 4.19e-6
    # Without detuning every alternating calibration would agree.
    flat = np.array([0.5**j for j in range(12)])
    assert all(
        np.max(abs(flat - r["stay"])) > 1e-6 for r in DATA["binary_left"]["alternating"]
    )


def test_hidden_pair_logic():
    # Every unlike binary hop giving B_j B_{j+1} is available for every
    # hidden pattern. Also cover all adjacent zero-charge ranks in B.
    ranks = set()
    for row in DATA["binary_left"]["alternating"]:
        ranks_in_word = [i for i in range(6) if i not in row["lower"]]
        for j in range(5):
            if j in ranks_in_word and j + 1 in ranks_in_word:
                ranks.add(ranks_in_word.index(j))
    assert ranks == {0, 1, 2}
