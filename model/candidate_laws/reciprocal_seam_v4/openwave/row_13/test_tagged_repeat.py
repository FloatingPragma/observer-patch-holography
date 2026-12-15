"""All occupancy histories, witnessed phase sensitivity and paid comparisons."""

from fractions import Fraction as F
import json

import numpy as np
import pytest
from scipy.linalg import eigvalsh

from . import tagged_repeat as m

DATA = json.loads(m.OUT.read_bytes())
OLD = json.loads(m.first.OUT.read_bytes())


def gap(positions):
    return all(positions[i + 1] > positions[i] + 1 for i in (2, 5))


def test_two_openings_keep_the_same_groups():
    h, slots = m.first.n.chart()
    assert DATA["manifest"] == OLD["manifest"]
    assert DATA["holders"] == h[442:] and DATA["slots"] == slots[442:].tolist()
    first = {tuple(x for x in range(446, 456) if x != hole) for hole in range(446, 456)}
    for n in range(1, 10):
        if n == 9:
            assert all(444 not in o for o in first)
        for k in np.flatnonzero(slots == 1 + (n - 1) % 7):
            if k < 443:
                continue
            first |= {
                tuple(sorted(set(o) ^ {k, k + 1}))
                for o in first
                if (k in o) != (k + 1 in o)
            }
    assert len(first) == 58
    starts = sorted(o for o in first if gap(o))
    assert {tuple(sorted(set(range(444, 456)) - set(o))) for o in starts} == {
        (444, 448, 452),
        (445, 448, 452),
    }
    # Exhaust histories. No classical probabilities are ascribed to them.
    endings = set()
    for start in starts:
        history = [(start, True, False, ())]
        for n in range(10, 17):
            for edge in np.flatnonzero(slots == 1 + (n - 1) % 7):
                k = int(edge)
                if k < 441:
                    continue
                out = []
                for o, kept, crossed, moves in history:
                    crosses = k in o and k + 1 in o and o.index(k) in (2, 5)
                    out.append((o, kept, crossed or crosses, moves))
                    if (k in o) != (k + 1 in o):
                        p = tuple(sorted(set(o) ^ {k, k + 1}))
                        out.append((p, kept and gap(p), crossed, moves + (k,)))
                history = out
        successes = 0
        for o, kept, crossed, moves in history:
            endings.add(o)
            cave = 445 in moves and 446 in moves
            assert gap(o) == (
                not set(moves) & {451, 452, 447} and (448 not in moves or cave)
            )
            if gap(o):
                assert kept and not crossed
                successes += 1
        assert successes == (19 if 445 not in start else 2)
    assert len(endings) == 168 and sum(map(gap, endings)) == 19
    assert endings.issubset(m.cone(slots))


def test_unequal_contact_bounds():
    from flint import arb

    g = arb.pi() / 4
    for x in range(28):
        d = arb(x) / 216
        w = (g * g + d * d).sqrt()
        stay = 1 - (g * w.sin() / w) ** 2
        assert stay < arb(50272) / 100000
        assert x == 0 or stay > arb(1) / 2

    def limits(r):
        return F(1, 16) + (1 - r) ** 3 / 8, r**3 * (1 + 3 * r) / 4

    assert limits(F(1, 2)) == (F(5, 64),) * 2
    lo, hi = limits(F(50272, 100000))
    assert lo > F(7787, 100000) and hi < F(7967, 100000)


@pytest.mark.parametrize("side", ["N", "P"])
def test_replay(side):
    _, slots = m.first.n.chart()
    obs = m.replay(side, slots)
    raw = DATA[side]
    assert obs.keys() == raw.keys()
    for k, a in obs.items():
        assert np.max(abs(np.array(m.t.facts(a)) - raw[k])) <= 1
    assert raw["first"] == OLD[side]["free_both"]
    # B9 has the same mean as the original calculation, plus the two extra prefix cuts.
    shift = np.eye(2) * (18 / 108 if side == "P" else 0)
    assert (
        np.max(
            abs(
                np.array(m.t.facts(obs["before"] - shift))
                - OLD[side]["free_prices"][-1]
            )
        )
        <= 1
    )
    assert min(eigvalsh(obs["tag_price"], obs["first"])) > 3 * np.pi / 4 + 14 / 108 + (
        27 / 108 if side == "P" else 0
    )

    def interval(key, sub="", given=False):
        return eigvalsh(
            obs[key] - (obs[sub] if sub else 0), obs["first"] if given else None
        )

    def inside(v, lo, hi):
        assert lo < v[0] <= v[-1] < hi

    if side == "N":
        inside(interval("repeat"), 0.000483, 0.001147)
        inside(interval("repeat", given=True), 0.078133, 0.078140)
        inside(interval("marked", "unmarked"), 0.000729, 0.001489)
        inside(interval("after", "before"), 0.00993, 0.01836)
        inside(interval("marked_end", "input"), 0.40384, 0.49628)
        inside(interval("marked_end", "free_end"), 0.01572, 0.03277)
        inside(interval("tag_price", given=True), 2.57956, 2.60565)
        inside(interval("yes_end", "tag_price", True), -0.03876, 0.00500)
    else:
        inside(interval("repeat"), 0.000331, 0.000893)
        inside(interval("repeat", given=True), 0.078128, 0.078132)
        inside(interval("marked", "unmarked"), -0.000441, 0.001181)
        assert raw["marked"][0] - raw["unmarked"][0] > 400000000
        assert raw["marked"][3] - raw["unmarked"][3] < -400000000
        inside(interval("after", "before"), 0.00610, 0.01514)
        inside(interval("marked_end", "input"), 0.62164, 0.67789)
        inside(interval("marked_end", "free_end"), 0.01071, 0.02828)
        inside(interval("tag_price", given=True), 2.78468, 3.02068)
        inside(interval("yes_end", "tag_price", True), -0.19817, 0.05095)
    gain = interval("yes_end", "tag_price", True)
    assert gain[0] < 0 < gain[1]
    # Repeat once on N without any electric price. No change to occupied stocks.
    if side == "N":
        ctrl = m.replay(side, slots, electric=False)
        assert min(eigvalsh(ctrl["first"])) > 0.001
        np.testing.assert_allclose(
            ctrl["repeat"], ctrl["first"] * 5 / 64, atol=3e-12, rtol=0
        )
