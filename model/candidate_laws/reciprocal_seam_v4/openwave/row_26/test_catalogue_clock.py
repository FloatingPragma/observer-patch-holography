"""Dependency reconstruction and two full four-clock controls."""

from fractions import Fraction as F
from itertools import permutations
import json

from . import catalogue_clock as m


def test_catalogue():
    out = m.run()
    assert out == json.loads(m.OUT.read_bytes())
    assert out["conditional"] + out["unheard"] + out["last_only"] == 164592
    assert out["conditional_below_central_light_ticks"]["0.001"] == 138431
    assert out["panel_four_events"] == 44670
    assert out["measured_mass"] is out["rest_energy"] is None
    assert all(m.bound(d) is None for d in (None, -1, 0, 1, 13952))
    assert m.bound(13951)["mass_length_upper"] == 1
    for row in out["examples"]:
        d = row["arrivals"][0]
        assert row["J"] == 13952 - d
        assert (
            F(row["open_bounds"]["mass_length_upper"])
            == m.bound(d)["mass_length_upper"]
        )


def test_all_initial_contacts_in_a_finite_cone():
    # Path 0..9 with a tied fork, switch of suppliers and a terminal branch.
    adj = [
        [1, 10],
        [0, 2, 11],
        [1, 3, 10],
        [2, 4],
        [3, 5],
        [4, 6],
        [5, 7],
        [6, 8],
        [7, 9],
        [8],
        [0, 2],
        [1],
    ]
    for reverse in (False, True):
        holds = [{v} for v in range(len(adj))]
        parents = {(i, 0): set() for i in range(len(adj))}
        first = {0: 0}
        for n in range(1, 10):
            step = [h.copy() for h in holds]
            for i, neighbours in enumerate(adj):
                seen = set()
                for k in [i] + neighbours[:: (-1 if reverse else 1)]:
                    step[i].update(holds[k])
                    if (k, n - 1) in parents:
                        seen.update(parents[k, n - 1] | {(k, n - 1)})
                if step[i] != holds[i]:
                    parents[i, n] = seen
            for i in step[0] - holds[0]:
                first[i] = n
            holds = step
        assert len(first) == len(adj)
        for i, d in first.items():
            if i == 0:
                continue
            for j in range(10 - d):
                assert (i, j) in parents[0, j + d] and (i, j) not in parents[
                    0, j + d - 1
                ]
                if j < d:
                    assert (0, 0) not in parents[i, j]


def test_full_four_clock_sandwich():
    _, peer, _ = m.records()
    d = F(3728) - F(1, 2)
    radius = F(".9999")
    speed = F(".999")
    bend = F(8, 10**6)
    assert (4 * (1 - speed)) ** 2 / 2 == bend
    lengths = {
        (0, 4): d,
        (0, 5): d - radius,
        (0, 6): d + radius,
        (4, 5): radius,
        (4, 6): radius,
        (5, 6): 2 * radius,
    }
    for h in (F(0), F(".000195")):
        # 1<=z<=1/sqrt(1−h) since receiver C is outside.
        top = F("1.00009752")
        assert top**2 * (1 - h) > 1 and 1 - 3 * h / 2 > speed
        if h:
            weight = m.bound(3728)["mass_length_upper"]
            assert F(".0000974807") < h * radius / (2 * top) < weight < F(".000097841")
            assert h * radius / (2 * top) > F(".996") * weight
        # Affine in the lapse ratio and emission index separately.
        for z in (F(1), top):

            def time(i, n):
                return F(n) if i == 0 else z * n - (z - 1) * 5119

            for i, j in permutations((0, 4, 5, 6), 2):
                pair = tuple(sorted((i, j)))
                hi = lengths[pair]
                lo = hi - bend if pair in ((0, 6), (5, 6)) else hi
                D = peer["direct_records"][i][j]
                for delta in (D - 1, D):
                    last = min(
                        peer["productive_ticks"][i], peer["productive_ticks"][j] - delta
                    )
                    for n in (0, last):
                        diff = time(j, n + delta) - time(i, n)
                        if delta == D:
                            assert diff >= hi
                        else:
                            assert diff < lo
