"""Audit the same records independently using the actual offers and censoring."""

from itertools import islice, product
import json
from math import log

import pytest

from ...unison_loom.reader import layout
from ...unison_reply.front import _words
from ...unison_weave.gate import rows
from .. import acquire
from . import read


def saved():
    return json.loads(read.OUT.read_bytes())


def test_archive():
    data = read.read()
    target = saved()
    assert data["sources"] == target["sources"]
    assert (data["openings"], data["writes"], data["count"]) == (32, 140, 41)
    assert data["seats"] == dict(C=10, A=12, B=6, D=13)
    for key in ("both", "receive_at_D", "incoming_at_C"):
        for label in ("fair", "observed"):
            for metric, value in data[key][label].items():
                assert value == pytest.approx(target[key][label][metric])
    got = data["sources"]["202612743"]["gates"]
    assert len(got) == 1 and got[0]["write"] == 2
    assert got[0]["homes"] == [12, 11, 16, 6]
    assert got[0]["words"] == [40, 28] and got[0]["seat"] == "D"


def test_independent_seats_from_offers():
    expected = saved()["sources"]
    for arm, _, (info, tape, _) in islice(acquire.load("fit"), 32):
        observed = expected[str(arm[3])]["gates"]
        edges = {tuple(v): e for e, v in enumerate(layout(info).pair)}
        seats = []
        for k, w in enumerate(_words(info)):
            for c, a, b, d in rows(tape["lab"][k]):
                opening = (w[[c, a, b, d], 0] // 27).tolist()
                if opening not in (
                    [1, 0, 1, 1],
                    [1, 1, 0, 1],
                    [1, 1, 2, 1],
                    [1, 2, 1, 1],
                ):
                    continue

                def pick(x, y):
                    e = edges[tuple(sorted((x, y)))]
                    low, high = tape["lo"][k, e], tape["hi"][k, e]
                    assert low != high
                    return min(x, y) if (low > high) == (2 in opening) else max(x, y)

                center = pick(a, b)
                seat = pick(center, c if center == a else d)
                seats.append((k + 1, [c, a, b, d], "CABD"[[c, a, b, d].index(seat)]))
        assert seats == [(r["write"], r["homes"], r["seat"]) for r in observed]


def test_fair_branch_count_and_censors():
    # Binary choices of side and of each outer comparison. The idle
    # comparison creates no extra outcome distinguishable by this reader.
    branches = [
        (2 if left else 1, 0) if side else (0, 2 if right else 1)
        for side, left, right in product((0, 1), repeat=3)
    ]
    assert all(branches.count(pair) == 2 for pair in set(branches))
    assert len(set(branches)) == 4
    assert len({(c, d == 2) for c, d in branches}) == 4
    assert len({(c > 0, d) for c, d in branches}) == 3
    data = saved()
    for label, size, k, gap in (
        ("both", 4, log(2) / 2, 0),
        ("receive_at_D", 4, 0.75 * log(3), 0),
        ("incoming_at_C", 3, 0, log(3) - 1.5 * log(2)),
    ):
        out = data[label]
        assert out["joint_size"] == size
        assert out["fair"]["K"] == pytest.approx(k)
        assert out["fair"]["gap"] == pytest.approx(gap)
    assert data["both"]["observed"]["H_C_given_D"] < data["both"]["observed"]["K"]


def test_distinguishability():
    assert read.symbol(28) == read.symbol(52) == "received"
    assert read.symbol(30) == read.symbol(50) == "held"
    assert read.symbol(40) == "far"
    with pytest.raises(ValueError):
        read.symbol(22)
