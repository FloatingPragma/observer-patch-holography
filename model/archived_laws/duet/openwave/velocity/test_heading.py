"""Tests for the 336 free histories and the independent return-budget calculation."""

from collections import Counter
import gzip
from itertools import product
import json
from math import log

import pytest

if __package__:
    from . import heading
else:
    import heading


@pytest.fixture(scope="module")
def data():
    return heading.verify()


def test_counts_on_each_holder_clock(data):
    # Independent trace. Follow each sign from the presence of detector
    # answers at a successful handoff. No load setting or price is needed.
    for side, start in enumerate((0, 13)):
        ready = questions = live = steps = 0
        headings = Counter()
        for name, _, _ in heading.SOURCES:
            raw = gzip.decompress((heading.ROOT / (name + ".json.gz")).read_bytes())
            for _, rows, _ in json.loads(raw):
                home, last = start, None
                for kind, k, _, mask, outcome, *tags in rows:
                    incident = (heading.MEMBERS if kind == 1 else heading.PAIRS)[k]
                    if home not in incident:
                        continue
                    questions += 1
                    if not mask & (1 << incident.index(home)):
                        continue
                    ready += 1
                    live += last is not None
                    if kind:
                        continue
                    peer = next(p for p in incident if p != home)
                    if len(tags) == 4:
                        break
                    if heading.OUT[outcome] == "odd":
                        if last is not None:
                            headings[len(tags) == 2, peer == last] += 1
                        if len(tags) == 2:
                            last, home = home, peer
                            steps += 1
                else:
                    raise AssertionError("The sign never cancelled")
        panel = data[("home_0", "home_13")[side]]
        assert (questions, ready, live, steps) == tuple(
            panel[k] for k in ("questions", "ready", "live_ticks", "steps")
        )
        for move, key in ((True, "move_setting"), (False, "hold_setting")):
            assert panel["headings"]["odd"][key] == heading.score(
                headings[move, True], headings[move, False]
            )


def test_back_budget_before_observing_choice():
    # Vary both endpoint changes and the intervening writing independently.
    # This is an algebra check. Some combinations need not be reachable.
    for f, e, de, opposite, old, new, di, dj in product(
        (-1, 1),
        range(-1, 2),
        range(-2, 3),
        (False, True),
        (0, 1, 3),
        (0, 1, 3),
        (-2, 0, 2),
        (-2, 0, 2),
    ):
        cost = (e + f) ** 2 - e**2
        post = (new - cost, old - cost)
        later = (post[0] + di, post[1] + dj)
        if min(*post, *later) < 0:
            continue
        arrival = heading.Arrival(0, 4, 0, f, cost, old, new, di, dj, de)
        direct = (e + de) ** 2 - (e + f + de) ** 2 - 2 * int(opposite)
        assert arrival.veto(opposite) == (min(later) < direct)
        if not de and cost > 0:
            assert not arrival.veto(opposite)


def test_prices_and_missing_records(data):
    pooled = data["pooled"]
    v = pooled["veto"]
    assert (v["joint_returns"], v["vetoes"]) == (7060, 82)
    assert v["omit_faces"] == dict(false_veto=4, missed_veto=45)
    assert v["omit_balances"] == dict(false_veto=15, missed_veto=45)
    assert v["omit_both"] == dict(false_veto=0, missed_veto=82)
    assert pooled["arrivals"]["paid"]["intact"] == heading.score(0, 925)
    assert pooled["arrivals"]["paid"]["rewritten"]["back"] == 45
    assert pooled["arrivals"]["refunded"]["intact"]["back"] == 37
    assert (
        sum(
            pooled["headings"][key]["move_setting"]["signed"]
            for key in heading.CATEGORIES
        )
        == 7
    )


def test_setting_likelihood_and_panels(data):
    counts = data["pooled"]["headings"]["odd"]
    moves = counts["move_setting"]
    holds = counts["hold_setting"]
    assert moves == heading.score(3441, 6248)
    assert holds == heading.score(3457, 6231)
    assert heading.predict(0, moves, holds) == 0
    for edge in data["pooled"]["setting_test"]["interval"]:
        assert heading.predict(edge, moves, holds) == pytest.approx(-log(100), abs=2e-6)
    for left, right in (
        ("early", "later"),
        ("home_0", "home_13"),
        ("double", "vacancy"),
    ):
        for key in ("questions", "ready", "steps", "live_ticks"):
            assert data[left][key] + data[right][key] == data["pooled"][key]
        for panel in (left, right):
            assert data[panel]["headings"]["odd"]["mean"] < 0
