"""Intervention, clock obstruction and withheld appointments on physical windows."""

from collections import Counter
from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).parent / "experiments/collective_current/two_remaining"
panel = run_path(str(HERE / "bypass.py"))
local = panel["local"]
crossing = local["crossing"]


def test_changing_one_branch_at_a_time():
    results = crossing["audit"]()
    for seed, row in results.items():
        expected = {key: (3, 3, 3) for key in crossing["trial"]["SETTINGS"]}
        if seed == 83402:
            expected["E"] = (2, 3, 3)
        if seed == 83405:
            expected.update(none=(3, 2, 3), D=(2, 3, 2))
        assert row == expected
    assert crossing["contrasts"](results[83405]) == ((1, 0), (-1, -1), (1, 0))


def test_external_reader_and_wrong_arm():
    row = crossing["archive"]()[83405]
    words = {u: s + row["copies"]["D"][u] for u, s in row["head"].items()}
    assert crossing["outside"](123586, 150, words["123586"]) == (
        (123591, 123609, 129317), (123591, 129317))
    with pytest.raises(ValueError):
        crossing["outside"](123586, 150, row["head"]["123586"])
    words["123586"] = row["head"]["123586"] + row["copies"]["Y"]["123586"]
    with pytest.raises(AssertionError):
        crossing["verify"](83405, "D", words)


def test_same_two_external_returns():
    result = Counter()
    z, peer = 123586, 129317
    for seed, key, books in local["funded"]():
        result.update(local["audit"](books))
        if seed == 83405:
            start = crossing["locate"](books[z], 150)
            for i, n, credit in ((start, 51, 153), (start + 1, 52, 156)):
                assert dict(books[z].dispatch[i])[peer] == n
                j = crossing["delivery"](books, z, i, peer)
                assert books[peer].intakes[j].credit == credit
                assert dict(books[peer].dispatch[j])[z] == n
                assert crossing["delivery"](books, peer, j, z) == i + 1
    assert result == Counter(tested=8126, credit_wrong=1394, anchors=180, undated=90)


def test_additive_clocks_excluded_at_the_split():
    books = local["pilot"]()
    x, a = local["RING"][:2]
    assert local["exclusion"](books) == ((24, 27), (14, 41), (0, 0, 1, 0, 0, 0))
    assert books[x].near[2] == 123637
    # Reconstruct each inequality separately in payer names, keeping negative counts.
    net = Counter()
    for u, v, n, send, receive in [(x, a, 24, 70, 75), (x, a, 27, 79, 84),
                                   (a, x, 14, 40, 37), (a, x, 41, 119, 111)]:
        i = books[u].paid[v][n - 1]
        j = crossing["delivery"](books, u, i, v)
        for h, k, credit, sign in ((u, i, send, 1), (v, j, receive, -1)):
            assert books[h].intakes[k].credit == credit
            for tick in books[h].intakes[:k + 1]:
                for payer, _ in tick.tickets:
                    net[h, payer] += sign
    assert net == Counter({(x, 123637): 1})


def test_each_hidden_contact_in_both_batches():
    for repeat, total, misses, credit, unresolved in (
            (False, 3271, 41, 2068, 2), (True, 3281, 43, 2046, 0)):
        short, pooled = Counter(), Counter()
        for seed, books in local["fresh"](repeat):
            short.update(local["audit"](books))
            counts, ties = panel["audit"](books)
            pooled.update(counts)
            assert len(ties) == (2 if seed == 83506 else 0)
            assert all(row[-1] == [52, 53] for row in ties)
            if seed == 83502:
                assert local["exclusion"](books) == ((19, 32), (22, 32), (0, 0, 1, 0, 0, 0))
        assert short == Counter(tested=total, anchors=72, undated=36,
                                wrong=misses, credit_wrong=credit)
        assert pooled == Counter(tested=total, anchors=72, single=total - unresolved,
                                 recovered=misses, two_by_order=total)


def test_hidden_edge_and_contradiction():
    books = local["pilot"]()
    x, a = local["RING"][:2]
    lengths, links = panel["redact"](books, {x, a})
    assert all({u, v} != {x, a} for (u, _), (v, _) in links)
    # Deleting both sets of ticket ordinals must leave identical reader inputs.
    for u, v in ((x, a), (a, x)):
        books[u].paid[v].clear()
        books[u].received[v].clear()
    assert panel["redact"](books, {x, a}) == (lengths, links)
    with pytest.raises(AssertionError):
        panel["bounds"](lengths, links + [links[0][::-1]])
    with pytest.raises(AssertionError):
        panel["bounds"]({x: 2, a: 1}, [((x, 0), (a, 0)), ((x, 1), (a, 0))])
