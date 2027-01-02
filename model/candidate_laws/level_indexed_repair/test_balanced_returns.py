"""Checks on the settled openings, including independent deletion and price tests."""

from copy import deepcopy
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).resolve().parent / "experiments" / "clock_crossing" / "common_source"
RETURNS = HERE / "returns"
V = run_path(str(RETURNS / "verify.py"))
B, W, S = V["B"], V["W"], V["S"]
A = run_path(str(RETURNS / "arrivals.py"))


def test_all_openings_and_forecasts():
    V["check"]()


def test_individual_reports_and_priorities():
    A["check"]()


def test_prices_from_the_contact_map():
    """Calculate each cost without any payments or monitor columns."""
    solve = run_path(str(HERE / "period.py"))["solve"]
    graph = B["load"]()[0]["graph"]
    matrix = [[3*(i == j)-row.count(j) for j in range(len(graph))]
              for i, row in enumerate(graph)]
    for cycle, d in ((B["CYCLE"], B["load"]()[2]), (A["RING"], B["read"]("priority")[0])):
        prices = []
        for u, v in zip(cycle, cycle[1:]+cycle[:1], strict=True):
            potential = solve(matrix, [6480*((i == u)-(i == v)) for i in range(len(graph))])
            prices.append(potential[u]-potential[v])
        assert sum(prices[::2])-sum(prices[1::2]) == 80
        trials = d["trials"] if "trials" in d else B["read"]("cycle")
        assert prices == B["cycle_prices"](d, trials, cycle)


@pytest.mark.parametrize("index", [0, 5, 8, 11])
def test_delete_the_whole_receiver_before_indexing(index):
    d = B["load"]()[index]
    books = B["records"](d)
    owners, links, offers = W["prepare"](books)
    for u in (3, 21):
        slots = d["intake"][u]
        expected = W["forecast"](u, slots, owners, links, offers[u])
        other = books.copy()
        other[u] = ([], {}, {})
        nodes, arcs, available = W["prepare"](other, omit=u)
        assert u not in nodes
        prediction = W["forecast"](u, slots, nodes, arcs, available[u])
        assert prediction == expected
        assert W["score"](prediction, books[u])["cross"] > 0


def test_altered_report_and_missing_instrument():
    d = B["read"]("priority")[0]
    base = B["load"]()[0]
    case = deepcopy(d)
    case["readers"][0]["reports"][1][3] += 1
    with pytest.raises(AssertionError):
        A["arrivals"](case, base, False, False)
    with pytest.raises(AssertionError):
        A["arrivals"](d, base, True, False)
    d["readers"].pop()
    with pytest.raises(AssertionError):
        A["arrivals"](d, base, False, False)


def test_wrong_label_or_payer_at_a_sealed_station():
    data = B["load"]()[0]
    books = B["records"](data)
    owners, links, offers = W["prepare"](books)
    blocks = W["forecast"](3, data["intake"][3], owners, links, offers[3])
    key = offers[3][0][0]
    n, mask = books[3][1][key]
    books[3][1][key] = n, mask ^ 1
    with pytest.raises(AssertionError):
        S["network"](books)
    with pytest.raises(AssertionError):
        W["score"](blocks, books[3])
    books[3][1][key] = n, mask
    groups = books[3][0]
    i = next(i for i, (credit, _) in enumerate(groups) if credit == n)
    groups[i] = n, tuple(-1 if u == key[0] else u for u in groups[i][1])
    with pytest.raises(AssertionError):
        W["score"](blocks, books[3])


def test_sharp_bound_with_different_clocks_and_nonlinear_cost():
    solver = A["P"]
    # Allow every observer its own baseline and its own positive increment.
    intervals = {
        (a, b): [3+i//2+int(b)+(i//2+2)*(a ^ (i % 2)) for i in range(16)]
        for a, b in solver["SETTINGS"]
    }
    response = [x*x for x in (4212, 4212, *A["REGISTERED"][2:])]
    gap = 4202**2-4122**2
    assert solver["verify"](intervals, response) == gap/16
    # A perturbation to only one setting changes only one complementary pair.
    intervals[False, True][1] += 1
    assert solver["verify"](intervals, response) == (2*gap+1)/32


def test_native_enclosures_on_two_complete_level_one_openings():
    run_path(str(RETURNS / "nested.py"))["check"]()


def test_arbitrary_gap_bands_against_integer_constraints():
    clocks = run_path(str(RETURNS / "bands.py"))
    rows = list(combinations_with_replacement(range(4), 3))
    bands = list(product(((1, 1), (1, 2), (2, 2)), repeat=2))
    outcomes = set()
    for a, b in product(rows, repeat=2):
        if not clocks["valid"](a, b):
            continue
        for first, second in product(bands, repeat=2):
            prediction = clocks["fits"](a, b, first, second)
            direct = clocks["dates"](a, b, first, second)
            assert prediction == (direct is not None)
            outcomes.add(prediction)
    assert outcomes == {True, False}
    assert not clocks["valid"]([0, 1, 0], [0, 1])
    assert not clocks["valid"]([1], [1])
    assert not clocks["valid"]([0], [2])


def test_retiming_after_the_first_interval():
    books = B["records"](B["load"]()[0])
    edges, _, _, _, _, _, height = S["forest"](books)
    cut = height[3, 30]
    for before, after in ((1, 1), (2, 1), (7, 1), (1, 7)):
        t = {u: before*min(h-cut, 0)+after*max(h-cut, 0) for u, h in height.items()}
        assert all(t[v] > t[u] for u, v in edges)
        for u, (groups, _, _) in enumerate(books):
            times = [t[u, i] for i, _ in groups]
            assert all(y > x for x, y in zip(times, times[1:]))
        assert t[3, 30]-t[3, 29] == 2*before
        assert t[3, 39]-t[3, 38] == 4*after
