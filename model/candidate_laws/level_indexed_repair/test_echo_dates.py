"""Check both sides of clock transfer on the signed reports and short histories."""
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

import pytest

HERE = (Path(__file__).parent / "experiments" / "collective_current"
        / "two_remaining" / "echo")
V = run_path(str(HERE / "verify.py"))
D = V["D"]


def test_all_short_histories():
    # The oracle checks mutual precedence directly, without composing returns.
    accepted = cycles = 0
    for m, n in product(range(6), repeat=2):
        for a in combinations_with_replacement(range(n + 1), m):
            for b in combinations_with_replacement(range(m + 1), n):
                if any(j and b[j - 1] >= i for i, j in enumerate(a, 1)):
                    cycles += 1
                    continue
                D["fit"](list(a), list(b))
                accepted += 1
    assert (accepted, cycles) == (36099, 74934)
    for pair in (([1], [1]), ([1, 0], [0]), ([2], [0]), ([0], [-1])):
        with pytest.raises(AssertionError):
            D["fit"](*pair)


def test_adversarial_intakes():
    # h counts issues to the next payment to B. u bounds the lead of A
    # over the mark at j. v counts guaranteed B issues carrying j.
    # Before A dispatches in the intake containing j, its lead over
    # its preceding direct mark is at most 3-h.
    todo = []
    for h, n in product((1, 2, 3), range(4)):
        u = 3 - h
        if n < h:
            todo.append((h - n, u + n, 1))
        else:
            # The direct payment is processed either by j or after j.
            todo.append((h + 3 - n, 0, 1))
            todo.append((h + 3 - n, u + n, 2))
    reached = set()
    while todo:
        h, u, v = todo.pop()
        assert 1 <= h <= 3 and u <= 7
        if (h, u, v) in reached:
            continue
        reached.add((h, u, v))
        if v >= 3:
            continue
        assert u <= 5
        # While B has not paid back, A can take only two other payments.
        for n in range(3):
            visit = int(n >= h)
            todo.append((h - n + 3 * visit, u + n, v + visit))
    assert max(u for h, u, v in reached) == 7
    assert max(u for h, u, v in reached if v < 3) == 5


def test_reported_examples():
    for rec in V["records"]():
        if not rec["reverse_priority"]:
            continue
        arms = dict(zip(rec["observers"][1:], rec["pairs"], strict=True))
        key = rec["level"], rec["seed"]
        if key == (0, 6504):
            for peer, j, p, q in ((3, 5, 0, 6), (5, 6, 3, 5),
                                  (5, 55, 54, 61), (3, 58, 57, 59)):
                assert D["spans"](*arms[peer])[j - 1] == (p, q, j)
        if key == (1, 6505):
            a, b = arms[7]
            spans = D["spans"](a[3::8], [(x + 4) // 8 for x in b])
            assert spans[376] == (46, 49, 377)
            assert spans[8] == (1, 2, 9)
        if key == (2, 6603):
            for peer, j, p, q in ((65, 915, 932, 940), (33, 948, 927, 936),
                                  (7, 709, 703, 713)):
                assert D["spans"](*arms[peer])[j - 1] == (p, q, j)


def test_fixed_delivery_spread():
    run_path(str(HERE / "intervals.py"))["verify"]()
    run_path(str(HERE / "direct.py"))["verify"]()


def test_transfer_and_forecasts():
    groups, waits, scale, cross = V["verify"]()
    assert [g[1] for g in groups] == [27, 35, 36]
    assert [g["fits"] for g in groups] == [9, 1, 0]
    assert [g["three"] for g in groups] == [1, 0, 0]
    assert sum(g["marks"] for g in groups) == 228486
    assert [sum(g[k] for g in groups) for k in ("intake", 2, 4, 8)] == [86, 89, 22, 0]
    assert [(w["arrived"], w["absent"]) for w in waits] == [
        (114000, 84), (63500, 42), (63428, 56)]
    assert [waits[1]["sharp", s] for s in range(3)] == [16, 4, 8]
    assert scale == {(9, False): 540, (8, False): 463, (8, True): 17, "sparse": 90}
    assert cross == {
        "outside": 201374794, "inside": 200440811, "ties": 1205411,
        "samples": 126968, "arrived": 126830, "absent": 138, "exact": 0,
        "miss": 119699, "late": 5301,
        "resolved": 128006, "remaining": 1077405, "limit": 5, "tight_exact": 0,
    }
