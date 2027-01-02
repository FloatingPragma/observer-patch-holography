"""Test the five local intervals after 16 hears from 33. Standard library only."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PILOTS = HERE.parent / "pilots"
P = run_path(str(PILOTS / "read.py"))


def purchases(words, roster, sink):
    """Match the two excursions, including the detour under first12 parked."""
    root = PILOTS.parents[2]
    previous = P["BAL"]["archived"](root / "books.json.gz")
    actual = P["BAL"]["archived"](root / "exterior_balance" / "books.json.gz")
    B = P["B"]
    classes = Counter()
    for cut, runs in actual["cuts"].items():
        for name, arm in runs.items():
            stages = (
                previous["cuts"][cut]["prefix"],
                *(m["books"] for m in arm["meters"]),
                arm["suffix"],
            )
            assert all(not B["local"](stages, h) for h in (16, 33, 29))
            probe = arm["probes"]["7"]["books"]
            trip, _ = B["ROUTE"](7, probe, roster, sink)
            pos = trip.index(16)
            assert trip[pos - 1 : pos + 7] == [7, 16, 33, 16, 7, 18, 7, 0]
            end = trip.index(33, pos + 2)
            path = tuple(trip[pos + 2 : end + 1])
            classes[path] += 1
            if (cut, name) == ("first12", "parked"):
                assert path == (16, 7, 18, 7, 0, 3, 10, 3, 0, 5, 0, 7, 16, 29, 16, 33)
            else:
                assert path == (16, 7, 18, 7, 0, 7, 16, 29, 16, 33)
            # Positive means receive. These identify the tickets on each local book.
            for h, first, signed in (
                (16, 173, [7, -33, 33, -7, 7, -29, 29, -33]),
                (33, 109, [16, -16, 16]),
                (29, 211, [16, -16]),
                (7, 201, [-16, 16, -18, 18, 0, 0, -16]),
            ):
                offset = first - 1 - len(words[h]) - len(B["local"](stages, h))
                assert offset == (2 if h == 7 and pos == 3 else 0)
                raw = B["local"]((probe,), h)[offset : offset + len(signed)]
                assert [
                    (-1 if x < 3 else 1) * roster[h][x >= 3][x % 3] for x in raw
                ] == signed
                if h == 7:
                    assert [x >= 3 for x in raw[4:6]] == [False, True]
    assert sorted(classes.values()) == [1, 9]
    print("Purchases at 7, by path from 16[175] to 33[111]", dict(classes))


# Changes to the prior illustrative table, found by linear feasibility.
ALT = {
    (16, (29, -7, 7)): 17,
    (16, (-7, 7, -29)): 1,
    (16, (-29, 29, -33)): 17,
    (16, (7, -7, 29)): 11,
    (16, (-33, 29, -7)): 2,
    (16, (7, 33, -7)): 38,
    (16, (29, -7, -29)): 11,
    (16, (-7, 29, 33)): 16,
    (16, (-33, -7, 7)): 11,
    (16, (7, -29, 7)): 53,
    (16, (-29, 29, 33)): 8,
    (16, (-7, 7, 33)): 6,
    (33, (16, -54, 16)): 41,
    (33, (16, -52, 16)): 39,
    (33, (54, -52, 16)): 39,
    (33, (-54, -52, 16)): 73,
}


def rates(prefix, tests, direct, orders, changes, shift, expected):
    prices = {**P["PRICES"], **changes}
    assert min(prices.values()) > 0

    def date(h, i):
        return P["date"](prefix, h, i, prices) + (shift if h == 33 else 0)

    assert all(date(*v) - date(*u) == 12 for u, v in direct)
    assert all(date(*v) - date(*u) >= 12 for u, v in orders)
    assert date(33, 87) - date(33, 86) == 45
    assert date(16, 150) - date(16, 145) == 21
    vectors = []
    for buyer, end in tests:
        if buyer != 7:
            continue
        P["repeat"](prefix, end)
        assert P["date"](end, 33, 111, prices) - P["date"](end, 33, 110, prices) == 45
        gaps = tuple(prices.get((16, k), 1) for k in P["contexts"](end[16], 175, 180))
        assert gaps == expected and sum(gaps) == 21
        vectors.append(gaps)
    assert len(vectors) == 10
    a, b, c, d, e = expected
    print(
        "46 earlier direct legs, 274 causal bounds. Durations",
        expected,
        "last-gap test",
        e > 2 * (a + b) + c,
    )
    return e > 2 * (a + b) + c


def controls():
    # At H=8 the terminal coefficient is too small, at 9 strictly greater.
    for h in (8, 9):
        assert (F(3 * h - 1, (h + 1) ** 2) > F(2, h - 1)) == (h == 9)
    # In the previous kinematic escape even the optimistic n-momentum cap fails.
    w = F(51, 50)
    h, _, _ = P["collision"](w)
    q = 3 / (w * w)
    p = (q - 1 / q) / 2
    assert h == F(6633, 101) and q > 1
    assert 3 * p / h < F(5, 12)  # v=5/13 has spatial four-velocity 5/12.
    print("The imposed boost at H=6633/101 exceeds even 3p/H.")


def check():
    prefix, tests, WORDS, roster, SINK = P["records"]()
    direct, orders = P["links"](WORDS, roster, SINK)
    P["pilots"](prefix, direct)
    purchases(WORDS, roster, SINK)
    assert not rates(prefix, tests, direct, orders, {}, 0, (1, 1, 17, 1, 1))
    assert rates(prefix, tests, direct, orders, ALT, 9, (1, 1, 1, 1, 17))
    controls()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
