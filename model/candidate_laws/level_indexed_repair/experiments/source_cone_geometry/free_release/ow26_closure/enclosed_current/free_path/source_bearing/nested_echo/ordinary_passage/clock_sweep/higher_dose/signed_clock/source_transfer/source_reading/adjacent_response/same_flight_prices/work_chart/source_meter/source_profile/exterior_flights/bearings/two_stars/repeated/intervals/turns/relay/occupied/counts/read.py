"""Two paid enclosures test clocks that price each completed operation."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

RELAY = run_path(str(Path(__file__).resolve().parents[1] / "read.py"))
ARMS = ("3,3,0,0,0", "4,0,1,0,1")
PRICES = ((1, 1, 16, 28, 1, 1), (3, 3, 8, 28, 3, 3))
# Endpoints alternate between matched payments and increasing local order.
EARLY = ((7, 440), (16, 435), (16, 440), (7, 443))
LATE = (
    (16, 1182), (33, 1061), (33, 1064), (52, 985), (52, 986), (35, 1052),
    (35, 1053), (18, 1152), (18, 1155), (7, 1195), (7, 1198), (0, 945),
    (0, 948), (5, 803), (5, 804), (14, 823), (14, 824), (29, 995),
    (29, 998), (16, 1185),
)


def enclosures(books, sent):
    for path in (EARLY, LATE):
        for start, end in zip(path[::2], path[1::2], strict=True):
            assert sent[start] == end
        for (x, i), (y, j) in zip(path[1:-1:2], path[2::2], strict=True):
            assert x == y and i < j

    def word(start, end):
        # Local operations are one-based. Omit the left endpoint only.
        u, i = start
        v, j = end
        assert u == v and i < j
        return bytes(books[u][i:j])

    outer7 = word(EARLY[0], EARLY[-1])
    inner16 = word(EARLY[1], EARLY[2])
    outer16 = word(LATE[0], LATE[-1])
    inner7 = word(LATE[9], LATE[10])
    assert (outer7, inner16) == (bytes([2, 0, 4]), bytes([4, 5, 0, 1, 2]))
    assert (outer16, inner7) == (bytes([5, 2, 4]), bytes([2, 4, 0]))
    assert Counter(outer7) == Counter(inner7)
    assert Counter(inner16) == Counter(outer16) + Counter([0, 1])
    return (len(EARLY) + len(LATE)) // 2


def controls(books, sent):
    base = RELAY["BASE"]
    _, incoming, todo = base["project"](books, sent, (7, 16))
    assert books[16][:8] == bytes([3, 2, 3, 4, 5, 0, 1, 2])
    assert sent[7, 2] == (16, 1) and sent[16, 2] == (7, 6)
    ratios = []
    for price in PRICES:
        # Keep only 7's occupied prefix fixed. Every operation at 16 is dated.
        dates = {(7, i): 8*(i-2) for i in range(1, 441)}
        dates[16, 1] = 24 - price[2]
        for i, code in enumerate(books[16][1:], 2):
            dates[16, i] = dates[16, i-1] + price[code]
        assert dates[16, 2] == 24
        assert all(dates[16, 2+6*j] == 24+48*j for j in range(87))
        base["extend"](todo, dates, sent, incoming, 0, strict=True)
        wait = dates[16, 2] - dates[16, 1]
        period = dates[16, 8] - dates[16, 2]
        ratios.append(Fraction(wait, period))
    assert ratios == [Fraction(1, 3), Fraction(1, 6)]
    return tuple(ratios)


def check():
    data = RELAY["load"](RELAY["HERE"], RELAY["DIGEST"])
    results = []
    for arm in ARMS:
        books, sent = RELAY["PILOT"]["replay"](data[arm], "pilot", amount=2)
        results.append((len(sent), enclosures(books, sent), controls(books, sent)))
    assert results[0] == results[1]
    return len(results), *results[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
