"""Read matched payment books and predict the terminal comparisons from prior remote bits."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
P = HERE.parents[1]
WORK = HERE.parent / "angular_aperture/work/books.json.gz"
GAIN = 2**23 - 1
FIELDS = ("Re+", "Im+", "Re-", "Im-")


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def paired(books, rosters):
    sent, received = Counter(), Counter()
    for key, data in books.items():
        u, peers = int(key), rosters[key]
        for w in bytes.fromhex(data):
            assert 0 <= w < 6
            if w < 3:
                sent[u, peers[w]] += 1
            else:
                received[sorted(peers)[w - 3], u] += 1
    assert sent == received
    return sent


def incoming(books, roster, who):
    return [sorted(roster[str(who)])[w - 3] for w in bytes.fromhex(books.get(str(who), ""))
            if w >= 3]


def bit(books, roster):
    pairs = paired(books, roster)
    assert pairs == Counter((u, v) for u in (160, 1606) for v in roster[str(u)])
    assert books["1601"] in ("0304", "0403")
    return {(160, 1606): True, (1606, 160): False}[tuple(incoming(books, roster, 1601))]


def signed(pages):
    total = 0
    assert len(pages) == 24
    for i, run in enumerate(pages):
        payers = [page["priority"][w - 3] for page in run for w in bytes.fromhex(page["words"]) if w >= 3]
        total += {(2766, 2442, 2446): 1, (2442, 2766, 2446): 0}[tuple(payers)] << i
    return total - (1 << 24) if total >= 1 << 23 else total


@cache
def calibrated(dwell):
    pages = load(P / "energy/flight/quadratures.json.gz")["readerPages"]
    key = {4: "short/locked4", 5: "short/local5"}[dwell]
    codes = tuple(signed(pages[key][axis]) for axis in ("cosine", "sine"))
    assert codes == {4: (7423474, -3906502), 5: (6897167, -4774706)}[dwell]
    x, y = (Q(code, GAIN) for code in codes)
    assert x*x + y*y <= (1 + Q(1, GAIN))**2
    half = Q(1, 2 * GAIN)
    variance = 1 - (x - half)**2 - (y + half)**2
    assert x > half and y < -half and variance > 0
    return x, y, variance


@cache
def moment(dwell, k):
    """Rational coordinate center and a common rigorous radius for moment k."""
    x, y, variance = calibrated(dwell)
    a, b = Q(1), Q(0)
    for _ in range(k):
        a, b = x*a - y*b, y*a + x*b
    # |EX - c| <= 1/G since each coordinate has half-code uncertainty.
    # |EX^k - (EX)^k| <= binom(k,2) Var(X), with |X|=1.
    rounding = Q(k, GAIN) * (1 + Q(1, GAIN)) ** max(0, k - 1)
    return a, b, rounding + k*(k - 1)//2 * variance


def threshold(center, radius, cut):
    assert abs(center - cut) > radius
    return center > cut


def gap_power(gap):
    center, spread = Q(4), Q(0)
    for j in range(1, 4):
        re, _, radius = moment(4, j*gap)
        center += 2*(4 - j)*re
        spread += 2*(4 - j)*radius
    return center, spread


def work_prices():
    old = load(WORK)
    prices = {}
    for condition in ("flight/2/1/2", "standard/1", "standard/0"):
        complete = []
        for q in range(3):
            run = old["cases"][f"{condition}/{q}"]
            tickets = paired(run["closed"], old["rosters"])
            assert tickets[185, 162] == 1
            complete.append(tickets[167, 162])
        prices[condition] = complete.index(1)
    assert list(prices.values()) == [1, 1, 2]
    return old, prices


def verify():
    raw = load(HERE / "books.json.gz")
    cases, r = raw["cases"], raw["rosters"]
    old, prices = work_prices()
    assert cases["flight/0"]["capture"] == old["cases"]["flight/2/1/2/0"]["capture"]
    total = 0
    for key, row in cases.items():
        source, raw_gap = key.split("/")
        gap = int(raw_gap)
        captured = paired(row["capture"], r)
        assert captured.total() == {"flight": 16, "replacement": 1, "deposit": 0, "blank": 0}[source]
        start = int(source in ("flight", "replacement"))
        assert captured[417, 160] == start and captured[1940, 2035] == int(source == "flight")
        assert not captured[167, 160]
        for u, tape in row["capture"].items():
            assert row["science"][u].startswith(tape)
        tape = incoming(row["science"], r, 160)
        events = [417 if gap and n in (gap, 2*gap, 3*gap) else 167 for n in range(1, 40 if gap else 14)]
        assert tape == [417]*start + events
        if gap:
            assert Counter(tape) == {417: 4, 167: 36}
        extra = Counter((payer, v) for payer in events for v in r[str(payer)])
        assert paired(row["science"], r) == captured + extra
        assert not incoming(row["science"], r, 1601)
        if gap:
            center, radius = gap_power(gap)
            expected = dict(power_low=threshold(center, radius, Q(1, 2)),
                            power_high=threshold(center, radius, 8),
                            reset_low=True, reset_high=False)
            assert len(row["reports"]) == 4
            for name, value in expected.items():
                assert bit(row["reports"][f"39/{name}"], r) == value
            total += len(expected)
        else:
            settings = [(4, "reports")]
            if source == "flight":
                settings.append((5, "fiveDwells"))
            for dwell, label in settings:
                assert len(row[label]) == 20
                for n in (0, 3, 6, 10, 13):
                    a, b, radius = moment(dwell, n)
                    for axis, coordinate in zip(FIELDS, (a, b, -a, -b)):
                        value = bool(start) and threshold(coordinate, radius, Q(1, 2))
                        assert bit(row[label][f"{n}/{axis}"], r) == value
                        total += 1
    for gap in (0, 6, 13):
        assert cases[f"flight/{gap}"]["reports"] == cases[f"replacement/{gap}"]["reports"]
    assert cases["deposit/0"]["reports"] == cases["blank/0"]["reports"]
    assert total == 116
    print(f"{total} remotely paid comparisons verified. External work prices {list(prices.values())}.")
    for g in (6, 13):
        a, e = gap_power(g)
        print(f"Gap {g}: prior-based power enclosure [{float(a-e):.9f}, {float(a+e):.9f}].")


if __name__ == "__main__":
    verify()
