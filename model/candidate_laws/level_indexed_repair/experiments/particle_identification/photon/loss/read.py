"""Reconstruct both flight branches and derive quiet thresholds from bilateral receipts."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "angular_aperture/work"
tickets = runpy.run_path(str(OLD / "read.py"))["read"]


def load(p):
    with gzip.open(p, "rt") as f:
        return json.load(f)


def edges(path):
    return Counter(zip(path, path[1:]))


def incoming(words, r, u):
    return [
        sorted(r[str(u)])[n - 3] for n in bytes.fromhex(words.get(str(u), "")) if n >= 3
    ]


def measure():
    src = load(HERE / "books.json.gz")
    r = src["rosters"]
    earlier = load(OLD / "cadence.json.gz")
    acts = ((422, 419, 417), (1603, 1624, 1606), (164, 189, 167))
    first_counts = tickets(earlier["cases"]["8/first"], earlier["rosters"])
    first = [1940]
    while first[-1] != 160:
        (next_station,) = tuple(v for u, v in first_counts if u == first[-1])
        first.append(next_station)
    assert (
        edges(first) == first_counts
        and len(first) == 17
        and first[-3:] == [320, 417, 160]
    )
    second = earlier["layout"]["second"]
    assert len(second) == 13 and second[-4:] == [1605, 1606, 1601, 160]
    assert set(first) & set(second) == {1940, 160}
    ans = {}
    sources = ("dark", "one", "other", "pair")
    for d, a, b, g, source in product((8, 20), (0, 1), (0, 1), (0, 1), sources):
        row = src["cases"][f"{d}/{a}{b}{g}/{source}"]
        control, science, counted, closed = [
            row[k] for k in ("control", "science", "counted", "closed")
        ]
        assert all(science.get(u, "").startswith(w) for u, w in control.items())
        assert all(
            v.get(u, "").startswith(w)
            for u, w in science.items()
            for v in (counted, closed)
        )
        assert not incoming(control, r, 160) and not incoming(control, r, 162)
        arms = Counter((u, (off, on)[q]) for (u, off, on), q in zip(acts, (a, b, g)))
        assert tickets(control, r) == arms
        one = source in ("one", "pair")
        two = source in ("other", "pair")
        paths = Counter()
        if one:
            paths.update(edges(first if a else first[: first.index(417) + 1]))
        if two:
            funding = earlier["layout"]["funding"][: d + 1][::-1]
            assert set(funding) & (set(first) | set(second)) == {1940}
            paths.update(edges(funding))
            paths.update(edges(second if b else second[: second.index(1606) + 1]))
        arrivals = int(one and a) + int(two and b)
        if arrivals == 2:
            paths[160, 167] += 1
            if g:
                paths[167, 162] += 1
        assert tickets(science, r) == arms + paths
        assert (
            science.get("1940", "")
            == dict(dark="", one="00", other="0401", pair="000401")[source]
        )
        payers = ([417] if one and a else []) + ([1601] if two and b else [])
        assert incoming(counted, r, 160) == payers + [167]
        assert tickets(counted, r) - tickets(science, r) == Counter(
            (167, v) for v in r["167"]
        )
        assert incoming(closed, r, 162) in ([185], [167, 185])
        n = tickets(closed, r)
        hit = incoming(closed, r, 162) == [167, 185]
        assert n[167, 162] == int(hit) and n[185, 162] == 1
        assert hit == (bool(arrivals) and bool(g))
        ans[d, source, a, b, g] = int(not hit)
    return ans


def weights(result, d, source, x, y, z):
    return sum(
        result[d, source, a, b, g]
        * (1 - x if a else x)
        * (1 - y if b else y)
        * (1 - z if g else z)
        for a, b, g in product((0, 1), repeat=3)
    )


def decode(q, r):
    double = F(8, 3) * (1 - 3 * q + 2 * r)
    one = 2 * (1 - q) - F(3, 2) * double
    return (1 - one - double, one, double)


def score(result):
    for d in (8, 20):
        quiet = {}
        for source, n in dict(dark=0, one=1, other=1, pair=2).items():
            quiet[source] = tuple(
                weights(result, d, source, t, t, 0) for t in (F(1, 2), F(1, 4))
            )
            assert quiet[source] == (F(1, 2) ** n, F(1, 4) ** n)
            assert decode(*quiet[source]) == tuple(F(int(i == n)) for i in range(3))
            # Common gate applies once to any number of deposited units.
            assert all(
                weights(result, d, source, 0, 0, t) == (t if n else 1)
                for t in (F(1, 2), F(1, 4))
            )
        mixture = tuple((x + 2 * y) / 3 for x, y in zip(quiet["dark"], quiet["pair"]))
        assert mixture == (F(1, 2), F(3, 8))
        assert decode(*mixture) == (F(1, 3), 0, F(2, 3))
        for source, imbalance in (("one", 1), ("other", -1), ("pair", 0), ("dark", 0)):
            u, v = F(1, 2), F(1, 4)
            assert (
                4
                * (
                    weights(result, d, source, u, v, 0)
                    - weights(result, d, source, v, u, 0)
                )
                == imbalance
            )
        print(
            f"Funding {d}: singles {quiet['one']}; pair {quiet['pair']}; mixture {mixture}."
        )
    print(
        "One shared post-merge gate gives the same quiet fractions on one and two real emissions."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    score(measure())
