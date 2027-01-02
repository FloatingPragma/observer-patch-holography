"""Eight stops at 23, two independent enclosures and a tight receipt clock."""

from fractions import Fraction as Q
from itertools import combinations
from math import factorial
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "triads.py"))
W = T["W"]


def enclosures():
    data = W["R"]["read"](HERE / "warning.json.gz", W["DIGEST"])
    assert [k for k, *_ in data] == [[rev, 0, 0, 1, 113, 118] for rev in (False, True)]
    for cfg, opening, *cases in data:
        for amount in (40, 60, 80, 100, 120):
            receipt_deadline(opening, cfg[0], amount)
        seen = set()
        for (a, n, b, m), words, raw in cases:
            if (a, b) != (21, 38) or n != m or n < 40:
                continue
            r = W["Replay"](opening, cfg[0], a, n, b, m)
            while min(map(len, r.raw)) < 8:
                assert any(r.stock.values())
                r.step()
            assert all(r.full.values()) and r.peak == {21: 27, 38: 30}
            assert list(map(len, r.raw)) == [8, 8]
            book = r.words[23]
            assert len({bytes(book[j - 2 : j]) for j in range(33, 41)}) == 8
            assert [i for i, c in enumerate(book, 1) if c >= 3][16:20] == [
                33,
                35,
                37,
                38,
            ]
            edges, _ = T["advances"](r, signed=True)
            for u, first, seven, eight in ((19, 5, 8, 8), (40, 4, 7, 8)):
                assert max(i for i, j in edges[u, 23].items() if j <= 33) == first
                for end, stop in ((39, seven), (40, eight)):
                    assert min(j for i, j in edges[23, u].items() if i >= end) == stop
            assert edges[23, 19][43] == edges[23, 40][44] == 8
            assert edges[23, 40][39] == 7 and edges[19, 23][5] == 33
            assert edges[40, 23][4] == 22 - int(cfg[0])
            assert r.finish().report() == (words, raw)
            seen.add(n)
        assert seen == {40, 60, 80}


def receipt_deadline(o, rev, n):
    key = rev, 21, 38
    r = T["Replay"](o, rev, 21, n, 38, n).finish()
    edges, known = T["advances"](r)
    _, pairs = T["paths"](r, edges, key, n)
    pos = T["posts"](r)
    counts = {19: known[19][19], 23: len(r.words[23]), 40: known[40][40]}
    moved = {
        (s, u): {
            (pos[i] if s == 23 else i): (pos[j] if u == 23 else j)
            for i, j in items.items()
        }
        for (s, u), items in edges.items()
    }
    order, _ = T["advances"](r, True)
    frontier = T["seam"](o, key, n, True) if n >= 100 else set()
    assert pos[17:23] == [33, 35, 37, 38, 41, 42]
    signature = (252, 39, 42, 3, 3, 12, 3 if rev else 9)
    gaps = [2, 4, 2, 4, 6, 2, 2, 2]
    dates = T["dates"](
        moved,
        counts,
        frontier,
        signature,
        pairs[0],
        18,
        order=order,
        window=(33, gaps, pos[1:], 6),
    )
    assert [dates[23, i] - dates[23, 33] for i in range(33, 42)] == [
        0,
        2,
        6,
        8,
        12,
        18,
        20,
        22,
        24,
    ]
    labels = [bytes(r.words[23][i - 2 : i]) for i in range(33, 42)]
    equal = {
        (i + 33, j + 33) for i, j in combinations(range(9), 2) if labels[i] == labels[j]
    }
    assert equal == (set() if rev else {(35, 41)})
    # With thirds in the last interval, use just the receipts and the last two issues.
    samples = dict(
        zip((33, 35, 37, 38, 39, 40, 41), (0, 3, 6, 9, 10, 11, 12), strict=True)
    )
    assert {
        samples[j] - samples[i]
        for i, j in combinations(samples, 2)
        if (i, j) not in equal
    } == set(range(1, 13))
    assert Q(36, 13) > Q(18, 7) > Q(57, 32)
    assert Q(36, 7) * 5 / 3 > Q(57, 8)


def doubled():
    """Two distinct zeros and both doubles, within ten percent of the midpoint."""
    earlier = run_path(str(HERE.parents[1] / "phase_marks/six_gaps.py"))
    trig, s = earlier["trig"], earlier["SCALE"]
    assert s == 10**8
    for k in (219, 220, 221):
        assert 51**k * s < factorial(k)
    yy = [(*trig(3 * j, True), trig(6 * j, False)[0]) for j in range(1701)]
    unit = 10000 * s**3
    least = 100 * unit
    for i in range(1701):
        c, z = trig(30 * i, False)
        u = 100 * (317 * z + 272 * c) * s
        v = -3 * i * (48 * z + 79 * c) * s
        w = 100 * (-18 * z * c + 46 * (c * c - z * z))
        least = min(
            least,
            300 * i * s**3 + min(u * p + v * q + w * t for p, q, t in yy[: i + 1]),
        )
    assert 100 * least > 317 * unit
    pi = Q(22, 7)
    dx, dy = Q(30, 1000), Q(3, 1000)
    loss = (56 * dx**2 + 62 * dx * dy + 23 * dy**2) / 8
    assert Q(317, 100) - Q(1, 10000) - loss > pi
    assert 51 * (1 - Q(37, 40)) - Q(1, 2) > pi
    assert 51 * (1 - Q(185, 100) / 3) - Q(47, 10) > pi


def bounds():
    cap = Q(57, 8)
    assert 6 + Q(4, 3) > cap and Q(36, 7) + 2 > cap
    # l,h now in pi units. If they differ, r=abs(l-h)/(l+h).
    low = Q(16, 3) / Q(22, 7)
    high = (cap - Q(24, 7)) / 2
    assert high < 2
    assert cap / (2 * low) - 2 < Q(1, 10)
    assert 1 - Q(12, 7) / high < Q(1, 10)
    for slots, cost, near, width in (
        (list(range(8)), Q(49, 8), Q(307, 50), Q(35, 8)),
        ([0, 1, 2, 3, 4, 6, 7, 8], Q(64, 9), cap, Q(16, 3)),
    ):
        p = slots[-1] + 1
        assert {b - a for a, b in combinations(slots, 2)} == set(range(1, p))
        mean = sum(Q(2 * i, p) for i in range(p)) / p
        assert slots[-1] * mean == cost < near
        assert slots[5] * mean == width
    # Example with S=3 tau, U8=4 tau.
    assert Q(64, 9) / 4 < cap / 4
    assert Q(36, 7) / 3 < Q(16, 3) / 3 < cap / 4


def check():
    enclosures()
    doubled()
    bounds()
    print(
        "Both priorities, three grant sizes and 1,447,551 vertices. The costs are 49/8 and 64/9."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
