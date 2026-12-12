"""Exact separation of two jointly isolated preparations, all outcomes kept."""

from bisect import bisect_left
from fractions import Fraction
from itertools import combinations_with_replacement as multisets, permutations
import json
from pathlib import Path
import sys

import networkx as nx
import numpy as np

from ..protected_route import measure as source

HERE = Path(__file__).parent
UNIT = source.UNIT
LEFT = (32, 70)
RIGHT = (17, 19)
TRADE = (29, 70)


def endings(g, m, stock):
    def bill(x):
        return source.price(m, source.readings(x))

    p = bill(stock)
    options = [(0, ())]
    for path in source.words(g, stock):
        change = bill(source.exchange(stock, path)) - p
        options.append((change, path))
    assert sum(d == 0 for d, _ in options) == 1
    return p, sorted(options)


def classify(stocks, prices, choices, i, j):
    # Test every possible pairing by exact complementary numerator.
    record = []
    best = None
    for a, v in choices[i]:
        other = choices[j]
        index = bisect_left(other, (-a, ()))
        left = index
        while index < len(other) and other[index][0] == -a:
            _, u = other[index]
            nx1 = stocks.index(source.exchange(stocks[i], v))
            nx2 = stocks.index(source.exchange(stocks[j], u))
            assert prices[nx1] + prices[nx2] == prices[i] + prices[j]
            # Same material support on both sides for every successful move.
            assert v == u
            record.append((v, (nx1, nx2)))
            index += 1
        for h in (left - 1, index):
            if 0 <= h < len(other):
                b, u = other[h]
                z = (abs(a + b), a + b, v, u)
                if best is None or z < best:
                    best = z
    expected = [()]
    if i // 2 != j // 2 and j < 4:
        expected.append((LEFT,))
    if i // 2 == 1 and j // 2 == 2:
        expected.append((TRADE,))
    if (i ^ j) % 2:
        expected += [(RIGHT, *p) for p in expected]
    assert sorted(a for a, _ in record) == sorted(expected)
    return [list(b) for a, b in sorted(record)], best


def separate(lines, den, pair, left, right):
    # All nonzero stationary discrepancies. Stable ordering fixes ties.
    raw = [(a + b) * UNIT // den for a, _ in left for b, _ in right]
    order = np.argsort(np.array(raw, dtype=np.int64), kind="stable")
    fees = np.array(raw, dtype=np.int64)[order]
    assert min(fees) > -2 * UNIT
    assert np.count_nonzero(fees == 0) == sum(
        1 for a, _ in left for b, _ in right if a + b == 0
    )
    nonzero = fees != 0
    order = order[nonzero]
    fees = fees[nonzero]
    assert 6 * lines[0] > 2 * lines[-1] + 2 * UNIT + 10
    outputs = [
        (sum(lines[k] for k in w), w)
        for n in range(6)
        for w in multisets(range(26), n)
        if sum(lines[k] for k in w) <= 2 * lines[-1] + 2 * UNIT + 10
    ]
    y = np.array([z for z, _ in outputs], dtype=np.int64)
    wins = []
    for n in (1, 2):
        least = None
        for inc in multisets(range(26), n):
            target = sum(lines[k] for k in inc) - y
            idx = np.searchsorted(fees, target)
            for offset in (-1, 0):
                h = (idx + offset).clip(0, len(fees) - 1)
                delta = abs(target - fees[h])
                p = int(delta.argmin())
                hit = (int(delta[p]), inc, outputs[p][1], int(order[h[p]]))
                if least is None or hit < least:
                    least = hit
        fee, a, b, index = least
        assert 10 < fee < UNIT // 10000
        (d, u), (e, v) = left[index // len(right)], right[index % len(right)]
        wins.append(
            dict(
                pair=list(pair),
                floor=fee - 10,
                input=[i + 1 for i in a],
                output=[i + 1 for i in b],
                routes=paths((u, v)),
                change=str(Fraction(d + e, den)),
            )
        )
    return wins


def paths(routes):
    return [[list(edge) for edge in path] for path in routes]


def components(g, stock):
    return sorted(
        len(t)
        for t in nx.connected_components(
            g.subgraph([i for i, z in enumerate(stock) if z])
        )
    )


def bridge(g, stock, field, m):
    # A reversible isolated contact. Its write has no transverse part.
    i, j = RIGHT
    assert set(g[j]) == {i}
    x = source.exchange(stock, [RIGHT])
    delta = source.src.swap_term(stock[i], stock[j]).flux
    q = source.readings(stock)
    shift = delta * (delta - 2 * q[j])
    assert source.price(m, source.readings(x)) - source.price(m, q) == shift * m.den
    assert np.linalg.norm(field.write[:, field.edges.index(RIGHT)]) < 1e-12
    return [int(delta), int(shift)]


def failure(g):
    c = source.control(g)
    pairs = [(33, 34), (29, 31), (14, 15)]
    answers = []
    for site in (32, 70):
        fits = [
            w
            for w in permutations([35, 17, site, 19], 3)
            if all(
                nx.is_connected(g.subgraph([i, *p]))
                for p, i in zip(pairs, w, strict=True)
            )
        ]
        assert len(fits) == 1
        answers.append(list(fits[0]))
    assert answers == [[35, 17, 32], [35, 70, 17]]
    c["pairs"] = [list(p) for p in pairs]
    c["partners"] = answers
    return c


def run(mounted=False):
    path = source.HERE / "result.json"
    previous = json.loads(path.read_bytes())
    t, C, A, D, _, sha = source.old.source.chart(1, mounted)
    assert (
        sha == previous["archive_sha256"]
        and previous["manifest_sha256"] == source.old.source.PINS[0]
    )
    g = nx.Graph(t.seams)
    m = source.src.Meter(g)
    den = 18 * m.den
    field = source.src.loc.Field(C.toarray(), A, t.seams, 1)
    lines = source.old.line_prices(mounted, sha)
    ordinary = sorted(source.audit.source(g), key=lambda x: (-x[32], -x[17]))
    stocks = ordinary + [source.exchange(s, [TRADE]) for s in ordinary[2:]]
    prices, choices = zip(*(endings(g, m, s) for s in stocks))
    pulse = 3 * field.write[:, t.seams.index(LEFT)]
    moved = pulse - 4 * field.write[:, t.seams.index(TRADE)]
    forms = []
    for k, x in enumerate(stocks):
        word = "".join("L" if x[i] == 5 else "U" for i in (32, 17))
        assert word == previous["rows"][k if k < 4 else k - 2]["word"]
        f = pulse * 0 if k < 2 else pulse if k < 4 else moved
        occ = np.vdot(f, f).real
        extra = 2 * field.nu @ abs(f) ** 2
        forms.append(
            dict(
                id=word + ("T" if k >= 4 else ""),
                cuts=list(map(int, source.verify_assignment(g, x))),
                price=str(Fraction(prices[k], den)),
                bridge=bridge(g, x, field, m),
                choices=len(choices[k]),
                occupation=round(occ * UNIT),
                radiation=round(extra * UNIT),
                alone=str(Fraction(min(abs(d) for d, _ in choices[k] if d), den)),
            )
        )
        assert Fraction(forms[k]["price"]) == Fraction(
            previous["rows"][k if k < 4 else k - 2]["prices"][int(k >= 4)]
        )
    rows = []
    winners = {}
    for i in range(4):
        for j in range(i, 6):
            after, (gap, change, u, v) = classify(stocks, prices, choices, i, j)
            assert gap > 0
            windows = separate(lines, den, (i, j), choices[i], choices[j])
            for k, z in enumerate(windows):
                key = (j >= 4, k)
                if key not in winners or winners[key]["floor"] > z["floor"]:
                    winners[key] = z
            rows.append(
                dict(
                    pair=[i, j],
                    after=after,
                    change=str(Fraction(change, den)),
                    routes=paths((u, v)),
                    parts=[
                        components(g, source.exchange(stocks[h], a))
                        for h, a in [(i, u), (j, v)]
                    ],
                    lower=[w["floor"] for w in windows],
                )
            )
    family = {tuple(x["pair"]) for x in rows}
    assert all(tuple(sorted(pair)) in family for x in rows for pair in x["after"])
    # A single adverse reference ending from the prior test.
    y = source.exchange(stocks[0], [TRADE])
    alias = source.exchange(y, source.ALIAS)
    assert source.price(m, source.readings(alias)) == prices[0]
    assert alias[13] != 0
    return dict(
        **{
            k: previous[k]
            for k in ("release", "seed", "archive_sha256", "manifest_sha256")
        },
        prior_sha256=source.old.source.digest(path),
        unit=UNIT,
        forms=forms,
        rows=rows,
        witness=[winners[k] for k in sorted(winners)],
        control=failure(g),
    )


if __name__ == "__main__":
    file = HERE / "result.json"
    r = run("--mounted" in sys.argv)
    if "--write" in sys.argv:
        file.write_text(json.dumps(r, indent=2) + "\n")
    assert r == json.loads(file.read_text())
    print("Verified paired openings, transitions, gaps and controls.")
