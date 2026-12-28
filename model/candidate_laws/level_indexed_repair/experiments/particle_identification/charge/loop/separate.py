"""Recover both individual increments from disjoint reporters after two captures."""

from collections import Counter
from itertools import product
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from routes import (  # noqa: E402
    L,
    R,
    X,
    Y,
    STOPS,
    TASKS,
    calibrate,
    packet,
    verify,
    matchings,
    compare,
)


def calibration(d):
    """Infer the two lead trees *only* from single releases on the first menu."""
    roster = d["rosters"][0]
    sources = d["shots"]["0/0"]
    trees = []
    for donors in (L, R):
        lead = {}
        for u in donors:
            [shot] = sources[str(u)]["stages"]
            assert shot["grants"] == [u]
            while u != X:
                k = next(k for k in bytes.fromhex(shot["books"][str(u)]) if k < 3)
                v = roster[str(u)][0][k]
                assert lead.setdefault(u, v) == v
                u = v
        trees.append(lead)
    assert set(trees[0]).isdisjoint(trees[1])
    return trees


def reading(probe, offsets):
    # Only the first fresh outgoing side is available to each local reporter.
    return {
        u: next(k for k in bytes.fromhex(probe["books"][str(u)]) if k < 3)
        for u in offsets
    }


def check():
    first = packet(HERE / "books.json.gz")
    within = packet(HERE / "within.json.gz")
    for k in ("support", "sites", "paths", "outlets", "parked"):
        assert first[k] == within[k]
    q, offsets = calibrate(first)
    leads = calibration(first)
    required = [
        {u for u, v in lead.items() if v != X and q.get(u, 0) != q.get(v, 0)}
        for lead in leads
    ]
    assert all(t <= offsets.keys() for t in required)
    roster = within["rosters"][0]
    for k, row in roster.items():
        if k in first["rosters"][0]:
            assert row == first["rosters"][0][k]
    cases = within["shots"]["0/0"]
    assert len(cases) == 1 + len(leads[0]) * len(leads[1])
    assert cases["blank"] == first["shots"]["0/0"]["blank"]
    zero = reading(cases["blank"]["probe"], offsets)

    def decode(words):
        return tuple(
            sum(offsets[u][words[u]] - offsets[u][zero[u]] for u in t) % 3
            for t in required
        )

    def distance(u, lead):
        n = 0
        while u != X:
            u = lead[u]
            n += 1
        return n

    data = {}
    records = {}
    classes = Counter()
    observed = Counter()
    for pair in product(*leads):
        a, b = pair
        case = cases[f"{a}/{b}"]
        [flight] = case["stages"]
        assert flight["grants"] == list(pair)
        if a in L and b in R:
            assert case == first["shots"]["0/0"][f"{a}/{b}/joint"]
        stock, last = Counter(first["parked"]), {}
        edges, lost = verify(flight, roster, stock, last)
        assert not lost and all(stock[u] == 1 for u in STOPS)
        assert case["task"]["grants"] == list(STOPS)
        task, lost = verify(case["task"], roster, stock, last)
        assert not lost and task == Counter((u, v, 0) for u, v in zip(STOPS, TASKS))
        assert all(stock[u] == 1 for u in offsets)
        assert case["probe"]["grants"] == sorted(offsets)
        verify(case["probe"], roster, stock, last)
        words = reading(case["probe"], offsets)
        data[pair] = words
        recovered = decode(words)
        assert recovered == (q.get(a, 0), q.get(b, 0))
        total = (
            sum(table[words[u]] - table[zero[u]] for u, table in offsets.items()) % 3
        )
        assert total == sum(recovered) % 3
        observed[total, (recovered[0] - recovered[1]) % 3] += 1
        assert all(tag == 0 for u, v, tag in edges)
        paths, branches = matchings(
            [flight],
            roster,
            a,
            b,
            Counter({(u, v): n for (u, v, _), n in edges.items()}),
        )
        times = [distance(u, lead) + (u % 2) for u, lead in zip(pair, leads)]
        if times[0] == times[1]:
            assert len(paths) == 4 and branches == {X: 2, Y: 2}
            compare(paths, q, offsets, roster, recovered)
            classes["joint"] += 1
        else:
            assert len(paths) == 1 and not branches
            assert paths[0][0][-1] == STOPS[int(times[0] > times[1])]
            classes["L" if times[0] < times[1] else "R"] += 1
        records[pair] = flight["books"]
    assert len(observed) == 9
    necessary = set()
    comparisons = 0
    for i, t in enumerate(required):
        for u in t:
            v = leads[i][u]
            for w in leads[1 - i]:
                one, two = ((u, w), (v, w)) if i == 0 else ((w, u), (w, v))
                first_words, second_words = data[one], data[two]
                assert {p for p in offsets if first_words[p] != second_words[p]} == {u}
                assert decode(first_words)[i] != decode(second_words)[i]

                # The receiving successor has an earlier extra receipt in one arm.
                def receipts(pair):
                    return sum(k >= 3 for k in bytes.fromhex(records[pair][str(v)]))

                assert receipts(one) == receipts(two) + 1
                necessary.add(u)
                comparisons += 1
    assert necessary == set.union(*required)
    print("Reporters per input:", [sorted(t) for t in required])
    print(
        "Lead sizes",
        list(map(len, leads)),
        "tested",
        len(data),
        "necessity comparisons",
        comparisons,
    )
    print(
        "Matched intakes",
        dict(classes),
        "sum and difference",
        dict(sorted(observed.items())),
    )


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    check()
