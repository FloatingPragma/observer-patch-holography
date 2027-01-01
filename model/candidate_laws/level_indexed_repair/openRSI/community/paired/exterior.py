"""Recover both surveys from pooled exterior reports. Exact arithmetic throughout."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from itertools import combinations
import json
from math import gcd
from operator import itemgetter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "predict.py"))
DIRECT = run_path(str(HERE / "direct.py"))
NEAR = P["R"]["CENTRES"]
OUT = (4, 5, 7, 9, 10, 11)
PAIRS = tuple(combinations(OUT, 2))
TRIPLES = tuple(combinations(OUT, 3))
BOTH = ((4, 5, 7), (4, 5, 9), (4, 7, 9))
WORK = ((7, 9, 10), (7, 10, 11))
HIDDEN = tuple((c, *ns) for c, ns in NEAR.items())
N = 126


def cycles(d):
    rule = P["ORBITS"]
    left = rule["openings"](d)
    assert len(left) == 108990
    for start in sorted(left):
        if start in left:
            v, tour = start, []
            for _ in range(865):
                left.remove(v)
                tour.append(v)
                v = rule["advance"](d, v, 1)
            assert v == start
            yield tour
    assert not left


def tables(tours, sites):
    get = itemgetter(*sites)
    columns = [Counter(map(get, t)) for t in tours]
    return {
        (sites, cell): [col[cell] for col in columns]
        for cell in sorted(set().union(*columns))
    }


def strip(row, basis):
    # Fraction-free forward elimination. Any rescaling acts on the entire row.
    v = list(row)
    for j, b in basis.items():
        if v[j]:
            p, q = b[j], v[j]
            v = [p * x - q * y for x, y in zip(v, b, strict=True)]
            g = gcd(*v)
            if g > 1:
                v = [a // g for a in v]
    return v


def span(rows, size=N):
    basis = {}
    for r in rows:
        v = strip(r, basis)
        j = next((i for i in range(size) if v[i]), None)
        if j is not None:
            basis[j] = v
    return basis


def residuals(basis, rows):
    rest = [j for j in range(N) if j not in basis]
    for row in rows:
        v = strip(row, basis)
        yield [v[j] for j in rest]


def operator(inputs, targets):
    # Reduce each hidden row against [input | -I | 0], retaining a certificate
    # [0 | coefficients | scale] for a linear prediction across all cycles.
    m = len(inputs)
    basis = span(
        row + [-int(i == j) for j in range(m)] + [0]
        for i, row in enumerate(inputs.values())
    )
    result = {}
    for key, row in targets.items():
        v = strip(row + [0] * m + [1], basis)
        assert not any(v[:N]) and v[-1], key
        result[key] = v[N:-1], v[-1]
    return len(basis), result


def predict(data, rule):
    return {
        key: Fraction(sum(x * y for x, y in zip(data, w, strict=True)), den)
        for key, (w, den) in rule.items()
    }


def contact_rows(d, hidden):
    rows = {}
    for c, *ns in HIDDEN:
        for k in (1, 2, 3):
            for group in combinations(ns, k):
                selected = [
                    v
                    for ((u, *_), (door, *near)), v in hidden.items()
                    if c == u
                    and all(
                        d[c][door] == i or d[i][near[ns.index(i)]] == c for i in group
                    )
                ]
                rows[c, group] = list(map(sum, zip(*selected, strict=True)))
    assert len(rows) == 14
    return rows


def proof(tours, hidden, marks):
    pair = span(r for s in PAIRS for r in tables(tours, s).values())
    assert len(pair) == 71
    views = {s: tables(tours, s) for s in TRIPLES}
    inputs = {k: r for s in BOTH for k, r in views[s].items()}
    rank, rule = operator(inputs, hidden)
    assert rank == 57
    alternate = {k: r for s in WORK for k, r in views[s].items()}
    y = {k: v for k, v in hidden.items() if k[0] == HIDDEN[1]}
    short_rank, short = operator(alternate, {**y, **marks})
    assert short_rank == 42

    # Even provided every pair, no two triples suffice for the full tables.
    n = N - len(pair)
    needed = list(span(residuals(pair, hidden.values()), n).values())
    assert len(needed) == 10
    more = {
        s: list(span(residuals(pair, v.values()), n).values()) for s, v in views.items()
    }
    gaps = Counter()
    for a, b in combinations(TRIPLES, 2):
        extra = more[a] + more[b]
        gap = len(span(extra + needed, n)) - len(span(extra, n))
        gaps[gap] += 1
    assert sum(gaps.values()) == 190 and min(gaps) == 3
    print(
        "Dimensions still missing after all pairs and two triples", sorted(gaps.items())
    )
    return inputs, rule, alternate, short


def log_terms(r):
    # 0 <= r <= 1/3. Lower sum for log((1+r)/(1-r)).
    assert 0 <= r <= Fraction(1, 3)
    return 2 * sum(r**j / j for j in range(1, 32, 2))


def entropy_score(cells):
    # Return 865 H, absolute error < 1e-10 for the supplied lists.
    total = sum(cells.values())
    rows = Counter()
    for (_, *near), count in cells.items():
        rows[tuple(near)] += count
    twos = 0
    acc = Fraction()
    for sign, counts in ((1, rows), (-1, cells)):
        for m in counts.values():
            if m:
                power = m.bit_length() - 1
                assert 0 <= power <= 32
                twos += sign * m * power
                acc += sign * m * log_terms(Fraction(m - 2**power, m + 2**power))
    # Tail < 3 / 3**33 for each series, at most 33 series per logarithm.
    assert 2 * 865 * 33 * 3 * 10**10 < 3**33
    return 865 * (acc + twos * log_terms(Fraction(1, 3))) / total


def challenge(level, observations, measured):
    lists = json.loads((HERE / "panels.json").read_text())[str(level)]
    assert len(lists) == 2 and sum(lists[0]) == sum(lists[1])
    for w in lists:
        assert len(w) == N and all(type(i) is int and i >= 0 for i in w)

    def pool(rows):
        return [
            {
                key: sum(x * y for x, y in zip(r, w, strict=True))
                for key, r in rows.items()
            }
            for w in lists
        ]

    for group in PAIRS:
        u, v = pool(tables(observations, group))
        assert u == v
    left, right = pool(tables(observations, BOTH[0]))
    key = (BOTH[0], (0, 0, 0))
    assert (left[key], right[key]) == {2: (94133, 94866), 202: (197402, 199293)}[level]
    a, b = pool(measured)
    assert a != b
    assert all(a[k] == b[k] for k in a if k[0] != HIDDEN[0])
    scores = []
    for hist in (a, b):
        x, y = [
            entropy_score({t: j for (k, t), j in hist.items() if k == s})
            for s in HIDDEN
        ]
        scores.append(y - x)
    mm = [s * 1000 // 1 for s in scores]
    assert mm == {2: [-14, 5], 202: [42, -20]}[level]
    assert all(
        i + Fraction(1, 1000) < 1000 * s < i + 1 - Fraction(1, 1000)
        for s, i in zip(scores, mm, strict=True)
    )
    print("Panel sizes", sum(lists[0]), "floor of 865000 times entropy gap", mm)


def exterior(level):
    views = {}
    rows = json.loads(decompress((HERE / "exterior.gz").read_bytes()))
    for ell, j, a, b, entries in rows:
        if ell != level:
            continue
        tour = [[None] * 12 for _ in range(865)]
        for site, changes in zip(OUT, entries, strict=True):
            assert changes[0][0] == 0
            for (lo, door), (hi, _) in zip(
                changes, changes[1:] + [[865, None]], strict=True
            ):
                assert lo < hi <= 865 and door in (0, 1, 2)
                for k in range(lo, hi):
                    tour[k][site] = door
        assert (j, a, b) not in views
        views[j, a, b] = tour
    assert len(views) == N
    return views


def observe(tour, inputs):
    data = {
        sites: Counter(map(itemgetter(*sites), tour))
        for sites in {s for s, t in inputs}
    }
    return [data[s][t] for s, t in inputs]


def simple_score(survey, level):
    data = {}
    for sites in DIRECT["SITES"]:
        cells = [0] * 27
        for a, b, c in map(itemgetter(*sites), survey):
            cells[a + 3 * b + 9 * c] += 1
        data[sites] = cells
    return DIRECT["predict"](level, data)


def check(chart):
    level = chart["level"]
    doors, slots = P["R"]["contacts"](chart)
    d = [[i if i < 12 else -1 for i in row] for row in doors]
    tours = list(cycles(d))
    assert len(tours) == N
    hidden = {k: r for s in HIDDEN for k, r in tables(tours, s).items()}
    assert len(hidden) == 108
    marks = contact_rows(d, hidden)
    inputs, rule, alternate, short = proof(tours, hidden, marks)
    lookup = {}
    single = tables(tours, (4, 7))
    for i in range(N):
        signature = tuple(r[i] for r in single.values())
        goal = {k: v[i] for k, v in hidden.items()}
        assert lookup.setdefault(signature, goal) == goal
    assert len(lookup) == 84

    print("Level", level, "predicting from exterior reports")
    trials = exterior(level)
    forecasts = {}
    for prep, survey in trials.items():
        forecast = predict(observe(survey, inputs), rule)
        assert forecast == lookup[tuple(observe(survey, single))]
        forecasts[prep] = forecast, predict(observe(survey, alternate), short)

        # Independently check the small integer formula using a third table.
        scores = []
        for c, ns in NEAR.items():
            table = forecasts[prep][1]
            scores.extend([sum(table[c, g] for g in combinations(ns, 2)), table[c, ns]])
        assert simple_score(survey, level) == (scores[0] - scores[2], *scores)

    # Open the other books after predicting. Put the panels in canonical
    # order by the least opening, checking the exterior dates independently.
    first = tuple(
        next(v for v in reversed(bytes.fromhex(w)) if v < 3) for w in chart["words"]
    )
    books = json.loads(decompress((HERE / "four_cycles.gz").read_bytes()))
    untagged = set()
    ordered = {}
    for ell, j, a, b, primer, raw, *_ in books:
        if ell != level:
            continue
        start, _ = P["replay"](
            d,
            slots,
            first,
            [7] * j + [4] * a + [10] * b,
            list(map(bytes.fromhex, primer)),
        )
        end, t = P["replay"](d, slots, start, [1] * 865, list(map(bytes.fromhex, raw)))
        assert start == end and min(t) not in ordered
        untagged.add(tuple(raw[i] for i in OUT))
        survey = trials[j, a, b]
        assert all(x[u] == y[u] for x, y in zip(t, survey, strict=True) for u in OUT)
        ordered[min(t)] = t, survey, forecasts.pop((j, a, b))
    assert not forecasts and sorted(ordered) == [t[0] for t in tours]
    records, observations, results = zip(
        *(ordered[k] for k in sorted(ordered)), strict=True
    )
    actual = {k: r for s in HIDDEN for k, r in tables(records, s).items()}
    actual.update(contact_rows(d, actual))
    for i, (long, brief) in enumerate(results):
        assert long == {k: actual[k][i] for k in hidden}
        assert brief == {k: actual[k][i] for k in short}
    assert len(untagged) == {2: 45, 202: 27}[level]
    assert len(set(zip(*hidden.values(), strict=True))) > len(untagged)
    assert actual == {**hidden, **marks}
    print("All 126 native surveys agree")
    challenge(level, observations, actual)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    charts = json.loads(decompress((P["THREE"] / "books.json.gz").read_bytes()))
    for level in (2, 202):
        (chart,) = (
            r
            for r in charts
            if r["kind"] == "work" and r["level"] == level and not r["priority"]
        )
        check(chart)
