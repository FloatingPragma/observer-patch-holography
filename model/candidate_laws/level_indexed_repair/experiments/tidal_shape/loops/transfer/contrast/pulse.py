"""Time ordinary launches while omitting both funded closes and the tested route."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "launch.py"))
FOUR = run_path(str(HERE / "four_clock.py"))
A, P = LAB["A"], LAB["P"]
add, reduce = A["add"], A["reduce"]
DOSE = (149, 20, 32)
BASE = "A/46-71"


def books():
    rows, *_ = A["archive"]()
    records = LAB["upstream"]()
    for key, _, n, _ in LAB["LAB"]["matched"]():
        row = LAB["source"](rows, key)
        case = records[key][str(DOSE)]
        yield key, n, LAB["purchase"](row, key, case, DOSE), row, case, records[key]


def triple(data, row, case):
    w, _, rc, edges = data
    inverse = {x: i for (_, i), x in rc.items()}
    for i in sorted(i for u, i in rc if u == 81 and i > 51):
        y = rc[81, i]
        if P["payers"](w, y) != (54, 108, 112):
            continue
        send = {x[0]: x for x, v in edges if v == y}
        if send.keys() != {54, 108, 112}:
            continue
        if P["payers"](w, send[54]) != (75,) or P["payers"](w, send[112]) != (149,):
            continue
        if any(LAB["service"](data, send[u], y)[0] != 1 for u in (54, 112)):
            continue
        mark = case["front"]["81"][i-row["start"]["81"][0]-1]
        yield i, *(inverse[send[u]] for u in (54, 108, 112)), mark


def elapsed(data, rule="list", omit=(54, 112), stop=None, cut=()):
    """Date differences on the retained first services after cancelling receiver costs."""
    w, pred, rc, edges = data
    grants = {rc[233, 5], rc[149, 20]}
    links = [(x, y) for x, y in sorted(edges)
             if x not in grants and (x[0], y[0]) not in cut and not (y[0] == 81 and x[0] in omit)]
    if stop is not None:
        past = LAB["LAB"]["cone"](pred, rc[stop])
        links = [(x, y) for x, y in links if y in past]
    if rule == "short":
        types = {}
        for x, y in links:
            rank, tail = LAB["service"](data, x, y)
            if len(tail) <= 1:
                types[x, y] = (x[0], y[0], rank, *tail)
        links = list(types)
    else:
        assert rule == "list"
        types = {(x, y): (x[0], *P["payers"](w, x)) for x, y in links}
    path, root, basis = A["HAND"]["forest"](w, links, handling=False, types=types)

    def form(terms):
        # A separate arbitrary origin for each connected component.
        # The receiver terms cancel on each span with identical payer lists.
        coeff = Counter()
        out = {}
        for u, i, c in terms:
            x = rc[u, i]
            coeff[root.get(x, x)] += c
            out = add(out, path.get(x, {}), c)
        return not any(coeff.values()) and not reduce(out, basis)
    return form


def checks(test, end, n):
    _, a, _, b, _ = end
    return (test([(54, a, 1), (54, 55, -1), (112, b, -1), (112, 22, 1)]),
            test([(54, a, 8), (54, 63, -n), (54, 55, n-8)]))


def counts(data, end):
    w, pred, rc, _ = data
    seq, _ = LAB["LAB"]["LAB"]["ancestry"](pred)
    height = LAB["LAB"]["height"](pred, seq, set())
    _, a, _, b, _ = end
    return (height[rc[54, 63]]-height[rc[54, 55]],
            height[rc[54, a]]-height[rc[54, 55]],
            height[rc[112, b]]-height[rc[112, 22]])


def arrival(data, row, case, n, complete):
    end = next(triple(data, row, case), None)
    if end is None:
        return None
    i, a, other, b, mark = end
    assert (i, a, other, b, mark) in ((78, 97, 59, 76, 76), (81, 100, 62, 79, 79))
    corrected = n+i-54
    assert counts(data, end) == (16, 2*corrected, 2*corrected)
    variants = []
    for check in (complete, elapsed(data, omit=(112,))):
        assert checks(check, end, n+24) == (True, i == 78)
        variants.append(checks(check, end, corrected)[1])
        assert checks(check, end, 60)[1] == (corrected == 60)
    for omit in ((112,), (54, 112)):
        short = elapsed(data, rule="short", omit=omit)
        assert checks(short, end, n+24) == (False, False)
    first = elapsed(data, omit=(112,), stop=(81, i))
    early = checks(first, end, n+24)
    assert variants[1]
    return i, corrected, early, checks(first, end, corrected), variants[0]


HANDS = {112: {0: 42, 1: 43, 2: 44, 5: 49, 8: 54, 10: 58},
         186: {0: 18, 3: 23, 4: 24, 9: 33, 10: 34}}


def clock(test, u):
    return "".join(str(int(test([(u, i, 8), (u, HANDS[u][0], -8),
                                  (54, 63, -k), (54, 55, k)])))
                   for k, i in HANDS[u].items() if k)


def ticks(data, u):
    w, _, rc, _ = data
    stops = HANDS[u]
    a = stops[0]
    if (u, a) not in rc:
        return False
    for k, i in stops.items():
        if (u, i) not in rc or P["payers"](w, rc[u, i]) != (149,):
            return False
        p, q = rc[u, a][1], rc[u, i][1]
        if w[u][p:q+1].count((1, 149)) != k+1:
            return False
    return True


def pulse_archive():
    return LAB["inputs"]("pulse.json.gz",
                         "518ad8b847cc583362e772d1b910a7bce748854c6c31a69a89f79da73bce9cee")


def prefix(data, row, u, i):
    w = data[0][u]
    n = i-row["start"][str(u)][0]
    assert n > 0
    j = [j for j, (incoming, _) in enumerate(w) if incoming][n-1]
    return w[:j+1]


def output(data, row, q):
    """Use only the incoming and outgoing ledger and the initial endowment."""
    w, _, rc, _ = data
    a, b = rc[149, 20], rc[149, 39]
    initial = row["start"]["149"][2]+row["collar"]["grants"].get("149", 0)
    before = initial+sum(1 if r else -1 for r, _ in w[149][:a[1]])
    assert before == 1
    issues = [v for r, v in w[149][a[1]+1:b[1]] if not r]
    assert issues == [112, 190, 186]*13
    available = before-1+20+q-len(issues)
    assert available == q-19
    assert w[149][b[1]+1:b[1]+1+available] == ((0, 112), (0, 190), (0, 186))[:available]
    assert w[149][b[1]+1+available][0] == 1
    return w[149][:b[1]+3]


def pair(row, key, records):
    starts = []
    histories = []
    for q in (21, 22):
        dose = (149, 20, q)
        case = records[str(dose)]
        data = LAB["purchase"](row, key, case, dose)
        starts.append(output(data, row, q))
        w, _, rc, edges = data
        assert ticks(data, 112)
        assert ticks(data, 186) == (q == 22)
        incoming = prefix(data, row, 186, 34)[-1]
        assert incoming == (1, 145 if q == 21 else 149)
        if q == 21:
            assert (186, 34) not in rc
            assert P["payers"](w, rc[186, 36]) == (145, 149, 233)
            assert (rc[149, 40], rc[186, 36]) in edges
        else:
            assert (rc[149, 39], rc[186, 34]) in edges
        histories.append(data)
    assert starts[0] == starts[1]
    for u, i in ((112, 59), (186, 33), (190, 34)):
        first, second = [prefix(d, row, u, i) for d in histories]
        assert first == second
        a, b = [prefix(d, row, u, i+1) for d in histories]
        assert a != b
    return histories


def repeat(data, dose):
    """Allow separate delays from the funded service onwards."""
    w, _, rc, edges = data
    held = (rc[112, 37], rc[81, 51])
    assert held in edges
    start = rc[dose[:2]]
    links = sorted(edges-{held})
    types = {(x, y): (x[0], *P["payers"](w, x)) for x, y in links}

    def extra(x, y):
        if x == rc[233, 5]:
            yield (0,)
        if x[0] == start[0] and x[1] >= start[1]:
            yield 1, LAB["service"](data, x, y)[0]
            yield 2, y[0]

    path, root, basis = A["HAND"]["forest"](w, links, handling=False, types=types, extra=extra)
    a, b, c, d = [rc[p] for p in ((112, 22), (112, 37), (54, 55), (54, 79))]
    assert root[a] == root[b] and root[c] == root[d]
    return not reduce(add(add(path[b], path[a], -1), add(path[d], path[c], -1), -1), basis)


def comparison(data, q, key):
    """Check the funding prediction against the launch interval at 54."""
    full = elapsed(data)
    for u in (112, 186):
        if q == 21 and u == 186:
            continue
        assert ticks(data, u)
        expected = str(int(q == 32))*(len(HANDS[u])-1)
        if q == 22 and u == 186 and key == "B/44-46-71":
            expected = "0100"
        assert clock(full, u) == expected
        blind = elapsed(data, omit=(), cut={(149, u)})
        assert clock(blind, u) == ({112: "11111", 186: "1001"}[u] if q == 32
                                    else "0"*(len(HANDS[u])-1))
    if q == 22:
        endpoints = [(112, 58, 1), (112, 42, -1), (186, 34, -1), (186, 18, 1)]
        assert full(endpoints)
        assert not elapsed(data, omit=(), cut={(149, 112), (149, 186)})(endpoints)
    return full


def replies():
    return LAB["inputs"]("reply.json.gz",
                         "e91b2e30fcfa965cc4f76c57c09ce9227469407f55a429b0b4621bc683198e90")


def further(row, key, prior, extra):
    dose = (149, 20, 23)
    trial = LAB["purchase"](row, key, extra[str(dose)], dose)
    a, b = [prefix(d, row, 149, 40) for d in (prior, trial)]
    assert a == b
    assert prior[0][149][len(a):len(a)+2] == ((0, 112), (1, 112))
    assert trial[0][149][len(b):len(b)+3] == ((0, 112), (0, 190), (1, 112))
    assert prefix(prior, row, 190, 34) == prefix(trial, row, 190, 34)
    assert prefix(prior, row, 190, 35) != prefix(trial, row, 190, 35)
    return trial


def score(key, n, data, row, case, previous, new, extra):
    result = arrival(data, row, case, n, comparison(data, 32, key))
    assert repeat(data, DOSE)
    control = (186, 14, 32)
    assert repeat(LAB["purchase"](row, key, previous[str(control)], control), control)
    low, high = pair(row, key, new)
    for q, trial in ((21, low), (22, high)):
        comparison(trial, q, key)
    other = further(row, key, high, extra)
    return key, result, [FOUR["verify"](d, LAB) for d in (low, high, other, data)]


def report(results):
    arrivals = {k: a for k, a, _ in results if a is not None}
    assert len({k for k, _, _ in results}) == len(results) == 48
    assert Counter(a[0] for a in arrivals.values()) == {78: 18, 81: 7}
    assert arrivals[BASE][:2] == (78, 60)
    assert sum(a[1] == 60 for a in arrivals.values()) == 14
    assert Counter(a[2] for a in arrivals.values()) == {
        (True, True): 16, (True, False): 8, (False, True): 1}
    assert [k for k, a in arrivals.items() if not a[4]] == ["peer/12-25-46"]
    assert {k: a[3] for k, a in arrivals.items() if not all(a[3])} == {
        "A/12-25": (True, False), "A/25-50": (False, True)}
    for q, group in zip((21, 22, 23, 32), zip(*(s for _, _, s in results), strict=True), strict=True):
        assert Counter(s[0] for s in group) == {0: 40, 1: 8}
        errors = Counter(s[1] for s in group)
        totals = tuple(sum(col) for col in zip(*(s[2] for s in group), strict=True))
        expected, counts = {
            21: ({(1, 2): 48}, (304371, 1560, 585, 1957, 1067)),
            22: ({(1, 2): 40, (1, 3): 1, (0, 1): 7}, (304803, 1560, 644, 1640, 1276)),
            23: ({(1, 2): 40, (2, 3): 8}, (307107, 1752, 521, 1672, 893)),
            32: ({(1, 2): 48}, (330890, 2280, 922, 2758, 1782)),
        }[q]
        assert errors == expected and totals == counts
        print(q, errors, totals, flush=True)


def run():
    new, extra = pulse_archive(), replies()
    results = []
    for book in books():
        key = book[0]
        results.append(score(*book, new[key], extra[key]))
        print(key, results[-1][1], flush=True)
    assert new.keys() == extra.keys() == {r[0] for r in results}
    report(results)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    run()
