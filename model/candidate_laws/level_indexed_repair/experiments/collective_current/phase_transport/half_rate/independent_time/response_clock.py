"""Compare starts of response groups on matched level-indexed repair records."""

from collections import Counter, defaultdict, deque
from graphlib import TopologicalSorter
from itertools import groupby, pairwise, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DOORS = run_path(str(HERE / "doors.py"))
LAB = DOORS["M"]["LAB"]
U, C, D, X, P, S = 2034, 2039, 2032, 2036, 2045, 1941
LOW = DOORS["LOW"] + (1995, 1998, 2020, X, 2043, 2046)
HIGH = DOORS["HIGH"] + (65165, 65166, 64130, 65176, 65155, 65158)
LIMIT = 80


def panel(chart, books, roster, names=LOW):
    """Use Level 5 aliases for enrolled sites. Keep all other payer identities."""
    aliases = dict(zip(roster, names, strict=True))
    matched = DOORS["J"]["R"]["tickets"](chart, books, roster, names)
    edges = {k: v for k, v in matched.items() if max(v) <= LIMIT}
    inputs = {}
    sends = []
    for site, u in aliases.items():
        i = 0
        for incoming, batch in groupby(books[site], lambda x: x % 8 >= 3):
            ops = list(batch)
            if incoming:
                i += 1
                if i > LIMIT:
                    break
                peers = [chart[site][1][x % 8 - 3] for x in ops]
                assert min(peers) >= 0 and len(set(peers)) == len(peers)
                group = tuple(sorted(aliases.get(v, -1 - v) for v in peers))
            elif i:
                assert len(ops) == len(group)
                inputs[u, i] = group
                if u in (P, S) and roster[0] in [chart[site][0][x % 8] for x in ops]:
                    sends.append((u, i))
    assert len(inputs) == LIMIT * len(names)
    return edges, inputs, sends


def releases():
    data = LAB["load"]()
    for mount in ("202/0", "202/1", "5/0"):
        level = int(mount.split("/")[0])
        layouts = [LAB["layout"](level, flip) for flip in range(2)]
        roster = LOW if level == 5 else HIGH
        for _, at in layouts:
            assert tuple(at[u] for u in LOW) == roster
        trials = [LAB["trials"](data[f"{mount}/{flip}"]) for flip in range(2)]
        for opening, pair in enumerate(zip(*trials, strict=True)):
            if opening not in DOORS["M"]["SWITCHES"]:
                continue
            assert all(LAB["reverse_intakes"](pair[0][u]) == pair[1][u] for u in roster)
            e, n, sends = panel(layouts[0][0], pair[0], roster)
            assert panel(layouts[1][0], pair[1], roster) == (e, n, sends)
            if level == 202:
                observed = late_pairs(layouts[0][0], pair[0], e, n)
                assert observed == ([95, 99, 103] if mount == "202/0" else [99, 104, 109])
            else:
                sphere_control(layouts[0][0], pair[0])
            yield mount, opening, e, n, sends


def example(edges, sites=LOW):
    """Solve equal passage lengths with room between consecutive local events."""
    links = defaultdict(list)
    for (u, v, _), (i, j) in edges.items():
        links[u, i].append(((v, j), 64))
        links[v, j].append(((u, i), -64))
    for u in sites:
        for i in range(1, LIMIT):
            links[u, i].append(((u, i + 1), 32))
    dates = {(u, i): 0 for u in sites for i in range(1, LIMIT + 1)}
    todo = deque(dates)
    while todo:
        a = todo.popleft()
        for b, step in links[a]:
            if dates[b] < dates[a] + step:
                dates[b] = dates[a] + step
                assert dates[b] <= 64 * len(dates)
                todo.append(b)
    return dates


def tick(u, i):
    return (1, i, u)


def fit(edges, inputs):
    """Eliminate response dates before delays. All operations are integral."""
    pivots = {}
    for (u, v, _), (i, j) in sorted(edges.items(), key=lambda edge: max(edge[1])):
        delay = (0, u, v, inputs[v, j])
        row = {tick(v, j): 1, tick(u, i): -1, delay: -1}
        residual = DOORS["reduce"](row, pivots)
        if residual:
            pivots[max(residual)] = residual
    return pivots


def same(pivots, x, y, a, b):
    """Do the matched passages force x - y = a - b?"""
    row = Counter([tick(*x), tick(*b)])
    row.subtract([tick(*y), tick(*a)])
    return not DOORS["reduce"]({q: v for q, v in row.items() if v}, pivots)


def forecast(exterior, inputs, sends):
    """Only two anchors at U. No incoming dates or later payer sets at U."""
    assert all(v != U for u, v, _ in exterior)
    assert all(v != U for v, _ in inputs)
    pivots = fit(exterior, inputs)
    dates = example(exterior)
    by_date = {dates[U, j]: j for j in range(1, LIMIT + 1)}
    assert len(by_date) == LIMIT
    result = {}
    for u, i in sends:
        anchor = 1 if u == P else 2
        # A forced equality must hold in this particular fit. Use it only
        # to locate a candidate, then prove the equality on all fits.
        j = by_date.get(dates[u, i] - dates[u, anchor] + dates[U, anchor])
        if j and same(pivots, (U, j), (U, anchor), (u, i), (u, anchor)):
            result[u, i] = j
    return result, pivots


def regular(pivots, site):
    for i in range(1, LIMIT):
        if not same(pivots, (site, i + 1), (site, i), (U, 2), (U, 1)):
            return i - 1
    return LIMIT - 1


def door_test(edges, inputs, limit):
    """In the intake model ask separately about the return and the waits."""
    subset = {k: v for k, v in edges.items() if max(v) <= limit}
    labels, pivots, _ = DOORS["system"](subset, inputs)
    routes = {(u, i, v): j for (u, v, _), (i, j) in subset.items()}
    row = Counter()
    for i, v, sign in ((1, S, 1), (2, P, -1)):
        j = routes[U, i, v]
        assert routes[v, j, U] == i + 1
        for a, b, k in ((U, v, i), (v, U, j)):
            row[labels["f", a, b]] += sign
            row[labels["h", a, inputs[a, k]]] += sign
    equal = not DOORS["reduce"]({q: v for q, v in row.items() if v}, pivots)
    waits = [k for label, k in labels.items() if label[:2] == ("h", C)]
    common = len(waits) == 7 and all(
        not DOORS["reduce"]({waits[0]: 1, k: -1}, pivots) for k in waits[1:]
    )
    return equal, common


def late_pairs(chart, books, edges, inputs):
    """Use only the two arms beyond calibration, then reveal S's responses."""
    reader = run_path(str(HERE / "paired_arrival/read.py"))
    aliases = dict(zip(HIGH, LOW, strict=True))
    a, b = 1937, 1942
    sites = {x for x in HIGH if aliases[x] in (D, a, b, C, U)}
    sent, heard, payers, issue = reader["ledger"](chart, books, sites)
    at = dict(zip(LOW, HIGH, strict=True))

    def arm(start, route):
        terms = []
        i = start
        for u, v in pairwise(route):
            key = issue[at[u], i, at[v]]
            assert i > LIMIT
            if v == S:
                return key, terms
            i, payload = heard[key]
            assert payload == sent[key][1]
            group = tuple(sorted(aliases.get(w, -1 - w) for w in payers[at[v], i]))
            terms.append((0, u, v, group))
        raise AssertionError("Missing last issue")

    pivots = fit(edges, inputs)
    options = {
        x: {(0, x, S, inputs[S, j]) for (u, v, _), (_, j) in edges.items()
            if u == x and v == S}
        for x in (b, U)
    }
    assert len(options[b]) == len(options[U]) == 3
    pairs = []
    for start in (82, 85, 88):
        x, left = arm(start, (D, a, b, S))
        y, right = arm(start, (D, C, U, S))
        for first, second in product(options[b], options[U]):
            row = Counter(left + [first])
            row.subtract(right + [second])
            assert not DOORS["reduce"]({q: v for q, v in row.items() if v}, pivots)
        pairs.append((x, y))

    # Check the domain separately. An unseen terminal payer set would void the test.
    _, received, end, terminal = reader["ledger"](chart, books, {at[S]})
    indices = reader["reveal"](pairs, sent, received)
    for i in indices:
        assert set(end[at[S], i]) == {at[b], at[U]}
        assert all((0, x, S, tuple(sorted((b, U)))) in options[x] for x in (b, U))
        assert any(j == i for _, j, _ in terminal)
    return indices


def by_order(exterior, sends, sites=LOW):
    """Use only the last preceding U response and order on each sender."""
    past = defaultdict(set)
    for (u, v, _), (i, j) in exterior.items():
        past[v, j].add((u, i))
    for u in sites:
        for i in range(2, LIMIT + 1):
            past[u, i].add((u, i - 1))
    latest = {}
    for x in TopologicalSorter(past).static_order():
        latest[x] = x[1] if x[0] == U else max((latest[y] for y in past[x]), default=0)
    guesses, last = {}, Counter()
    for u, i in sorted(sends):
        last[u] = 1 + max(last[u], latest[u, i])
        guesses[u, i] = last[u]
    return guesses


def sphere_control(chart, books):
    """Test the first order error at S on the larger Level 5 panel."""
    sites = set(DOORS["LOW"])
    for _ in range(2):
        sites.update({v for u in sites for v in chart[u][0] if v in chart})
    assert len(sites) == 41 and set(LOW) <= sites
    roster = (U,) + tuple(sorted(sites - {U}))
    edges, inputs, sends = panel(chart, books, roster, roster)
    example(edges, roster)
    exterior = {k: v for k, v in edges.items() if k[1] != U}
    assert by_order(exterior, sends, roster)[S, 28] == 27
    pivots = fit(exterior, {k: v for k, v in inputs.items() if k[0] != U})
    assert same(pivots, (U, 28), (U, 2), (S, 28), (S, 2))
    assert [j for (u, v, _), (i, j) in edges.items() if (u, i, v) == (S, 28, U)] == [28]


def count_links(exterior, sends):
    """Stronger control. Give every matched passage the same duration."""
    graph = defaultdict(list)
    for (u, v, _), (i, j) in exterior.items():
        graph[u, i].append(((v, j), 1))
        graph[v, j].append(((u, i), -1))
    roots, ranks = {}, {}
    for start in sorted(graph):
        if start in roots:
            continue
        queue = [start]
        roots[start], ranks[start] = start, 0
        for a in queue:
            for b, step in graph[a]:
                if b not in roots:
                    roots[b], ranks[b] = start, ranks[a] + step
                    queue.append(b)
                assert roots[b] == start and ranks[b] == ranks[a] + step
    by_rank = {}
    for site, i in roots:
        if site == U:
            key = (roots[U, i], ranks[U, i])
            assert key not in by_rank
            by_rank[key] = i
    return {
        x: by_rank[roots[x], ranks[x] + 1]
        for x in sends if x in roots and (roots[x], ranks[x] + 1) in by_rank
    }


def witnesses(edges, inputs):
    """One regular timing and a perturbation using a single extra sender bit."""
    dates = example(edges)
    moved = {x: t + 4 * (x[0] == U and P in inputs[x]) for x, t in dates.items()}
    for fit_dates in (dates, moved):
        costs = {}
        for (u, v, _), (i, j) in edges.items():
            delay = fit_dates[v, j] - fit_dates[u, i]
            if fit_dates is dates:
                assert delay == 64
            else:
                assert 60 <= delay <= 68
                if v == U and u in (P, S):
                    assert delay == (68 if u == P else 64)
            bit = u == U and P in inputs[u, i]
            assert costs.setdefault((u, v, inputs[v, j], bit), delay) == delay
        for u in LOW:
            for i in range(1, LIMIT):
                assert fit_dates[u, i + 1] - fit_dates[u, i] >= 28
    assert [moved[U, i + 1] - moved[U, i] for i in (1, 2)] == [124, 132]


def check(mount, opening, edges, inputs, sends):
    witnesses(edges, inputs)
    early = opening in (1, 12)
    cutoff = {"202/0": 61 if early else 45, "202/1": 63 if early else 45, "5/0": 36}[mount]
    assert door_test(edges, inputs, LIMIT) == (True, True)
    assert door_test(edges, inputs, cutoff)[0]
    assert not door_test(edges, inputs, cutoff - 1)[0]
    exterior = {k: v for k, v in edges.items() if k[1] != U}
    outside = {x: group for x, group in inputs.items() if x[0] != U}
    guesses, pivots = forecast(exterior, outside, sends)
    # Reveal the inbound matches only after computing the response indices.
    actual = {(u, i): j for (u, v, _), (i, j) in edges.items() if v == U and u in (P, S)}
    assert actual[P, 1] == 1 and actual[S, 2] == 2
    assert len(set(sends) - actual.keys()) == (0 if mount == "5/0" else 3)
    control = count_links(exterior, sends)
    assert len(control) == {"202/0": 73, "202/1": 75, "5/0": 49}[mount]
    assert guesses.items() <= control.items() <= actual.items()
    early_guess = by_order(exterior, sends)
    assert guesses.items() <= early_guess.items()
    misses = actual.items() - early_guess.items()
    assert len(misses) == (6 if mount == "5/0" else 2)
    assert all(j == early_guess[key] + 1 for key, j in misses)
    if mount == "5/0":
        assert ((S, 28), 28) in misses
    assert guesses[P, 1] == 1 and guesses[S, 2] == 2
    deviations = {(u, i, j) for (u, i), j in guesses.items() if i != j}
    lengths, sent, placed, offsets = {
        "202/0": ((57, 56), 81, 61, {(S, 67, 71), (S, 69, 73)}),
        "202/1": ((59, 58), 81, 63, {(S, 70, 73), (S, 72, 75)}),
        "5/0": ((1, 1), 71, 23, set()),
    }[mount]
    assert (regular(pivots, U), regular(pivots, D)) == lengths
    assert len(set(sends)) == len(sends) == sent
    assert len(guesses) == placed and deviations == offsets
    return placed - 2, sent - placed


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    totals = Counter()
    seen = set()
    for mount, opening, edges, inputs, sends in releases():
        placed, skipped = check(mount, opening, edges, inputs, sends)
        seen.add((mount, opening))
        totals.update(placed=placed, skipped=skipped)
        print(mount, opening, placed, "placed,", skipped, "unresolved")
    assert len(seen) == 15 and totals == {"placed": 705, "skipped": 430}
