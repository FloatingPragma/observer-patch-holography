"""Audit the bounded 202 experiment from two-sided local words and priced tasks."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "chart.py"))
G, depth, sign, ring, menu, initial = (
    C[k] for k in ("G", "depth", "sign", "ring", "menu", "initial")
)


def archive(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def decode(raw):
    return {int(u): bytes.fromhex(w) for u, w in raw.items()}


def contact_check(raw, ready, priority):
    """Return issue counts and new doors. Each ordered packet has two copies off the drain."""
    book = decode(raw)
    assert book.keys() <= G.keys()
    end = ready.copy()
    out = Counter()
    for u, word in book.items():
        assert all(x % 8 < 6 for x in word)
        for x in word:
            k = x % 8
            if k < 3:
                assert k == end[u]
                end[u] = (end[u] + 1) % 3
                out[u, k] += 1
        for k in set(x % 8 for x in word):
            if k < 3:
                v = G[u][k]
                if v == -1:
                    continue
                slot = 3 + priority[v].index(u)
            else:
                v = priority[u][k - 3]
                assert v in G
                slot = G[v].index(u)
            assert [x // 8 for x in word if x % 8 == k] == [
                x // 8 for x in book[v] if x % 8 == slot
            ]
    return out, end


def excess(out, funds):
    left = Counter(funds)
    for (u, k), n in out.items():
        left[u] -= n
        left[G[u][k]] += n
    return {i: n for i, n in left.items() if n}


def close(out, funds):
    assert excess(out, funds) == ({-1: sum(funds.values())} if funds else {})


def flux(out, funds):
    """Each cut counts the two groups independently, inward and outward."""
    crossings = Counter()
    for (u, k), n in out.items():
        v = G[u][k]
        r = depth[u // 2]
        if v == -1:
            assert r >= 21
            continue
        s = depth[v // 2]
        cut = max(r, s)
        if cut <= 21:
            assert abs(s - r) == 1 and sign(u) == sign(v)
            crossings[cut, sign(u), s - r] += n
    for cut in range(1, 22):
        for lane in (-1, 1):
            expect = sum(
                n for u, n in funds.items() if depth[u // 2] < cut and sign(u) == lane
            )
            assert crossings[cut, lane, 1] - crossings[cut, lane, -1] == expect
    return crossings


def follow(raw, u, priority, ticks):
    """A single moving surplus fixes the route. Count each arrival on its own clock."""
    book = decode(raw)
    index = Counter()
    ticks = ticks.copy()
    path = []
    while u != -1:
        path.append((u, ticks[u]))
        word = book[u][index[u]]
        index[u] += 1
        k = word % 8
        assert k < 3
        v = G[u][k]
        if v != -1:
            assert book[v][index[v]] == word - k + 3 + priority[v].index(u)
            index[v] += 1
            ticks[v] += 1
        u = v
    assert all(index[i] == len(t) for i, t in book.items())
    return path, ticks


def calibration(data):
    assert data["parent"] == C["baseline"]["parent"]["postflight"]
    starts = {int(k): x for k, x in data["start"].items()}
    assert starts.keys() == G.keys()
    ticks, ready, priority = ({u: x[k] for u, x in starts.items()} for k in range(3))
    assert all(sorted(priority[u]) == sorted(G[u]) and ready[u] in range(3) for u in G)
    assert sum(r <= 21 for r in depth.values()) == 694 and len(ring) == 126
    for u, row in G.items():
        r = depth[u // 2]
        if r < 21:
            assert -1 not in row
        for v in row:
            if v != -1 and max(r, depth[v // 2]) <= 21:
                assert sign(u) == sign(v)
    for i, j in zip([0, 1, 4, 9, 3], [1, 4, 9, 3, 0], strict=True):
        assert j in C["homes"][i]
    return ticks, ready, priority


def first_checks(rows, ready, priority):
    observations = []
    for u, (v, arms) in zip(initial, rows, strict=True):
        assert v == G[u][ready[u]]
        prices = []
        for grant, (prep, payer, receiver) in zip((u, v), arms, strict=True):
            transfers, at = contact_check(prep, ready, priority)
            assert excess(transfers, {grant: 1}) == {v: 1}
            assert sum(transfers.values()) == (grant == u)
            new, _ = contact_check(payer, at, priority)
            got, _ = contact_check(receiver, at, priority)
            assert new == {(u, at[u]): 1} and got == {(v, at[v]): 1}
            prices.append((G[u][at[u]], G[v][at[v]]))
        assert prices[0][0] != prices[1][0] and prices[0][1] == prices[1][1]
        observations.append((u, v, prices))
    return observations


def measure(data):
    ticks, ready, priority = calibration(data)
    first = first_checks(data["first"], ready, priority)
    free, held, work, windows, flights = {}, {}, {}, {}, {}
    for f, (grants, raw, orders) in zip(menu, data["trials"], strict=True):
        assert tuple(grants) == f and len(orders) == 2
        funds = Counter(f)
        free[f], _ = contact_check(raw, ready, priority)
        close(free[f], funds)
        windows[f] = flux(free[f], funds)
        if len(f) == 1:
            path, _ = follow(raw, f[0], priority, ticks)
            flights[f[0]] = path
            until = next(i for i, (u, _) in enumerate(path) if depth[u // 2] == 21)
            assert all(sign(u) == sign(f[0]) for u, _ in path[: until + 1])
        for order, (stop, prices, claims, rest) in enumerate(orders):
            prefix, at = contact_check(stop, ready, priority)
            assert all(depth[u // 2] < 21 for u, k in prefix)
            saved = Counter({int(k): n for k, n in prices.items()})
            assert saved.keys() == set(ring) and excess(prefix, funds) == dict(+saved)
            assert sum(saved.values()) == len(f)
            assert sum(sign(i) * n for i, n in saved.items()) == sum(sign(u) for u in f)
            taken, later = contact_check(claims, at, priority)
            assert taken == Counter(
                (u, (at[u] + j) % 3) for u, n in saved.items() for j in range(n)
            )
            after, _ = contact_check(rest, later, priority)
            assert prefix + taken + after == free[f]
            if order == 0:
                held[f], work[f] = prefix, +saved
            else:
                assert held[f] == prefix and work[f] == +saved
    odd = []
    for raw in data["odd"]:
        turns, ready = contact_check(raw, ready, priority)
        close(turns, {0: 1})
        path, ticks = follow(raw, 0, priority, ticks)
        odd.append((len(path), [(i, t) for i, (u, t) in enumerate(path) if u == 1]))
    return free, held, work, windows, flights, first, odd


def contrast(joint, one, two):
    return {
        e: change
        for e in set(joint) | set(one) | set(two)
        if (change := joint[e] - one[e] - two[e])
    }


def payers(turns):
    paid = Counter()
    for (u, _), n in turns.items():
        paid[u] += n
    return paid


def groups(singles, joints):
    """Anonymous source indices only, no lane or position information."""
    parts = [{i} for i in range(len(singles))]
    clash = 0
    resolved = []
    for (i, j), joint in joints.items():
        a, b = payers(singles[i]), payers(singles[j])
        shared = set(a) & set(b)
        unfinished = {u for u in shared if a[u] % 3 and b[u] % 3}
        # These particular pairs fall into the two provable cases.
        assert not shared or unfinished
        different = contrast(joint, singles[i], singles[j])
        assert bool(different) == bool(unfinished)
        assert all(any((u, k) in different for k in range(3)) for u in unfinished)
        if different:
            clash += 1
            resolved.append(sum(G[u][k] != -1 for u, k in different))
            merged = parts[i] | parts[j]
            for x in merged:
                parts[x] = merged
    assert min(resolved) == 66
    return clash, [sorted(part) for i, part in enumerate(parts) if min(part) == i]


def pairs(data, free):
    _, ready, priority = calibration(data)
    programs = archive("pairs.json.gz")
    sources = [f[0] for f in menu if len(f) == 1]
    indices = list(combinations(range(len(sources)), 2))
    a, b = initial
    receipts = []
    dose_book = {}
    comparisons = [{u: 1} for u in sources] + [
        {sources[i]: 1, sources[j]: 1} for i, j in indices
    ]
    for n in (3, 9, 27, 81):
        comparisons.extend([{a: n}, {b: n}, {a: n, b: n}])
    for inputs, (raw, first, second) in zip(comparisons, programs, strict=True):
        assert inputs == {int(k): n for k, n in raw.items()}
        paid, _ = contact_check(first, ready, priority)
        assert first == second
        close(paid, inputs)
        flux(paid, inputs)
        if tuple(inputs) in free and max(inputs.values()) == 1:
            assert paid == free[tuple(inputs)]
        if set(inputs) <= set(initial):
            dose_book[tuple(inputs), max(inputs.values())] = paid
        receipts.append(paid)
    n = len(sources)
    interactions, parts = groups(
        receipts[:n], dict(zip(indices, receipts[n : n + len(indices)], strict=True))
    )
    families = [[sources[i] for i in group] for group in parts]
    assert interactions == 45 and list(map(len, parts)) == [8, 8]
    # Only now compare those groups with the previously oriented detector.
    assert [{sign(u) for u in g} for g in families] == [{1}, {-1}]
    assert sum(sum(m.values()) for m in receipts) == 578866
    scan = {}
    for n in (1, 3, 9, 27, 81):
        one, two, both = [dose_book[key, n] for key in ((a,), (b,), (a, b))]
        delta = contrast(both, one, two)
        scan[n] = len(delta), sum(delta.values())
    assert scan == {
        1: (0, 0),
        3: (0, 0),
        9: (1784, -1178),
        27: (4221, 51),
        81: (7930, 3682),
    }
    return families, scan, dose_book


def dose_test(data, dose_book):
    _, ready, priority = calibration(data)
    a, b = initial
    rows = iter(archive("doses.json.gz"))
    tests = []
    for n in range(1, 10):
        free = []
        local = []
        saved = []
        windows = []
        for src in ((a,), (b,), (a, b)):
            inputs, words, (stop, prices, claims, rest) = next(rows)
            funds = {int(i): m for i, m in inputs.items()}
            assert funds == dict.fromkeys(src, n)
            paid, _ = contact_check(words, ready, priority)
            close(paid, funds)
            if (src, n) in dose_book:
                assert paid == dose_book[src, n]
            windows.append(flux(paid, funds))
            held, at = contact_check(stop, ready, priority)
            assert all(depth[u // 2] < 21 for u, k in held)
            gained = Counter({int(i): m for i, m in prices.items()})
            assert gained.keys() == set(ring) and excess(held, funds) == dict(+gained)
            assert sum(gained.values()) == n * len(src)
            assert sum(sign(i) * m for i, m in gained.items()) == n * sum(
                sign(u) for u in src
            )
            taken, end = contact_check(claims, at, priority)
            assert taken == Counter(
                (u, (at[u] + j) % 3) for u, m in gained.items() for j in range(m)
            )
            after, _ = contact_check(rest, end, priority)
            assert held + taken + after == paid
            local.append(held)
            free.append(paid)
            saved.append(gained)
        assert not contrast(local[2], local[0], local[1])
        assert not contrast(saved[2], saved[0], saved[1])
        x, y = map(payers, free[:2])
        changed = contrast(free[2], free[0], free[1])
        shared = set(x) & set(y)
        incomplete = {u for u in shared if x[u] % 3 and y[u] % 3}
        if n == 5:
            assert [sum(counts.values()) for counts in free] == [5685, 4449, 9366]
            assert [windows[2][21, s, d] for s in (1, -1) for d in (1, -1)] == [
                81,
                76,
                73,
                68,
            ]
        other = windows[0][21, -1, -1] + windows[1][21, 1, -1]
        tests.append(
            (len(shared), len(incomplete), len(changed), sum(changed.values()), other)
        )
    assert next(rows, None) is None
    return tests


def audit():
    data = archive("books.json.gz")
    free, held, work, windows, flights, first, odd = measure(data)
    assert odd == [(1642, []), (59, []), (774, [(261, 1934)])]
    assert first == [
        (1338, 1229, [(1225, 1338), (1229, 1338)]),
        (1339, 1224, [(1456, 1117), (1224, 1117)]),
    ]
    assert sum(sum(q.values()) for q in free.values()) == 74538
    assert sum(sum(q.values()) for q in held.values()) == 13446
    for u, steps, arrival, net in [
        (1338, 197, (101, 1686), (13, 12)),
        (1339, 157, (670, 1510), (4, 3)),
    ]:
        path = flights[u]
        assert path[steps] == arrival and work[u,] == {arrival[0]: 1}
        assert sum(held[u,].values()) == steps
        assert tuple(windows[u,][21, sign(u), k] for k in (1, -1)) == net
        assert all(windows[u,][21, -sign(u), k] == 0 for k in (1, -1))
        # A naive even/odd rule reverses after every working crossing.
        assert path[0][0] % 2 != path[1][0] % 2 and sign(path[0][0]) == sign(path[1][0])
    assert work[1338, 1339] == {101: 1, 670: 1}
    for tab in (held, work, free):
        same = different = 0
        for f in menu:
            if len(f) != 2 or f[1] in initial:
                continue
            u, v = f
            if contrast(tab[f], tab[u,], tab[v,]):
                if sign(u) == sign(v):
                    same += 1
                else:
                    different += 1
        assert (same, different) == ((12, 0) if tab is free else (10, 0))
    assert work[1338, 570] == {101: 1, 247: 1}
    assert work[1338, 571] == {101: 1, 670: 1}
    assert work[1339, 571] == {670: 1, 486: 1}
    assert work[1339, 570] == {101: 1, 670: 1}
    assert work[570,] == {101: 1} and work[571,] == {670: 1}
    families, scan, doses = pairs(data, free)
    tests = dose_test(data, doses)
    assert tests == [(0, 0, 0, 0, 0)] * 4 + [
        (554, 117, 2160, -768, 9),
        (554, 117, 2160, -768, 9),
        (561, 116, 2698, -264, 9),
        (561, 116, 1860, -1102, 9),
        (561, 116, 1784, -1178, 9),
    ]
    # Independent witness for the fifth dose. Read a real credit in the joint arm.
    rows = archive("doses.json.gz")[12:15]
    tick, _, order = data["start"]["247"]
    payers_at_247 = [
        [order[x % 8 - 3] for x in bytes.fromhex(r.get("247", "")) if x % 8 >= 3]
        for _, r, _ in rows
    ]
    assert tick == 1759 and payers_at_247 == [[200], [], [200, 298, 200, 198]]
    assert [r[1]["247"] for _, _, r in rows] == [1, 0, 1]
    return dict(
        families=families,
        scan=scan,
        doseTests=tests,
        odd=odd,
        first=first,
        arrival=[flights[1338][197], flights[1339][157]],
        jointCredit=tick + 2,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
