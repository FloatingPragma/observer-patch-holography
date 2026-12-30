"""Independent source, common-ticket, memory and finite-code tests."""

from collections import Counter, deque
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
LOCAL = OLD["LOCAL"]
CATCH = 1574
NEAR = [168, 0, 20, 2, 80, 8, 12, 18, 4]
FAR = [19590, 17272, 17164, 17236, 19612, 17154, 19606, 17162, 17262]
TRIPLES = {106: [1838, 1624, 2022], 154: [500, 1818, 496], 408: [1760, 6086, 5734]}


def load(name):
    obj = json.loads(gzip.decompress((HERE / (name + ".json.gz")).read_bytes()))
    return obj, {int(k): x for k, x in obj["cases"].items()}


def distances(q):
    dist = {CATCH: 0}
    todo = deque(dist)
    while todo:
        u = todo.popleft()
        for v in LOCAL["contacts"](u):
            if v // 2 in q and v not in dist:
                dist[v] = dist[u] + 1
                todo.append(v)
    assert len(dist) == 40800
    return dist


def shared(tickets):
    return next(
        (i for i, c in enumerate(zip(*tickets)) if len(set(c)) > 1),
        min(map(len, tickets)),
    )


def replay(packet, case, path, dates):
    """Recompute the local reports throughout the stopped flight on the two new groups."""
    n = case["through"]
    assert packet["bea"] == 7 and not ({0, 7} & set(path))
    base = packet["opening"]
    pages = {}
    marks = {}
    seen = Counter()
    records = {}
    for name, (h, d, c, _) in case["books"].items():
        u = int(name)
        r = base[name]
        assert (r["hand"], r["debit"], r["credit"], r["stock"], r["labels"]) == (
            h,
            d,
            c,
            1,
            31,
        )
        marks[u] = tuple(r["marks"])
        pages[u] = tuple(r["pages"])
    for i, (u, v) in enumerate(zip(path[:n], path[1 : n + 1], strict=True)):
        # All masks in the visited region are full before the extra grant.
        for x in (u, v):
            seen[x] += 1
        marks[v] = tuple(map(max, zip(marks[u], marks[v], strict=True)))
        pages[v] = tuple(x or y for x, y in zip(pages[v], pages[u], strict=True))
        records.setdefault(v, []).append((dates[i][1], marks[v], pages[v]))
    caught = case["cut"]["record"]
    assert (
        list(marks[CATCH]) == caught["marks"] and list(pages[CATCH]) == caught["pages"]
    )
    report = {}
    for u, k in seen.items():
        raw = bytes.fromhex(case["books"][str(u)][3])[:k]
        assert len(raw) == k and all(code // 8 == 31 for code in raw)
        report[u] = (raw, tuple(records.get(u, [])), u == path[0])
    return report


def trace(rows, q, packet=None):
    legs, local, partial = {}, {}, {}
    for u, case in rows.items():
        path, dates, *_ = LOCAL["flight"](case, q)
        n = case["through"]
        assert path[0] == u and path[n] == CATCH
        if u == CATCH:
            assert n == 0
            continue
        assert path[n - 1] == 1571 and dates[n - 1] == (2322, 2320)
        assert not set(path[: n - 1]) & {1571, CATCH}
        assert case["books"][str(CATCH)] == [1, 2322, 2319, "fcf9"]
        caught = case["cut"]["record"]
        assert (caught["stock"], caught["credit"], caught["debit"]) == (2, 2320, 2322)
        tickets = list(zip(path[:-1], path[1:], dates, strict=True))
        legs[u] = tickets[:n], tickets[n:]
        counts = Counter(path[:n]) + Counter(path[1 : n + 1])
        partial[u] = {}
        for v, k in counts.items():
            h, d, c, raw = case["books"][str(v)]
            partial[u][v] = (h, d, c, raw[: 2 * k])
        if packet is not None:
            local[u] = replay(packet, case, path, dates)
    return legs, local, partial


def meters(q):
    raw = gzip.decompress((HERE.parent / "ninths.gz").read_bytes())
    t = dict(zip(sorted(q), raw, strict=True))
    assert t[0] == 1 and all(x < 9 and x % 3 == q[u] for u, x in t.items())
    for a, b in product(range(3), repeat=2):
        w = {2 * u: (x + 3 * a * q[u]) % 9 for u, x in t.items()}
        w.update({2 * u + 1: (-x + 3 * b * q[u]) % 9 for u, x in t.items()})
        yield a, w


def catch_tests():
    q, near = OLD["chart"]()
    original, direct = load("books")
    remote, far = load("region")
    controls, three = load("triples")
    assert set(direct) == set(NEAR + [10, CATCH]) and set(far) == set(FAR)
    assert set(three) == set(sum(TRIPLES.values(), []))
    assert original["blank"]["record"]["credit"] == 2319
    assert direct[CATCH]["books"][str(CATCH)][3] == "f9"
    assert direct[CATCH]["cut"]["record"]["stock"] == 2
    assert direct[CATCH]["cut"]["digest"] != direct[0]["cut"]["digest"]
    allcases = direct | far | three
    for stop in ("cut", "end"):
        assert len({x[stop]["digest"] for u, x in allcases.items() if u != CATCH}) == 1
    legs, _, early = trace(direct, q)
    long, wide, later = trace(far, q, remote)
    controls_legs, _, traces = trace(three, q, controls)
    assert shared([long[u][0][::-1] for u in FAR]) == 1740
    assert all(long[u][1] == long[FAR[0]][1] for u in FAR)
    assert len(long[FAR[0]][1]) == 73
    assert len({tuple(x["cut"]["record"]["marks"]) for x in direct.values()}) == 3
    assert all(x["cut"]["record"]["marks"] == [2655, 2668] for x in far.values())
    dist = distances(q)
    records = set().union(*wide.values())
    diff = sorted(
        (dist[u], u) for u in records if len({x.get(u) for x in wide.values()}) > 1
    )
    assert diff[0] == (83, 17175) and sum(d <= 82 for d in dist.values()) == 14478
    assert len({x.get(17175) for x in wide.values()}) == 2
    assert len({x.get(17175, (b"",))[0] for x in wide.values()}) == 2
    assert {u for u in FAR if wide[u].get(17175)} == {17236, 17262, 17272}
    assert all(
        wide[u][17175][0] == bytes.fromhex("fdf9") for u in (17236, 17262, 17272)
    )
    assert direct[10]["cut"]["record"]["marks"] != direct[0]["cut"]["record"]["marks"]
    assert all(len(long[u][1]) == 73 for u in FAR)
    print(
        "Nine distant donors. Shared dated payments through 1574:",
        1740,
        "first divergence",
        diff[0],
    )
    for n, donors in TRIPLES.items():
        before, after = zip(*(controls_legs[u] for u in donors), strict=True)
        assert (
            all(len(b) == n for b in before) and shared([b[::-1] for b in before]) == 49
        )
        assert shared(after) == (87 if n == 106 else 35)
        assert len(set(map(tuple, after))) == (1 if n == 106 else 2)
        if n == 106:
            assert all(len(b) == 87 for b in after)
            assert all(three[u]["cut"] == three[donors[0]]["cut"] for u in donors)
        print(donors, "through catch", n, "remaining lengths", list(map(len, after)))
    assert all(legs[u][1] == legs[0][1] for u in NEAR + [10])
    # Source identity is used for comparison only after decoding the records.
    for a, w in meters(q):
        values = {}
        for u, books in (early | later | traces).items():
            held = (OLD["closing"](books, w) + w[CATCH]) % 9
            closed = OLD["closing"](allcases[u]["books"], w)
            assert held == closed == w[u]
            values[u] = held
        for group in (NEAR, FAR):
            assert [values[u] for u in group] == [(1 + 3 * a) * j % 9 for j in range(9)]
        assert values[10] == values[0]
        for donors in TRIPLES.values():
            assert [values[u] for u in donors] == [0, 3, 6]
    # Grounded collective measurement distinct from the local unit contribution.
    assert len(near) == 20400
    print(
        "All nine allowed lifts: two complete residue sets. All three held triples give 0,3,6."
    )


if __name__ == "__main__":
    assert __debug__
    catch_tests()
