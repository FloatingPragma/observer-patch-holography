"""Which local readers can distinguish fixed-opening grants? No service imports."""

from collections import Counter
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "verify.py"))
book, contacts, working, Q = (reader[k] for k in ("book", "contacts", "working", "Q"))


def observation(row, roster, group):
    w, u, v, z, x, a, b, c, n, y = group
    exit_site, = set(contacts(x)) - {u, y}
    edges = {w: u, u: w, v: a, z: n, a: b, b: c, c: u, n: y, y: x, x: exit_site}
    holdings = Counter(group)
    holdings.update(row["grants"])
    sent, received = Counter(), Counter()
    books = {}
    for key, raw in row["books"].items():
        i = int(key)
        doors, payers = roster[key]
        entries = []
        for mark in bytes.fromhex(raw):
            assert 0 <= mark < 6
            if mark < 3:
                j = doors[mark]
                # XX can pay the same initially vacant station twice.
                # All stations outside the guide open at door zero.
                assert holdings[i] >= 2 and edges.get(i, doors[0]) == j
                edges[i] = doors[(mark + 1) % 3]
                sent[i, j] += 1
                holdings[i] -= 1
                entries.append(("out", j))
            else:
                j = payers[mark - 3]
                received[j, i] += 1
                holdings[i] += 1
                entries.append(("in", j))
        books[i] = tuple(entries)
    assert sent == received and max(holdings.values()) == 1
    assert all(holdings[i] == 1 for i in group)
    return books


def entered_first(records, w):
    for direction, partner in records:
        if partner == w:
            return direction == "in"
    return False


def recognize(x_book, u_book, w, u, y):
    return set(x_book[:2]) == {("in", u), ("in", y)} and entered_first(u_book, w)


def read_sign(x_book, u_book, z_book, w, x):
    surplus = sum(1 if action == "out" else -1 for action, _ in x_book)
    if ("in", w) in z_book:
        at_w = 2
    else:
        at_w = int(entered_first(u_book, w) and ("out", w) not in z_book)
    return (at_w * Q[w] + surplus * Q[x]) % 3


def totals(entries):
    return len(entries), sum(tag == "in" for tag, _ in entries)


def first(entries):
    return tuple(i for tag, i in entries if tag == "in")[:2]


def smallest(samples, x, w, simplify):
    # All panels include X and omit W. A silent extra observer cannot help.
    universe = sorted(set().union(*(row.keys() for row, _ in samples)) - {x, w})
    conflicts = []
    for (a, s), (b, t) in combinations(samples, 2):
        def differs(i):
            return simplify(a.get(i, ())) != simplify(b.get(i, ()))

        if s != t and not differs(x):
            conflicts.append({i for i in universe if differs(i)})
    for k in range(len(universe) + 1):
        choices = {frozenset(c) for c in combinations(universe, k)
                   if all(not d.isdisjoint(c) for d in conflicts)}
        if choices:
            return choices
    return set()


def after_capture(slate, group):
    """Whole clearance books in balls about the two outgoing catches."""
    w, u, v, z, x, a, b, c, n, y = group
    k, = set(contacts(x)) - {u, y}
    ell, = set(contacts(c)) - {u, b}
    panel = {k, ell}
    for radius in range(4):
        labels = {}
        pair = None
        for launch, (books, sign) in slate.items():
            response = tuple(books.get(i, ()) for i in sorted(panel))
            if launch == (w, w):
                pair = response
            labels.setdefault(response, []).append(sign * Q[x] % 3)
        if not radius:
            assert Counter(labels[pair]) == {0: 28, 1: 7, 2: 5}
        else:
            assert labels[pair] == [1]
        conflicts = sorted(tuple(sorted(set(g))) for g in labels.values() if len(set(g)) > 1)
        assert conflicts == [
            [(0, 1, 2)] * 2,
            [(0, 1)] + [(0, 2)] * 4,
            [(0, 2)],
            [],
        ][radius]
        if radius == 1:
            for left, right in (((w, u), (u, v)), ((w, x), (v, x))):
                assert all(slate[left][0].get(i) == slate[right][0].get(i) for i in panel)
        panel |= {j for i in panel for j in contacts(i) if working(j)}


def verify():
    data = book(HERE / "sources.json.gz")
    original = book(HERE / "books.json.gz")
    assert data["guides"] == original["guides"]
    assert len(data["guides"]) == 6 and len(data["rosters"]) == 2
    assert data["cases"].keys() == original["cases"].keys()
    count = 0
    controls = Counter()
    for index, group in enumerate(data["guides"]):
        w, u, v, z, x, a, b, c, n, y = group
        neighbourhood = {x}
        for _ in range(2):
            neighbourhood |= {j for i in neighbourhood for j in contacts(i) if working(j)}
        assert w in neighbourhood and z not in neighbourhood and z in contacts(w)
        for priority, roster in enumerate(data["rosters"]):
            for key, (doors, payers) in roster.items():
                assert tuple(doors) == contacts(int(key))
                assert payers == sorted(filter(working, doors), reverse=bool(priority))
            key = f"{index}/{priority}"
            rows = data["cases"][key]
            assert [tuple(r["grants"]) for r in rows] == list(combinations_with_replacement(group, 2))
            full = original["cases"][key]["pair"][0]["cuts"]
            assert rows[0]["books"] == {
                k: "".join(cut["entries"].get(k, "") for cut in full)
                for k in set().union(*(cut["entries"].keys() for cut in full))
            }
            slate = {}
            for row in rows:
                records = observation(row, roster, group)
                launch = tuple(row["grants"])
                sign = sum(Q.get(i, 0) for i in launch) % 3
                rx, ru, rz = (records.get(i, ()) for i in (x, u, z))
                assert recognize(rx, ru, w, u, y) == (launch == (w, w))
                assert read_sign(rx, ru, rz, w, x) == sign
                slate[launch] = records, sign
                count += 1
            pair = slate[w, w][0]

            def rivals(panel, simplify):
                return {launch for launch, (books, _) in slate.items()
                        if all(simplify(books.get(i, ())) == simplify(pair[i]) for i in panel)}

            assert rivals((x, y), tuple) == rivals((x,), tuple) == {(w, w), (u, z), (z, c)}
            assert all(slate[launch][1] == 0 for launch in ((u, z), (z, c)))
            controls[len(rivals((x, y), first)), len(rivals((x, y), totals))] += 1
            one, two = slate[w, z], slate[z, z]
            assert one[1] != two[1]
            assert all(one[0].get(i) == two[0].get(i) for i in neighbourhood - {w})
            assert smallest(slate.values(), x, w, tuple) == {frozenset({u, z})}
            assert smallest(slate.values(), x, w, totals) == {frozenset({u, v, z})}
            after_capture(slate, group)
    print(count, sorted(controls.items()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
