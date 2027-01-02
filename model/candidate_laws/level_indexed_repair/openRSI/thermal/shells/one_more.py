"""All seven extra stops and two finite memory bounds. See ONE_MORE.md."""

from collections import Counter, defaultdict
from itertools import combinations, pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_one_more.py"))
S = run_path(str(HERE / "second_dial.py"))
R = S["R"]
Y, B = 6118, 6369
FIRST = "7b491610113230ada35853ea4490ed654839b73322eacc4d1bbe5c3308477e4f"
ALL = "f8c6a3c4e73ba2cfb704c51a71d8c70a9fba737b23434c5fac3de6e4b681428b"


def chain(links, start, h, e, rev):
    p = []
    sides = dict(start)
    notes = defaultdict(list)
    u = h
    first = True
    while u in links:
        p.append(u)
        w = links[u][sides[u]]
        notes[u].append(248 + sides[u])
        sides[u] = (sides[u] + 1) % 3
        if u == B and first:
            first = False
            for _ in range(e):
                assert links[u][sides[u]] not in links
                notes[u].append(248 + sides[u])
                sides[u] = (sides[u] + 1) % 3
        if w in links:
            slots = sorted([v for v in links[w] if v in links], reverse=rev)
            notes[w].append(251 + slots.index(u))
        u = w
        assert len(p) < 5000
    return p, notes


def visits(p):
    return [i for i, u in enumerate(p) if i and u == Y]


def records():
    load = run_path(str(HERE / "first_response.py"))["load"]
    _, links, hand, book, paths, jobs = A["A"]["experiments"]()
    start = {u: (hand[u] + sum(r[:3])) % 3 for u, r in book.items()}
    old = S["closed"](S["read"]())
    results = dict(old)
    changed = {}
    for h, base in paths.items():
        assert (
            chain(links, start, h, 0, False)[0]
            == base
            == chain(links, start, h, 1, False)[0]
        )
        p = chain(links, start, h, 2, False)[0]
        assert p[: len(base)] == base
        if p != base:
            changed[h] = p
    assert set(changed) == {Y, 5636, 5873, 5877}
    new = {(h, i) for h, p in changed.items() for i in range(jobs[h], len(visits(p)))}
    assert new == {(Y, 4), (Y, 5), (Y, 6), (5636, 5), (5873, 5), (5873, 6), (5877, 5)}
    for full, file, digest in (
        (False, "one_more.json.gz", FIRST),
        (True, "all_stops.json.gz", ALL),
    ):
        panels = load(file, digest)
        assert len(panels) == 2
        for rev, panel in enumerate(panels):
            cases = A["extension"]() if full else A["cases"]()
            for (h, e, t), line in zip(cases, panel, strict=True):
                assert line[:3] == [h, e, t]
                p, notes = chain(links, start, h, e, bool(rev))
                j = (t or 5) if full else 5
                v = A["A"]["helper"](links, h, j)
                if not t:
                    assert line[3:] == [bytes(notes[u]).hex() for u in (Y, B, v)]
                    continue
                i = visits(p)[j - 1]
                before, after = S["replay_closed"](links, start, p, i, v, e, rev)
                assert after == line[3:]
                w = bytes.fromhex(after[0])
                cut = len(bytes.fromhex(before[0]))
                assert w[:cut] == bytes(notes[Y][:cut])
                end = next(a for a in range(cut + 2, len(w)) if w[a] < 251)
                slots = sorted(links[Y], reverse=bool(rev))
                senders = [slots[x - 251] for x in w[cut + 2 : end]]
                assert v in senders
                yes = B in senders
                S["fit"](results, (h, j - 1, e), yes)
    assert set(results) - set(old) == {(h, i, 2) for h, i in new}
    assert all(not results[h, i, 2] for h, i in new)
    assert results[5636, 4, 2] and results[6114, 1, 2]
    print("New stops", sorted(new))
    return results, links, {h: changed.get(h, paths[h]) for h in jobs}


def dates(results, links, paths):
    _, edges = R["LAB"]["extended"](links)
    R["sources"]()
    at = defaultdict(list)
    for h, p in paths.items():
        if h == Y:
            continue
        t = visits(p)
        for j, i in enumerate(t):
            assert (i - t[0]) % 2 == 0
            when = (i - t[0]) // 2
            at[when].append((h, j + 1, p[t[0] - 1], j % 3, results[h, j, 2]))
    assert sum(map(len, at.values())) == 89
    bad = {t for t, row in at.items() if len({r[3:] for r in row}) > 1}
    assert bad == {36}
    for row in at.values():
        assert all(x[2] != y[2] or x[3:] == y[3:] for x, y in combinations(row, 2))
    assert set(at[36]) == {(5877, 6, 5877, 2, False), (6114, 2, 5873, 1, True)}
    for h, j, _, _, _ in at[36]:
        p = paths[h]
        t = visits(p)
        walk = p[t[0] : t[j - 1] + 1]
        count = Counter(pairwise(walk))
        assert len(walk) == 73 and all(
            count[v, u] == n and tuple(sorted((u, v))) in edges
            for (u, v), n in count.items()
        )
        assert count[Y, B] == (2 if h == 5877 else 0)
    print("Equal-payment collisions", bad, at[36])


def by_payer(results, paths):
    # The two extra earlier payments to collection are off the through path.
    records = {5873: {}, 5877: {}}
    for h, p in paths.items():
        times = visits(p)
        payer = p[times[0] - 1]
        row = records[payer]
        for i, pos in enumerate(times):
            t, r = divmod(pos - times[0], 2)
            assert r == 0
            S["fit"](row, (t, -1), i % 3)
            for e in range(3):
                if (h, i, e) in results:
                    S["fit"](row, (t, e), results[h, i, e])

    def zeros(a, b):
        return {
            i - j
            for (i, k), v in a.items()
            for (j, lbl), w in b.items()
            if k == lbl and v != w
        }

    a, b = records.values()
    assert set(range(1, 58)) - zeros(a, a) == {19, 42, 43}
    assert len({k % 42 for k in zeros(a, b)}) == 42
    assert set(range(43)) - {k % 43 for k in zeros(a, b)} == {31}
    cyclic = {}
    for row, offset in [(a, 0), (b, 31)]:
        for (t, k), value in row.items():
            S["fit"](cyclic, ((t + offset) % 43, k), value)
    print("Two first payers, minimum dimension 43, shift 31")


def dimensions(results):
    words = {}
    for (h, i, e), yes in results.items():
        key = h == Y, i
        row = words.setdefault(key, {-1: i % 3})
        S["fit"](row, e, yes)
    assert len(words) == 14

    def differs(a, b):
        p, q = words[a], words[b]
        return any(p[k] != q[k] for k in p.keys() & q.keys())

    for m, n, irreversible, unitary in ((5, 4, 8, 9), (5, 5, 9, 10), (7, 7, 12, 14)):
        slots = [(s, i) for s in (False, True) for i in range(n if s else m)]
        free = []
        for a, b in combinations(slots, 2):

            def separates(k):
                x = (a[0], a[1] + k)
                y = (b[0], b[1] + k)
                return x in slots and y in slots and differs(x, y)

            if not any(separates(k) for k in range(m)):
                free.append((a, b))
            assert any(separates(k) for k in range(-m, m))
        # Every pair outside a disjoint matching is distinguishable
        # by an immediate question or a common future question.
        assert len(slots) == unitary and unitary - len(free) == irreversible
        assert len({x for pair in free for x in pair}) == 2 * len(free)
        # Check labels and successor consistency on the merged histories.
        code = {x: x for x in slots}
        for a, b in free:
            code[b] = a
        edges = {}
        for s, i in slots:
            nxt = (s, i + 1)
            if nxt in code:
                S["fit"](edges, code[s, i], code[nxt])
        print(
            "per receipt",
            m,
            n,
            "general",
            irreversible,
            "unitary",
            unitary,
            "merges",
            free,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    results, links, paths = records()
    dates(results, links, paths)
    dimensions(results)
    by_payer(results, paths)
