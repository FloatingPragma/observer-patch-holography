"""Fifteen signed entries with exactly the relations of I(K5), in runs of level-indexed repair on complete spheres.

Run: python3 -IBS occurrence.py   (about five seconds, fixed openings)
     python3 -IBS occurrence.py --settle-2   also settles Level 2 with the reference (under two minutes)
The Python reference of the law runs unchanged. It needs numpy.
An entry is written (register, position in its book), with positions from 1. Home h has the registers 2h and 2h + 1.
"""
import sys
from itertools import combinations
from pathlib import Path

if sys.flags.no_site:                                   # -S hides installed packages, and the reference needs numpy
    import site
    site.main()
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from opening import prepare  # noqa: E402
from reference import run  # noqa: E402
from screen import Screen  # noqa: E402

EDGES = list(combinations(range(5), 2))                 # the order of B12 B13 B14 B15 B23 B24 B25 B34 B35 B45
PATTERN = {(v, 5 + k) for k, e in enumerate(EDGES) for v in e}

# A1 to A5 and the ten B, as (level, hand seed, reversed priority, half services, entries)
LISTED = (
    (0, 1486, False, 2, [(0, 1), (2, 1), (4, 1), (6, 1), (8, 1), (14, 5), (18, 5), (3, 2), (5, 2), (1, 2), (22, 5),
                         (7, 2), (9, 2), (26, 5), (32, 5)]),
    (1, 1486, False, 5, [(51, 4), (103, 4), (45, 4), (5, 4), (89, 4), (83, 14), (56, 11), (8, 11), (29, 9), (21, 15),
                         (20, 11), (82, 12), (65, 9), (9, 14), (57, 14)]),
    (1, 1486, True, 5, [(51, 4), (103, 4), (45, 4), (5, 4), (89, 4), (83, 15), (56, 12), (8, 12), (29, 9), (21, 15),
                        (20, 12), (82, 11), (65, 9), (9, 15), (57, 15)]),
    (2, 1486, False, 9,  [(618, 7), (542, 1), (275, 3), (498, 1), (300, 1), (432, 18), (409, 26), (607, 14), (471, 26),
                          (390, 23), (567, 27), (591, 27), (428, 17), (257, 15), (449, 15)]),
    (2, 1477, False, 10, [(604, 1), (396, 7), (72, 7), (471, 4), (358, 1), (521, 15), (269, 20), (585, 15), (472, 30),
                          (80, 23), (596, 23), (518, 24), (175, 26), (32, 29), (233, 21)]),
    (3, 1486, False, 21, [(468, 13), (966, 7), (4, 19), (2322, 1), (570, 1), (778, 59), (139, 38), (2135, 63), (399, 32),
                          (39, 56), (2032, 35), (70, 54), (312, 54), (391, 32), (1686, 30)]),
)


# ---------- the order of the entries ----------

def signed_books(a, out):
    """For each register the list of its entries: None for an issue, the matching issue for a receipt.

    Uses the opening and the signed books alone. The m-th issue on a directed contact belongs to the m-th receipt on it.
    """
    tape, at, issues, books = bytes(out["tape"]), 0, {}, []
    for u in range(a.sink):
        size = int(out["debit"][u] + out["credit"][u])
        books.append(tape[at:at + size])
        at += size
        for m, byte in enumerate(books[u], 1):
            if byte & 7 < 3:
                issues.setdefault((u, int(a.near[u, byte & 7])), []).append((m, byte >> 3))
    assert at == len(tape)
    source, taken = [], {}
    for v, book in enumerate(books):
        source.append([])
        for byte in book:
            if byte & 7 < 3:
                source[v].append(None)
                continue
            u = int(a.priority[v, (byte & 7) - 3])
            k = taken[u, v] = taken.get((u, v), 0) + 1
            m, labels = issues[u, v][k - 1]
            assert labels == byte >> 3                  # both copies of the payment show the same source labels
            source[v].append((u, m))
    assert all(len(x) == taken.get(c, 0) for c, x in issues.items() if c[1] != a.sink)
    return source


def past(source, entry):
    """How many entries of each book precede the entry or are equal to it."""
    reach, todo = {}, [entry]
    while todo:
        u, m = todo.pop()
        todo += [x for x in source[u][reach.get(u, 0):m] if x]
        reach[u] = max(m, reach.get(u, 0))
    return reach


def relations(source, entries):
    """All pairs (i, j) such that entry i precedes entry j, decided for every ordered pair."""
    pasts = [past(source, x) for x in entries]
    return {(i, j) for i, (u, m) in enumerate(entries) for j, p in enumerate(pasts) if i != j and m <= p.get(u, 0)}


# ---------- the half services, which no register records ----------

def service(a, halves=None):
    """The payments of the rule in plain Python, as in signed_books, and the half service of each entry."""
    near, order = a.near.tolist(), a.priority.tolist()
    stock, hand = a.stock.tolist(), a.hand.tolist()
    source, half, s = [[] for _ in near], [[] for _ in near], 0
    while (s < halves) if halves is not None else any(x > 1 for x in stock[:-1]):
        inbox = {}
        for u in range(s % 2, a.sink, 2):
            for _ in range(min(3, max(0, stock[u] - 1))):
                v = near[u][hand[u]]
                hand[u] = (hand[u] + 1) % 3
                stock[u] -= 1
                source[u].append(None)
                half[u].append(s)
                if v != a.sink:
                    inbox[v, order[v].index(u)] = u, len(source[u])
        for (v, _), issue in sorted(inbox.items()):
            stock[v] += 1
            source[v].append(issue)
            half[v].append(s)
        s += 1
    return source[:-1], half[:-1]


def possible(level, source, half, entries):
    """The relations if every influence over one contact per half service counts, paid or withheld."""
    across = Screen(level).across.tolist()
    found = set()
    for i, (u, m) in enumerate(entries):
        steps, front = {u: 0}, [u]                      # least number of contacts from u
        while front:
            new = {2 * h + 1 - w % 2 for w in front for h in across[w // 2]} - steps.keys()
            steps.update((w, steps[front[0]] + 1) for w in new)
            front = list(new)
        for j, (v, n) in enumerate(entries):
            first = half[u][m - 1] + (source[u][m - 1] is not None)
            last = half[v][n - 1] - (source[v][n - 1] is None)
            if i != j and (m < n if u == v else steps[v] <= last - first + 1):
                found.add((i, j))
    return found


def one_book_per_home(source, half, entries):
    """Joins the two books of each home by half service. In each half service the issues come first."""
    new, books = {}, []
    for h in range(len(source) // 2):
        rows = sorted((half[u][m], source[u][m] is not None, u, m + 1) for u in (2 * h, 2 * h + 1) for m in range(len(source[u])))
        new.update(((u, m), (h, k)) for k, (_, _, u, m) in enumerate(rows, 1))
        books.append([source[u][m - 1] for _, _, u, m in rows])
    return [[x and new[x] for x in b] for b in books], [new[x] for x in entries]


# ---------- Level 0, every opening (Proposition 5) ----------

def level_0_places(a):
    """The entries of the proof, for each corner whose fifteen homes all work."""
    screen = Screen(0)
    homes, across = screen.homes.tolist(), [set(row) for row in screen.across.tolist()]
    for corner in range(12):
        around = {h for h in range(20) if corner in homes[h]}
        h = [min(around)]
        while len(h) < 5:
            h.append(min(across[h[-1]] & around - set(h)))
        o = [(across[x] - around).pop() for x in h]
        p = [(across[o[j]] & across[o[(j + 1) % 5]]).pop() for j in range(5)]
        assert len({*h, *o, *p}) == 15
        if not all(a.active[2 * x] for x in h + o + p):
            continue
        entry = {}
        for j in range(5):
            entry[frozenset(((j - 1) % 5, (j + 1) % 5))] = 2 * h[j] + 1, 3
            entry[frozenset((j, (j + 1) % 5))] = 2 * p[j], 3 + sum(bool(a.active[2 * x]) for x in across[p[j]])
        yield [(2 * x, 1) for x in h] + [entry[frozenset(e)] for e in EDGES]


def main():
    openings = [dict(seed=s, placement=q, stock=g, reverse_priority=r) for s, q, g in
                ((1486, 1, 4), (1477, 1, 4), (1, 2, 4), (2, 3, 4), (3, 4, 7)) for r in (False, True)]
    settled = 2 if "--settle-2" in sys.argv else 1
    total = 0
    for o in openings:
        a = prepare(0, **o)
        source = signed_books(a, run(a))
        places = list(level_0_places(a))
        assert len(places) == 3
        for entries in places:
            assert relations(source, entries) == PATTERN
            total += 1
    print("Level 0: %d openings, half of them with reversed priority: the entries of Proposition 5 have exactly the 20 relations"
          " at %d of %d corners" % (len(openings), total, 3 * len(openings)))

    for level, seed, reverse, halves, entries in LISTED:
        a = prepare(level, seed=seed, reverse_priority=reverse)
        source, half = service(a, halves)
        if level <= settled:                            # whole settlement with the reference
            books = signed_books(a, run(a))
            whole = service(a)[0]
            assert books == whole and all(b[:len(c)] == c for b, c in zip(books, source))
        else:
            books = source
        assert relations(books, entries) == PATTERN == possible(level, source, half, entries)
        merged = relations(*one_book_per_home(source, half, entries))
        assert merged > PATTERN
        pasts = {}
        for x in entries:
            for u, m in past(books, x).items():
                pasts[u] = max(m, pasts.get(u, 0))
        print("Level %d, hands %d, %s priority, %s: 20 relations, also with every possible influence. Past: %d entries in %d books."
              " One book per home: %d relations" % (level, seed, "reversed" if reverse else "ordinary",
                                                    "settled by the reference" if level <= settled else "first %d half services" % halves,
                                                    sum(pasts.values()), len(pasts), len(merged)))
        if level == 0:
            earlier = entries[:5] + [(14, 4)] + entries[6:]
            assert len(relations(books, earlier)) == 19
            b = prepare(0, seed=seed, reverse_priority=True)
            other = signed_books(b, run(b))
            print("Controls: B12 one entry earlier gives 19 relations, the same positions under reversed priority give %d"
                  % len(relations(other, entries)))
            assert relations(other, entries) != PATTERN
    print("all checks passed")


if __name__ == "__main__":
    main()
