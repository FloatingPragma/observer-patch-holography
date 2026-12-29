"""Finite checks for the passive ambiguity and transfer of the prepared chart."""

from collections import Counter
from functools import cache
from math import factorial
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "pair_read.py"))
geom, q = reader["geom"], reader["q"]
near, after, grid = geom["near"], geom["after"], geom["grid"]
LABELS = "WABCIJKTDF"


def doors(core):
    """Ready directions just before C pays the exterior. Rotate W separately."""
    w, a, b, c, i, j, k, t, d, f = core
    ready = (a, k, after(b, i), after(c, w), after(i, j), after(j, k),
             after(k, a), after(t, d), after(d, f), after(f, c))
    names = dict(zip(core, LABELS, strict=True))
    table = {}
    for u, v in zip(core, ready, strict=True):
        cycle = (v, after(u, v), after(u, after(u, v)))
        table[names[u]] = "".join(names.get(x, "*") for x in cycle)
    assert table["W"] == "ABC"
    assert sum(row.count("*") for row in table.values()) == 8
    return table


def returns(rows):
    """Pair every possible first-use return order, including nonphysical orders."""
    exterior = frozenset(u for u, row in rows.items() if "*" in row)
    initial = (0,) * len(LABELS)
    other = (2,) + initial[1:]

    def to_exit(start, phases, end):
        next_turn = list(phases)
        at, visible = start, []
        for _ in range(31):
            if (at, tuple(next_turn)) == ("C", end):
                return end, visible
            j = LABELS.index(at)
            v = rows[at][next_turn[j]]
            next_turn[j] = (next_turn[j] + 1) % 3
            if (at, v) not in (("W", "C"), ("C", "W")):
                visible.append((at, v))
            if v == "*":
                assert end is None
                return tuple(next_turn), visible
            at = v
        raise AssertionError("Internal path failed to exit")

    @cache
    def compare(start, left, right, unused, exits):
        left, a = to_exit(start, left, None if unused else initial)
        right, b = to_exit(start, right, None if unused else other)
        assert a == b
        if not unused:
            assert not exits
            return 1
        exit_site, marker = a[-1]
        assert marker == "*" and exit_site in exits
        return sum(compare(u, left, right, unused - {u}, exits - {exit_site})
                   for u in unused)

    count = compare("C", initial, other, exterior, exterior)
    assert count == factorial(8)
    return count


def polarities():
    """Relax reachability. Compare every ready door at exactly one free task."""
    offsets = reader["shifts"]
    counts = Counter()
    assert len(offsets) == 85
    for u, b in offsets.items():
        recipients = [q.get(v, 0) for v in near(u)]
        for n in (0, 1):
            for cold in range(3):
                shown, moved = set(), set()
                for ready, paid in enumerate(recipients):
                    before = ((2 - n) * q.get(u, 0) + b[ready] - b[cold]) % 3
                    after_issue = ((1 - n) * q.get(u, 0) + b[(ready + 1) % 3] - b[cold]) % 3
                    # Independently sum the actual sequence of payees. Full
                    # cycles sum to zero. This also covers arbitrary initial
                    # holdings at each of the zero-weight relays.
                    debits = sum(recipients[(cold + i) % 3] for i in range((ready - cold) % 3))
                    if u not in q:
                        assert before == -debits % 3
                    assert (before - after_issue) % 3 == paid
                    if before:
                        shown.add(before)
                        if not after_issue:
                            moved.add(before)
                assert len(moved) <= 1
                counts[tuple(sorted(recipients)), len(shown), len(moved)] += 1
    assert counts == {((0, 0, 0), 2, 0): 36 * 6, ((0, 1, 2), 1, 1): 42 * 6,
                      ((1, 1, 1), 2, 1): 3 * 6, ((2, 2, 2), 2, 1): 4 * 6}
    return counts


def chart():
    # A shorter route between two neighbours of W would need a triangle
    # or a square. Check even the contacts that lead to collectors.
    assert len(q) == 36 and all(u % 2 == 0 for u in q)
    for w in q:
        second = [x for v in near(w) for x in near(v) if x != w]
        assert len(set(second)) == len(second) == 6 and all(x % 2 == 0 for x in second)
    guides = list(geom["guides"](q))
    table = doors(guides[0][0])
    assert len({core[0] for core, arc in guides}) == len(guides) == 27
    assert all(doors(core) == table for core, arc in guides)
    sites = set(q)
    for core, arc in guides:
        sites.update(core + arc)
        layout = geom["mirrors"](core)
        if layout:
            sites.update(layout[0])
            sites.update(layout[1])
    for _ in range(2):
        sites.update(v for u in tuple(sites) for v in near(u))
    assert len(sites) == 311
    # Empty root adjacency rejects a crossing. Same oriented suffix, same
    # numerical home and lane at every level under consideration.
    for u in sites:
        prefix, suffix = divmod(u // 2, 4**10)
        assert prefix == 15
        for k in range(3):
            home, back = grid["peer"]({}, 10, suffix, k)
            v = 2 * (prefix * 4**10 + home) + 1 - u % 2
            assert grid["door"](202, u, k) == (v, back)
    homes = {u // 2 for u in sites} | {v // 2 for u in sites for v in near(u)}
    for level in range(10, 203):
        assert homes.isdisjoint(grid["protected"](level))
    for mode in ("pair", "probe", "relay", "mirror"):
        data = reader["check"]["book"](HERE / f"{mode}.json.gz")
        assert all(set(map(int, roster)) <= sites for roster in data["rosters"])
    return table


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(polarities())
    print(returns(chart()), "return orders")
