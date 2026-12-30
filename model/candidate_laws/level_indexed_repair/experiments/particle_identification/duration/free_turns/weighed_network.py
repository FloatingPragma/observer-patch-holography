"""Calibrated single receipts on the network covered by the final B excursion."""

from collections import defaultdict
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
from runpy import run_path

A = run_path(str(Path(__file__).with_name("payer_time.py")))
R, add = A["C"]["R"], A["add"]


def potentials(cal, unit, contacts, free):
    """Solve for differences of offsets, then prove all independent closures."""
    graph = defaultdict(list)
    for p, u in sorted(contacts):
        for x, v in sorted(contacts):
            if x != u:
                continue
            term = (p, u, (p,), v, 1, 0)
            if term == free:
                continue
            assert term in cal.keys
            graph[p, u].append(((u, v), term, 1))
            graph[u, v].append(((p, u), term, -1))
    root = R["K"], R["N"]
    paths = {root: {}}
    order = [root]
    checked = 0
    assert len(contacts) == 326 and free[:2] in contacts
    assert all((u, p) in contacts for p, u in contacts)
    assert sum(map(len, graph.values())) == 2*925
    for a in order:
        for b, term, sign in graph[a]:
            row = add(paths[a].copy(), {term: sign})
            if b not in paths:
                order.append(b)
                paths[b] = row
            elif sign == 1 and add(row, paths[b], -1):
                n = sum(row.values())
                assert n % 2 == 0
                assert cal.implies(add(row, unit, -n//2))
                checked += 1
    assert paths.keys() == contacts and checked == 600


def intervals(path, last, contacts):
    """For each directed contact compare all consecutive receipt intervals."""
    seen = defaultdict(list)
    for i, link in enumerate(pairwise(path[:last+1]), 1):
        seen[link].append(i)
    assert seen.keys() == contacts
    times = {}
    for link, marks in seen.items():
        gaps = [j-i for i, j in pairwise(marks)]
        assert all(g % 2 == 0 for g in gaps)
        if gaps:
            times[link] = [g//2 for g in gaps]
    assert len(times) == 250 and len({u for p, u in times}) == 96
    assert sum(map(len, times.values())) == 756
    repeated = {link: row for link, row in times.items() if len(row) >= 2}
    assert len(repeated) == 190 and len({u for p, u in repeated}) == 74
    assert min(Fraction(b, a) for row in repeated.values() for a, b in pairwise(row)) == Fraction(161, 124)
    assert repeated[32676874, 32676891] == [124, 161]
    assert times[32674335, 32674328] == [3, 9, 22, 38, 59, 85, 114, 150]


def close_edge(cal, unit, chart, books, free, witness):
    """Both replies bridge the same two marked payments to and from p."""
    p, x, u = 33358340, 32670723, 33358343
    assert chart[p][0] == [x, u, -1] and free == (p, u, (p,), p, 1, 0)
    assert books[str(p)] == "0304000103040200"
    panel = list(A["passages"](chart, books, {p, x, u}, launch=True))
    witness(chart, books, panel)
    first, a = A["trace"](panel, (u, p, 1), [p, u, p, x])
    second, b = A["trace"](panel, (u, p, 1), [p, x, p, x])
    assert first == second == (p, x, 2)
    diff = add(a, b, -1)
    assert diff[free] == 1
    # Subtract the measured zero circuit to cancel the sole missing variable.
    goal = add(A["through"]([p, u, p, u]), unit, -1)
    assert cal.implies(add(goal, diff, -1))


def network(cal, unit, chart, path, marks, free, witness):
    contacts = set(pairwise(path[marks[-2]:marks[-1]+1]))
    potentials(cal, unit, contacts, free)
    intervals(path, marks[-1], contacts)
    extra = R["load"]("weighed_network.json.gz",
                      "71df163ca8e17ed84244000d9ae17abe1171c9ae8af8b3e62a0bedcf44b0cecc")
    for u, pair in extra["chart"].items():
        assert chart.setdefault(int(u), pair) == pair
    appearances = []
    for seed in range(215, 223):
        books = extra["pulses"][str(seed)]
        panel = list(A["passages"](chart, books, set(chart)))
        witness(chart, books, panel)
        appearances.append(sum(k == free for a, b, k, _ in panel))
        assert all(free not in row for row in A["T"]["circuits"](panel))
        if seed == 215:
            x, y = 33363992, 33363999
            assert (x, y) in contacts
            _, credits, _ = R["local_clocks"](chart, books)
            assert credits[x, y][3:5] == [9, 10]
            end, row = A["trace"](panel, (x, y, 4), [y, x, y])
            assert end == (x, y, 5) and cal.implies(add(row, unit, -1))
    assert appearances == [0, 0, 0, 1, 1, 2, 1, 1]
    close_edge(cal, unit, chart, extra["pulses"]["pair"], free, witness)
