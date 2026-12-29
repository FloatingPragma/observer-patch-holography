"""Exact simultaneous equal-coefficient observability on bounded Level 202."""

from collections import Counter
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAW = runpy.run_path(str(HERE.parent / "face_returns/bounded_charge/profile.py"))
TRIALS = ((1937, 1798), (3216, 3039), (2997, 2824))
RIGID = {6264: -1, 6288: 1, 6437: 1}
TRIT = {6264: -1, 6288: -1, 6437: 1, 6441: 1}
NEUTRAL = (1008, 1111)


def components(q, rows, sign):
    remaining = {u for u, s in q.items() if s == sign}
    result = []
    while remaining:
        start = min(remaining)
        todo = [start]
        group = {start}
        while todo:
            fresh = (remaining & set(rows[todo.pop()])) - group
            todo.extend(fresh)
            group.update(fresh)
        remaining -= group
        result.append(sorted(group))
    return result


def longest(group, rows):
    best = []

    def extend(path):
        nonlocal best
        if len(path) > len(best):
            best = path
        for u in rows[path[-1]]:
            if u in group and u not in path:
                extend(path + [u])

    for u in group:
        extend([u])
    return best


def sparse_add(table, row):
    """Extend a normalized row echelon system. Integer 100000 is the constant."""
    while row:
        j = min(row)
        a = row[j]
        if j == 100000:
            return False
        if j not in table:
            table[j] = {u: (a * v) % 3 for u, v in row.items()}
            return True
        for u, v in table[j].items():
            value = (row.get(u, 0) - a * v) % 3
            if value:
                row[u] = value
            else:
                row.pop(u, None)
    return True


def difference(a, b):
    return {k: n for k in a.keys() | b.keys() if (n := (a.get(k, 0) - b.get(k, 0)) % 3)}


def equal_forms(forms, groups):
    system = {}
    for g in groups:
        for u in g[1:]:
            assert sparse_add(system, difference(forms[u], forms[g[0]]))
    return system


def reduced(row, basis):
    out = row.copy()
    for p in sorted(basis):
        if p in out:
            a = out[p]
            for j, b in basis[p].items():
                val = (out.get(j, 0) - a * b) % 3
                if val:
                    out[j] = val
                else:
                    out.pop(j, None)
    return tuple(sorted(out.items()))


def can_label(paths, forms):
    system = {}
    for n, path in enumerate(paths):
        for u in path:
            rule = forms[u].copy()
            if n:
                rule[100000] = (-n) % 3
            if not sparse_add(system, rule):
                return False
    return True


def study():
    names, rows, q, forms = LAW["study"]()
    free = set().union(*(row.keys() for row in forms.values()))
    assert len(free) == 62 and free.issuperset(RIGID.keys() | TRIT.keys())

    def meter(settings):
        aux = {
            u: (sum(v * settings.get(j, 0) for j, v in vals.items()) + 1) % 3 - 1
            for u, vals in forms.items()
        }
        assert all(sum(aux.get(v, 0) for v in row) % 3 == 0 for row in rows.values())
        return aux

    rigid, trit = meter(RIGID), meter(TRIT)
    groups = {v: components(q, rows, v) for v in (-1, 0, 1)}
    all_pos = [g for g in groups[1] if len(g) > 1]
    regions = [g for g in all_pos if len(g) > 2]
    assert Counter(map(len, groups[1])) == {1: 565, 2: 60, 4: 2, 6: 4, 8: 1}
    known = equal_forms(forms, regions)
    assert len(known) == 5
    restricted = equal_forms(forms, all_pos)
    both = equal_forms(forms, all_pos + [g for g in groups[-1] if len(g) > 1])
    assert len(restricted) == len(both) == 6
    for basis in (known, restricted, both):
        reads = [reduced(forms[g[0]], basis) for g in regions]
        a, b = reads[:2]
        assert a != b and reads == [a, b, b, a, b, a, b]
    classes = Counter(reduced(forms[g[0]], restricted) for g in all_pos)
    assert sorted(classes.values()) == [32, 35] and len(classes) == 2
    assert [rigid[g[0]] for g in regions] == [0, 1, 1, 0, 1, 0, 1]
    for g in groups[1] + groups[-1]:
        assert len({rigid[u] for u in g}) == 1
    universal = equal_forms(
        forms, [g for gs in groups.values() for g in gs if len(g) > 1]
    )
    assert len(universal) == 61
    paths = [
        (a, u, b)
        for u in sorted(rows)
        if q[u] == 1
        for a, b in combinations(rows[u], 2)
        if q.get(a) == q.get(b) == 1
    ]
    assert len(paths) == 39 and len({frozenset(p) for p in paths}) == 39
    checked = 0
    for triple in combinations(paths, 3):
        assert not can_label(triple, forms)
        checked += 1
    assert checked == 9139 and can_label(TRIALS, forms)
    for (u, v), val in zip(TRIALS, (0, 1, -1), strict=True):
        assert q[u] == q[v] == 1 and trit[u] == trit[v] == val and v in rows[u]
        assert len(set(rows[v])) == 3 and all(q[z] == 1 for z in rows[v])
    u, v = NEUTRAL
    assert v in rows[u] and q[u] == q[v] == 0 and (rigid[u], rigid[v]) == (-1, 0)
    return names, rows, q, rigid, trit, [longest(g, rows) for g in regions]
