"""Can the six prepared holders distinguish three different faces or exits?"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import pairwise
import json

import networkx as nx

from ..joint_field.first import source
from ..row_26 import six_radii


def test_survey_access():
    # Rebuild observer 0's chart from the registered full archive, not just
    # the five links selected for the release.
    path = six_radii.PATH
    receipt = json.loads(six_radii.OUT.read_bytes())["chart"]
    assert list(path) == receipt["holders"]
    assert receipt["archive_sha256"] == (
        "bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593"
    )
    wiring = source.archive(4)
    c = source.sphere_chart("level4-seed2026120113", "registered", *wiring)
    g = nx.Graph(c.seams)
    assert (len(g), len(c.seams), c.faces) == (5113, 6789, 1678)
    assert max(dict(g.degree()).values()) == 3
    faces = {
        i: {f for j in g[i] for f, _ in c.sides[c.index[tuple(sorted((i, j)))]]}
        for i in g
    }
    cuts = nx.Graph(nx.bridges(g))
    assert cuts.number_of_edges() == 263
    assert {tuple(sorted(e)) for e in cuts.edges()} == {
        e for k, e in enumerate(c.seams) if c.bridge(k)
    }
    assert Counter((cuts.degree(i), len(faces[i])) for i in cuts) == {
        (1, 1): 205,
        (1, 2): 201,
        (2, 1): 54,
        (3, 1): 4,
    }
    assert all(faces[i] == {105} for i in path)
    assert {(i, j) for i in path for j in g[i] if j not in path} == {(483, 482)}
    assert cuts.has_edge(483, 482)
    assert faces[482] == {105, 155}

    # Control. The first outside observers with three face indices can
    # distinguish these slots. Their hop distances are diagnostic only.
    d = dict(nx.single_source_shortest_path_length(g, 483))
    assert sorted((d[i], i) for i in g if len(faces[i]) == 3)[:3] == [
        (3, 403),
        (3, 489),
        (4, 402),
    ]
    assert faces[403] == {105, 154, 155}
    assert faces[489] == {105, 155, 159}
    a, b = (dict(nx.single_source_shortest_path_length(g, i)) for i in (403, 489))
    assert all(a[i] == b[i] == 3 + d[i] for i in path)
    assert a[401] < b[401] and b[494] < a[494]


def marker(k):
    return tuple(int(i == k) for i in range(6))


def signal(i, j):
    """Difference of the two outer arms. Common denominator in den."""
    ring = [0, 1, 3, 5, 4, 2, 0]
    z = {
        (marker(a), marker(b)): (-1, 0) for e in pairwise(ring) for a, b in (e, e[::-1])
    }
    den = 12 * 256

    def send(z, k, options, hit=False):
        w = defaultdict(lambda: [0, 0])
        for (x, y), value in z.items():
            if x[k] == y[k] and (not hit or x[k] == 1):
                for letter, weight in enumerate(options):
                    a = x[:k] + (letter,) + x[k + 1 :]
                    b = y[:k] + (letter,) + y[k + 1 :]
                    w[a, b][0] += weight * value[0]
                    w[a, b][1] += weight * value[1]
        return {p: a for p, a in w.items() if any(a)}

    def visit(z, clock):
        nonlocal den
        for k in range(1 - clock % 2, 5, 2):

            def exchange(a):
                return a[:k] + (a[k + 1], a[k]) + a[k + 2 :]

            w = defaultdict(lambda: [0, 0])
            for (x, y), value in z.items():
                a, b = exchange(x), exchange(y)
                u, v = value
                for key, re, im in (
                    ((x, y), u, v),
                    ((a, y), -v, u),
                    ((x, b), v, -u),
                    ((a, b), u, v),
                ):
                    w[key][0] += re
                    w[key][1] += im
            den *= 2
            z = {p: a for p, a in w.items() if any(a)}
        return z

    n = abs(i - j)
    first = 1 - (i if i < j else i - 1) % 2
    z = send(z, i, (-1, 2, -1))
    den *= 3
    for k in range(first, first + n):
        z = visit(z, k)
    z = visit(send(z, j, (0, 1, 0), hit=True), first + n)
    z = send(z, j, (-1, -1, 2))
    den *= 3
    for k in range(first + n + 1, first + 2 * n + 1):
        z = visit(z, k)
    hits = [a for (x, y), a in z.items() if x == y and x[i] == 2]
    assert sum(a[1] for a in hits) == 0
    return Fraction(sum(a[0] for a in hits), den)


def test_echo_contrast():
    # One entry for each ordered pair. Check reflection and the change in
    # launch direction without attributing an intensity to a return time.
    delta = {(i, j): signal(i, j) for i in range(6) for j in range(6) if i != j}
    for (i, j), x in delta.items():
        assert x == delta[5 - i, 5 - j]
        assert (x == 0) == (abs(i - j) == 1)
    assert delta[1, 3] == Fraction(1, 65536)
    assert delta[3, 1] == Fraction(7, 589824)
    assert delta[1, 4] == Fraction(53, 4718592)
    assert delta[0, 5] == Fraction(5, 4194304)
    assert delta[2, 0] == max(map(abs, delta.values())) == Fraction(7, 294912)
