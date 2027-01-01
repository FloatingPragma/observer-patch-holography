"""Choose each opening from earlier bilateral contact calibrations, before setting the bit."""

import gzip
import json
from itertools import combinations, product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
SURVEY = HERE.parents[1] / "openwave/confinement/junction"
READER = runpy.run_path(str(SURVEY / "read.py"))
DATA = json.loads(gzip.decompress((SURVEY / "books.json.gz").read_bytes()))
CHART = READER["survey"](DATA["ordinary"])
assert CHART == READER["survey"](DATA["reversed"])
SITES = range(len(CHART))
DIST = [READER["distances_from"](u, CHART) for u in SITES]
CASES = {}
for flip in (0, 1):
    triples = {"A": (3, 7, 19), "B": (0, 2, 24)}
    for i, (a, b, c) in enumerate(product((9, 25), (11, 13), (19, 23))):
        triples[f"{i:03b}"] = b, a, c
    for tag, triple in triples.items():
        CASES[f"{tag}/{flip}"] = tuple(u ^ flip for u in triple)
PAIRS = sorted({(u, v) for t in CASES.values() for u, v in combinations(t, 2)})


def paths(u, v):
    if u == v:
        yield (u,)
    else:
        for w in CHART[u]:
            if w is not None and DIST[w][v] == DIST[u][v] - 1:
                for suffix in paths(w, v):
                    yield (u,) + suffix


def arms(triple):
    """Use an adjacent fork when equally short. The arms must meet only there."""
    s, b, c = triple
    j = min(SITES, key=lambda x: (sum(DIST[x][y] for y in triple), DIST[x][s], x))
    stem, left, right = (next(paths(u, v)) for u, v in ((s, j), (j, b), (j, c)))
    assert len(set(stem + left + right)) == len(stem + left + right) - 2
    return stem, left, right


def point(routes):
    """Choose ready doors. Two exits must be consecutive in the installed cycle."""
    exits = {}
    for route in routes:
        for u, v in zip(route, route[1:]):
            exits.setdefault(u, []).append(CHART[u].index(v))
    hands = {}
    for u, doors in exits.items():
        if len(doors) == 1:
            hands[u] = doors[0]
        else:
            a, b = doors
            assert a != b
            hands[u] = a if (a + 1) % 3 == b else b
    return hands


def proposals(triple):
    """Each entry specifies hand settings, then one or two free releases."""
    s, b, c = triple
    stem, left, right = arms(triple)
    j = stem[-1]
    tree = point((stem, left, right))
    yield "late", tree, ((s,), (j,))
    yield "early", tree, ((j,), (s,))
    yield "together", tree, ((s, j),)
    # Two paths from the writer always give a free eight-payment comparison.
    routes = next(
        (x, y) for x, y in product(paths(s, b), paths(s, c)) if set(x) & set(y) == {s}
    )
    yield "direct", point(routes), ((s, s),)
    # An arm can send the second unit inward before paying its own listener.
    if len(stem) == 3:
        for _, u, v in (left, right):
            hand = CHART[u].index(j)
            if CHART[u][(hand + 1) % 3] == v:
                yield f"return-{u}", {**tree, u: hand}, ((s, u),)
    # At 3 an extra step from 27 delays this inward transfer without intervention.
    if triple == (3, 7, 19):
        yield (
            "return-27",
            {**tree, 27: CHART[27].index(16), 16: CHART[16].index(5)},
            ((3, 27),),
        )
