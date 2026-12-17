"""Compile the two-marker sender and receiver to v5 tree visits and local answers."""

from functools import cache
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ..coincidence import reference
from ...returns import survey
from ...scatter import path as source

HERE = Path(__file__).parent
HOMES = (*source.HOMES, 783, 770, 779, 733, 548, 756, 734, 556, 551, 725)
BASE = tuple((HOMES.index(i), HOMES.index(j)) for i, j in source.EDGES)
EDGES = (*BASE, *zip((0, 0, 1, 2, 4, 5, 6, 7, 7, 11), range(8, 18), strict=True))
TREE = nx.Graph(EDGES)
START = (5, 2) + (1,)*16
FORMS = {
    "blank": ("first", "flat"),
    "sum": ("plus", "wave"),
    "difference": ("minus", "wave"),
    "first": ("first", "wave"),
    "split": ("split", "wave"),
    "pilot": ("first", "fringe"),
    "other": ("second", "fringe"),
    "reverse": ("first", "opposite"),
}
RESIDUES = (1, -1, -1, 1, 1, -1, 1j, -1j)


@cache
def registration():
    raw = (survey.HERE / "sites.json").read_bytes()
    assert sha256(raw).hexdigest() == survey.PIN
    doc = json.loads(raw)
    assert doc["manifest"] == reference.SHA
    rows = {r[0]: r for r in doc["rows"]}
    ids = [survey.SHORT + h - doc["base"] for h in HOMES]
    ranks = []
    for i, j in EDGES:
        a, b = ids[i], ids[j]
        rank = survey.lens.links(rows[a])[b]
        assert rank and rank == survey.lens.links(rows[b])[a]
        ranks.append(rank)
    known = source.p.registration()["rank_field"]
    assert ranks[:7] == [known.get(f"{a}-{b}", known.get(f"{b}-{a}"))[0]
                         for a, b in source.EDGES]
    assert len(set(ranks[:7])) == 7
    assert nx.is_tree(TREE) and max(dict(TREE.degree()).values()) <= 3
    assert all(nx.shortest_path(TREE, 0, j)[-2] == i for i, j in EDGES)
    return dict(manifest=doc["manifest"], extract=survey.PIN, ranks=ranks,
                homes=[h+survey.SHORT for h in HOMES])


def visit(i, j, power=1):
    """Conjugate a contact by whole swaps. The router restores all intermediate stocks."""
    path = nx.shortest_path(TREE, i, j)
    edges = [EDGES.index(tuple(sorted(pair))) for pair in zip(path, path[1:])]
    swaps = [(k, 2) for k in edges[:-1]]
    return swaps + [(edges[-1], power)] + swaps[::-1]


def filter_sites(*sites):
    # A zero power requests the sharp answer 1 at this seat.
    return [(i, 0) for i in sites]


def first_split(kind):
    if kind == "first":
        return []
    if kind == "second":
        return visit(0, 1, 2)
    if kind == "split":
        return visit(0, 1)
    if kind not in ("plus", "minus"):
        raise ValueError("Check input split")
    last = int(kind == "plus")
    return (visit(0, 2) + visit(0, 1) + visit(last, 3) + visit(last, 2)
            + filter_sites(2, 3))


def spread():
    """Spread whichever marker is at B evenly while the first seat stays occupied."""
    out = []
    for width in (1, 2, 4, 8):
        for i in range(1, width+1):
            j = i+width
            out += visit(i, j)
            out += visit(i, 17, 3) + filter_sites(17)
            out += visit(j, 17) + filter_sites(17)
    return out + filter_sites(16)


def wave(shape):
    """Rotate the first position on sixteen seats, then keep the eight receiver seats."""
    steps = []
    for width in (1, 2, 4, 8):
        for i in range(width):
            steps += visit(i, i+width)
    # After the four splits the coefficients in quarters are -i^popcount.
    # Combine two opposite or adjacent phases before selecting the outputs.
    if shape == "flat":
        steps += visit(7, 1) + visit(11, 2)
        keep = [3, 5, 6, 9, 10, 12, 7, 11]
    elif shape == "wave":
        steps += visit(7, 1)
        keep = [3, 0, 15, 5, 6, 1, 11, 2]
    elif shape in ("fringe", "opposite"):
        steps += visit(3, 7) + visit(5, 11) + visit(6, 13)
        keep = [7, 3, 5, 11, 13, 6, 14, 9]
        if shape == "opposite":
            keep = [keep[i ^ 1] for i in range(8)]
    else:
        raise ValueError("Check wave")
    order = list(range(16))
    for i, leaf in enumerate(keep):
        j = order.index(leaf)
        if i != j:
            steps += visit(i, j, 2)
            order[i], order[j] = order[j], order[i]
    return steps + filter_sites(*range(8, 16))


@cache
def launch(name):
    split, shape = FORMS[name]
    return tuple(first_split(split) + spread() + wave(shape))


def adjoint(steps):
    return tuple((i, (4-n) % 4) for i, n in reversed(steps))


def prediction(name):
    """Predicted accepted column on the 56 ordered locations. Never a source input."""
    a, b = {"first": (1, 0), "second": (0, 1), "split": ((1-1j)/2, (1+1j)/2),
            "plus": (-0.25, -0.25), "minus": (0.25j, -0.25j)}[FORMS[name][0]]
    r = np.array(RESIDUES)
    g = {"flat": np.ones(8)/4, "wave": r/4, "fringe": (1+1j)*(1+r)/8,
         "opposite": (1+1j)*(1-r)/8}[FORMS[name][1]]
    return np.array([(a*g[i]+b*g[j])/16 for i, j in LOCATIONS])


LOCATIONS = tuple((i, j) for i in range(8) for j in range(8) if i != j)


def run_small(commands, initial=None, *, size=18):
    """Independent equal-price calculation in ordered-position coordinates."""
    v = np.zeros((size, size), dtype=complex)
    if initial is None:
        v[0, 1] = 1
    else:
        v[:len(initial), :len(initial)] = initial
    accepted = []
    for k, n in commands:
        if n == 0:
            v[k, :] = v[:, k] = 0
            accepted.append(float(np.vdot(v, v).real))
        else:
            i, j = EDGES[k]
            other = v.copy()
            other[[i, j]] = other[[j, i]]
            other[:, [i, j]] = other[:, [j, i]]
            v = (v+other+(-1j)**n*(v-other))/2
    return v, accepted


def column(v):
    return v[tuple(zip(*LOCATIONS, strict=True))]


def embed(x):
    v = np.zeros((8, 8), complex)
    v[tuple(zip(*LOCATIONS, strict=True))] = x
    return v
