"""Check unread-link coincidences and one coherent five-exchange exception."""

import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.field_tags import study


# Raw thirds enlarged by four to represent quarters on the very same links.
BASE = tuple(4 * x for x in study.Q)
N = (0, 1, 1, 1, 1, 1, 2)
C = (0, 1, 1, 1, 0, 0, 0)
QUARTER = (0, 4, 4, 4, -3, -9, -12)
HALF = (0, 4, 4, 4, -6, -6, -12)
RIM = (1, 25, 66, 28, 18, 1)


def columns():
    for a, b in product(range(7), repeat=2):
        for term in (*study.repair_terms(a, b), study.swap_term(a, b)):
            x, y = term.left, term.right
            for table in (BASE, QUARTER, HALF, N, C):
                assert table[x] + table[y] == table[a] + table[b]
            assert BASE[x] - BASE[a] == 4 * term.flux
            assert 2 * (QUARTER[x] - QUARTER[a]) == (
                4 * term.flux - 6 * (N[x] - N[a]) + 10 * (C[x] - C[a])
            )


def mask(words):
    w = np.asarray(words)
    return np.all(w[:, None, :] == w[None, :, :], axis=2)


def terminal(q):
    # Complete round trip of a held single, preserving its block.
    result = [
        mask(
            [(q[k] - q[i],) for i, k in product(range(1, 6), repeat=2) if C[i] == C[k]]
        )
    ]
    # A formed single has a birth record as well. Add the two shifts
    # only when the terminal comparison uses the formation seam.
    for a in (0, 6):
        both = [(q[i] - q[a], q[k] - q[i]) for i, k in product((4, 5), repeat=2)]
        result.extend((mask(both), mask([(sum(w),) for w in both])))
    return result


def openings(t, g):
    colours = study.colour_arms()[0]
    assert len(colours) == 48
    labels = study.identify(g, colours)
    assert labels["probe"] == 19 and set(g[19]) == {17}
    print("Identified", labels["groups"], "companion", labels["probe"])
    for order in permutations(study.BIRTH):
        active = {i: 6 for i, _ in order}
        columns = []
        for tips, sign in colours.items():
            start = [0] * 80
            for i, k in (*active.items(), *zip(study.TIPS, tips, strict=True)):
                start[i] = k
            assert {
                (i, j) for i, j in t.seams if {start[i], start[j]} == {0, 6}
            } == set(order)
            for terms in product(study.repair_terms(6, 0), repeat=2):
                x = start.copy()
                amplitude = sign
                for (i, j), term in zip(order, terms, strict=True):
                    x[i], x[j] = term.left, term.right
                    amplitude *= int(2 * term.amplitude)
                assert abs(amplitude) == 1 and 6 not in x
                records = []
                for q in (BASE, QUARTER, HALF):
                    # Initial charges coincide. A closed lift exists on the
                    # connected graph. Each edge increment updates both ends.
                    assert sum(q[k] for k in start) == 0
                    record = tuple(q[x[i]] - q[start[i]] for i, j in order)
                    assert record == tuple(q[start[j]] - q[x[j]] for i, j in order)
                    assert sum(q[k] for k in x) == 0
                    records.append(record)
                columns.append(records)
        assert len(columns) == 768
        base, quarter, half = map(mask, zip(*columns, strict=True))
        assert np.array_equal(base, quarter) and not np.array_equal(base, half)
        print(
            order,
            base.size,
            "ordered pairs of histories, half changes",
            np.count_nonzero(base != half),
        )


def plus(g, q, copied=False):
    # Idle versus five controlled full exchanges on a sharp opening.
    x = [0] * 80
    x[3] = 6
    x[0], x[2], x[4] = 1, 2, 3
    assert sum(q[k] for k in x) == 0
    assert {frozenset((a, b)) for a, b in g.edges if {x[a], x[b]} == {6, 0}} == {
        frozenset((3, 1))
    }
    amplitudes = Counter()
    for term in study.repair_terms(6, 0):
        x[3], x[1] = term.left, term.right
        y = x.copy()
        changes = []
        for a, b in zip(RIM[:-1], RIM[1:], strict=True):
            assert g.has_edge(a, b) and y[b] == 0
            op = study.swap_term(y[a], y[b])
            changes.append(q[op.left] - q[y[a]])
            y[a], y[b] = op.left, op.right
        assert y == x and changes == [-q[x[1]]] * 5
        opening = q[x[3]] - q[6]
        for arm, word in enumerate(((0,) * 5, tuple(changes))):
            # Equal control preparation and Hadamard readout together give 1/2.
            for port in (0, 1):
                key = (
                    port,
                    tuple(y),
                    term.collar,
                    opening,
                    word,
                    arm if copied else None,
                )
                amplitudes[key] += int(2 * term.amplitude) * (-1) ** (arm * port)
    assert sum(a * a for a in amplitudes.values()) == 16
    return F(sum(a * a for k, a in amplitudes.items() if k[0] == 0), 16)


def run(mounted):
    t, _, _, _, _, sha = study.loc.src.chart(1, mounted)
    assert sha == "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e"
    g = nx.Graph(t.seams)
    assert nx.is_connected(g) and len(g) == 80 and g.number_of_edges() == 105
    assert nx.girth(g) == 5
    columns()
    controls = [terminal(q) for q in (BASE, QUARTER, HALF)]
    for x, y, z in zip(*controls, strict=True):
        assert np.array_equal(x, y) and not np.array_equal(x, z)
    openings(t, g)
    rates = tuple(plus(g, q) for q in (BASE, QUARTER, HALF))
    assert rates == (F(3, 4), F(1, 2), F(1, 2))
    assert plus(g, BASE, True) == F(1, 2)
    print("Five-contact plus probabilities, whole, quarter, half:", *rates)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true")
    run(parser.parse_args().archive)
