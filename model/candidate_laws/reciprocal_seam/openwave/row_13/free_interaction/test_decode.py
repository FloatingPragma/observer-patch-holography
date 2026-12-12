"""Check the ordered inverse search by a separate grounded solve and direct enumeration."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

import networkx as nx
import numpy as np
import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_13.free_interaction import (
    measure as m,
)

HERE = Path(__file__).resolve().parent
SLOTS = ((0, 1, 3, 4), (3, 5, 6, 7), (6, 8, 0, 2))
GRID = 10**12
FINE = 200_000
WIDE = 2_000_000
CASES = tuple(product(("neutral", "positive"), ("start", "together", "apart")))


def rectangular(H, labels):
    # Polarize the energy of two dipoles via four two-terminal resistances.
    i, j, k, t = labels

    def resistance(a, b):
        return H[a, a] + H[b, b] - 2 * H[a, b]

    return (
        resistance(i, t) + resistance(j, k) - resistance(i, k) - resistance(j, t)
    ) / 2


def holder_graph():
    receipt = json.loads(
        (HERE.parent / "unconditional_breakup/receipt.json").read_bytes()
    )
    g = nx.Graph()
    g.add_nodes_from(range(80))
    g.add_edges_from(receipt["edges"])
    assert g.number_of_edges() == 105 and nx.is_connected(g)
    A = sp.zeros(80, 105)
    for k, (u, v) in enumerate(g.edges):
        A[u, k], A[v, k] = -1, 1
    # The main decoder grounds holder 0. Ground the opposite end of the list.
    A = A[:-1, :]
    H = sp.zeros(80)
    H[:79, :79] = (A * A.T).inv()
    return g, np.array([[F(x) for x in row] for row in H.tolist()], dtype=object)


def ordered_windows(H, targets):
    # Visit every ordered i,j,k,t with four different holders, in blocks
    # with fixed i. No sign, exchange or adjacency symmetry is assumed.
    scale = 100 * GRID
    h = np.array([[round(scale * x) for x in row] for row in H], dtype=np.int64)
    aims = np.array(sorted(targets), dtype=np.int64) * 100
    bins = {t: {} for t in targets}
    # The widest target intervals are disjoint. Choose by left edge and
    # recheck exactly. Rounding four coefficients costs at most two units.
    limit = 100 * WIDE + 2
    assert np.min(np.diff(aims)) > 2 * limit
    for i in range(80):
        diff = h[i] - h
        mixed = diff[:, :, None] - diff[:, None, :]
        idx = np.searchsorted(aims, mixed - limit)
        idx[idx == len(aims)] = 0
        for j, k, t in zip(*np.where(abs(mixed - aims[idx]) <= limit), strict=True):
            labels = (i, int(j), int(k), int(t))
            if len(set(labels)) < 4:
                continue
            target = int(aims[idx[j, k, t]] // 100)
            distance = abs(GRID * rectangular(H, labels) - target)
            if distance <= WIDE:
                bins[target][labels] = distance
    return bins


def joint(table):
    # Assign each four-site response to its four named slots, rejecting
    # disagreement or any reuse of a holder. No contiguity is assumed.
    possible = [{}]
    for slots, candidates in zip(reversed(SLOTS), reversed(table), strict=True):
        updated = []
        for labels in candidates:
            for known in possible:
                if any(
                    i in known and known[i] != v
                    for i, v in zip(slots, labels, strict=True)
                ):
                    continue
                row = known | dict(zip(slots, labels, strict=True))
                if len(set(row.values())) == len(row):
                    updated.append(row)
        possible = updated
    return {tuple(row[k] for k in range(9)) for row in possible}


@pytest.fixture(scope="module")
def inventory():
    g, H = holder_graph()
    previous = json.loads((HERE.parent / "common_motion/result.json").read_bytes())
    cases = {}
    for family, case in CASES:
        record = previous[family]
        s = tuple((record["start"] if case == "start" else record[case]["end"])[:9])
        values = [
            round(GRID * rectangular(H, [s[i] for i in which])) for which in SLOTS
        ]
        cases[family, case] = (s, values)
    table = ordered_windows(H, {v for _, values in cases.values() for v in values})
    mtr = m.b.d.source.Meter(g)
    return g, H, cases, table, mtr, m.unsigned_index(mtr)


@pytest.mark.parametrize("family,case", CASES)
def test_injective(inventory, family, case):
    g, H, cases, table, meter, index = inventory
    s, targets = cases[family, case]
    assert tuple(map(tuple, m.TRIANGLE)) == SLOTS and m.GRID == GRID
    for slots, t in zip(SLOTS, targets, strict=True):
        v = rectangular(H, [s[i] for i in slots])
        assert F(m.mixed(meter.exact, s, slots), meter.den) == v
        assert abs(GRID * v - t) <= F(1, 2)
    for width in (FINE, WIDE):
        windows = [{row for row, d in table[t].items() if d <= width} for t in targets]
        expected = joint(windows)
        counts, actual = m.decode(index, meter, targets, width)
        assert counts == list(map(len, windows))
        assert len(actual) == len(expected) and set(actual) == expected
        if width == FINE:
            assert expected == {s}
        else:
            assert len(expected) == (9, 10, 4, 18, 3, 11)[CASES.index((family, case))]
            connected = {v for v in expected if nx.is_connected(g.subgraph(v))}
            assert connected == ({s} if case != "apart" else set())
            # A separate internal-connectivity premise absorbs all coarse
            # ties, and must not be smuggled into the unconstrained decoder.
            valid = {
                v
                for v in expected
                if all(nx.is_connected(g.subgraph(v[i : i + 3])) for i in (0, 3, 6))
            }
            assert valid == {s}


@pytest.mark.parametrize("family,case", CASES)
def test_polarization(inventory, family, case):
    # Rebuild response from differences of four physical word energies.
    _, H, cases, _, _, _ = inventory
    sites, _ = cases[family, case]
    prev = json.loads((HERE.parent / "common_motion/result.json").read_bytes())[family]
    detector = (prev["start"] if case == "start" else prev[case]["end"])[9]
    for a, b, c, d in SLOTS:
        spectator = next(i for i in (0, 3, 6) if i // 3 not in (a // 3, c // 3))
        for lower in (
            ([a // 3, c // 3], [spectator // 3, a // 3], [spectator // 3, c // 3])
            if family == "neutral"
            else ([a // 3], [c // 3], [spectator // 3])
        ):

            def step(i, j):
                charge = {v: 1 for v in sites}
                for k in (i, j, spectator):
                    charge[sites[k]] = -3 if k // 3 in lower else 0
                charge[detector] = -3 if family == "positive" else 0
                assert sum(charge.values()) == 0 and len(charge) == 10
                return (
                    sum(
                        x * y * H[k, t]
                        for k, x in charge.items()
                        for t, y in charge.items()
                    )
                    / 108
                )

            scale = (4 if a // 3 in lower else 1) * (4 if c // 3 in lower else 1)
            measured = step(a, c) - step(b, c) - step(a, d) + step(b, d)
            assert (
                measured
                == scale * rectangular(H, [sites[k] for k in (a, b, c, d)]) / 54
            )


def test_first_conflicting_placement(inventory):
    # An ideal-centred search radius is distinct from the tolerable error
    # of a reading. Compare two exact signatures before rounding either.
    _, H, cases, table, _, _ = inventory
    floors = []
    for s, targets in cases.values():
        alternatives = joint([table[x] for x in targets]) - {s}

        def cost(v):
            return max(
                abs(
                    rectangular(H, [v[i] for i in slots])
                    - rectangular(H, [s[i] for i in slots])
                )
                for slots in SLOTS
            )

        gap = min(map(cost, alternatives)) * GRID
        # Any placement outside the wide search is farther than this one
        # in at least one coordinate by the exact half-unit rounding bound.
        assert 300000 + 1 < gap < WIDE - F(1, 2)
        floors.append(gap // 1)
    assert floors == [1558267, 747179, 345765, 675660, 647865, 1268027]
