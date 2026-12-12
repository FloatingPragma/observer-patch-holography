"""Weigh and freely release neutral single and paired vacancies beside a strict birth."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm
import sympy as sp

from ....electric import repair_terms, swap_term
from ...receipts import matches
from ..free_pair_binding.experiment import native
from .readout import read_pairs, sphere_chart, archive

HERE = Path(__file__).resolve().parent
RING = [34, 68, 71, 69, 30, 31, 29, 70, 32, 35]
HAND = [2, 5]
SOURCE = [25, 66]
N = len(RING)


def preparation(meta, chart):
    """One admissible fresh preparation with the archived contacts.

    The three original strict births are retained. Only the 25–66 word
    differs between the arms. The two other words are unshifted. The
    independently reset hand is on 2–5.
    """
    g = nx.Graph(chart.seams)
    pairs = meta["pairs"]
    assert all(g.has_edge(a, b) for a, b in zip(RING, RING[1:] + RING[:1]))
    assert g.has_edge(*HAND) and set(HAND).isdisjoint(RING)
    assert (
        min(
            nx.shortest_path_length(g, x, y)
            for x in RING + HAND
            for pair in pairs
            for y in pair
        )
        >= 2
    )
    # Any order of service gives the same three strict writes. Until
    # either endpoint is serviced, every other incident comparison is
    # quiet for every permissible branch of those writes.
    stock = {i: {4} for i in chart.owners}
    for i in RING:
        stock[i] = {0, 4}
    stock[HAND[0]] = {0}
    for a, b in pairs:
        stock[a], stock[b] = {6, 4, 5}, {0, 4, 5}
    for a, b in chart.seams:
        if (a, b) in pairs:
            continue
        for x in stock[a]:
            for y in stock[b]:
                (term,) = repair_terms(x, y, 0)
                assert (term.left, term.right, term.flux) == (x, y, 0)
    # The source at 66 records first arrivals (c6) by propagating an
    # origin label, with no graph addresses in the observer's counter.
    reached = {66: 0}
    for tick in range(1, meta["common_productive_records"] + 1):
        reached.update(
            {
                neighbor: tick
                for x in reached
                for neighbor in g[x]
                if neighbor not in reached
            }
        )
    assert reached == nx.single_source_shortest_path_length(g, 66)
    steps = [reached[i] for i in RING]
    assert steps == [7, 6, 5, 4, 3, 2, 3, 4, 5, 6]
    return steps


def differential(meta, C, areas, d, chart):
    """The switched branch's signal at each guide seam after three field steps."""
    j = meta["pairs"].index(tuple(SOURCE))
    m = sp.Matrix(C)
    e = sp.Matrix(d[:, j].astype(int))
    p = sp.zeros(m.cols, 1)
    inverse = sp.diag(*[sp.Rational(6, round(6 * a)) for a in areas])
    trace = []
    for n in range(4):
        # The field's conserved quadratic energy for the *difference*
        # kick. Equal to the mean excess for the zero-mean blank vacuum.
        energy = (e.dot(e) + p.dot(inverse * p) - e.dot(m * inverse * p) / 3) / 2
        assert energy == sp.Rational(9, 2)
        trace.append(
            [
                e[chart.seams.index(tuple(sorted((a, b))))] * (1 if a < b else -1)
                for a, b in zip(RING, RING[1:] + RING[:1])
            ]
        )
        p -= m.T * e / 3
        e += m * inverse * p / 3
    assert all(v == 0 for row in trace[:2] for v in row)
    assert any(trace[2]) and all(trace[3])
    return [[Q(value) for value in row] for row in trace]


def free_band(index, h2, count):
    """Extract zero- and pi-momentum energies from the native generator."""
    h = sp.Matrix(h2.tolist()) / 2
    num = len(index)
    alternating = sp.zeros(num, 1)
    for i in range(N):
        v = (i,) if count == 1 else tuple(sorted((i, (i + 1) % N)))
        alternating[index[v]] = (-1) ** i
    edge = 18 if count == 1 else 17
    assert h * alternating == edge * alternating
    if count == 1:
        assert h * sp.ones(N, 1) == 16 * sp.ones(N, 1)
        return dict(edge=18, bottom="16", kinetic_half_bandwidth="1")
    # Translation-invariant pairs have five possible shorter separations.
    lift = sp.zeros(num, N // 2)
    for (a, b), j in index.items():
        lift[j, min(b - a, N + a - b) - 1] = 1
    reduced = (lift.T * lift).inv() * lift.T * h * lift
    assert h * lift == lift * reduced
    characteristic = reduced.charpoly().as_poly()
    low, high = sp.Rational(16941176468, 10**9), sp.Rational(16941176469, 10**9)
    assert characteristic.count_roots(low, high) == 1
    assert characteristic.count_roots(-sp.oo, low) == 0
    # Simpler global lower bound: pair-adjacent words have at most two
    # outward hops, separated words at most four, each of size 1/2.
    for i in range(num):
        assert h[i, i] - sum(abs(h[i, j]) for j in range(num) if i != j) >= 16
    return dict(
        edge=edge,
        bottom_interval=[str(low), str(high)],
        kinetic_half_bandwidth_interval=[str((edge - high) / 2), str((edge - low) / 2)],
        characteristic=list(map(int, characteristic.all_coeffs())),
    )


def release(fields, steps, count):
    index, h2 = native(N, count, fields)
    _, blank = native(N, count, [Q(0)] * N)
    assert np.array_equal(h2, blank)
    # The field-independent statement also holds with arbitrary incident
    # flux, since the swap's flux increment is exactly zero on this alphabet.
    for a, b in ((0, 4), (4, 0), (0, 0), (4, 4)):
        t = swap_term(a, b, Q(11, 7))
        assert (t.left, t.right, t.flux) == (b, a, Q(11, 7))
    h = h2 / 2
    # Independent signal of propagation. No trajectory filtering.
    marks = []
    start = index[(3,)] if count == 1 else index[(3, 4)]
    for t in (np.pi / 2, np.pi):
        prob = abs(expm(-1j * t * h)[:, start]) ** 2
        assert abs(prob.sum() - 1) < 1e-12
        sites = set(list(index)[start])
        disjoint = sum(prob[k] for word, k in index.items() if sites.isdisjoint(word))
        assert disjoint > 1e-8
        marks.append(
            dict(
                pulse_half_turns=round(t * 2 / np.pi),
                all_vacancies_clear_of_start=round(float(disjoint), 12),
            )
        )
    return dict(
        band=free_band(index, h2, count),
        launches=marks,
        initial_average_first_arrival=sum(steps[i] for i in list(index)[start]) / count,
    )


def control(fields, steps):
    """Exact parity differential on the two arms. Use opposite potential signs."""
    index, h2 = native(N, 1, fields)
    h = sp.Matrix(h2.tolist()) / 2
    x = sp.diag(*steps)

    def comm(a, b):
        return a * b - b * a

    def curvature(m):
        return 2 * comm(m, comm(m, x))

    values = []
    for i in (4, 3, 2):
        r = steps[i]
        assert steps[i - 1] == r + 1
        a, b = index[(i,)], index[(i - 1,)]
        assert curvature(h)[a, b] == 0
        control = sp.diag(*[-sp.Rational(1, v) for v in steps])
        plus, minus = curvature(h + control)[a, b], curvature(h - control)[a, b]
        assert plus == -minus == sp.Rational(1, r * (r + 1))
        values.append([r, r + 1, "0", str(plus), str(minus)])
    return values


def result():
    meta, C, areas, d = read_pairs()
    chart = sphere_chart("Level 1", "archived enrollment", *archive(1))
    steps = preparation(meta, chart)
    trace = differential(meta, C, areas, d, chart)
    return dict(
        sphere=meta,
        ring=RING,
        hand=HAND,
        source=SOURCE,
        first_arrivals_from_66=steps,
        differential_flux_by_tick=[list(map(str, r)) for r in trace],
        single=release(trace[-1], steps, 1),
        pair=release(trace[-1], steps, 2),
        first_label_last_label_native_attractive_repulsive=control(trace[-1], steps),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    record = result()
    if args.verify:
        if not matches(HERE / "neutral.json", record):
            raise ValueError("Changed neutral release records")
        print("Verified the released neutral single, dimer, and signed controls.")
    else:
        print(json.dumps(record, indent=2))
