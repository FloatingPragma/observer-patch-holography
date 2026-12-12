"""A mobile neutral star. Full graph translation cycles and a finite response check."""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
import argparse
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.star_transport import (
    carrier as c,
)
from model.candidate_laws.reciprocal_seam.electric import swap_term

HERE = Path(__file__).resolve().parent
BASIS = np.array([[1, 0], [0.5, np.sqrt(3) / 2]])


def point(v):
    """Axial coordinates multiplied by three, one pitch per Bravais translation."""
    s, i, j = v
    return np.array([3 * i + s, 3 * j + s], int)


def translate(state):
    """Move the cell containing the lower back to cell 0."""
    sites, field = state
    _, x, y = sites[0]

    def near(v):
        return (v[0], v[1] - x, v[2] - y)

    return tuple(map(near, sites)), tuple(
        ((near(a), near(b)), k) for (a, b), k in field
    )


def step(state, a, b):
    sites, field = state

    def code(v):
        return 5 if v == sites[0] else 1 if v in sites else 0

    data = Counter(dict(field))
    t = swap_term(code(a), code(b))
    assert a in c.around(b) and t.left != t.right
    c.current(data, a, b, t.flux)
    nxt = tuple(a if v == b else b if v == a else v for v in sites)
    out = ((nxt[0], *sorted(nxt[1:])), tuple(sorted(data.items())))
    assert c.gauss(out)
    return out


def displacements(state, nxt):
    def measures(s):
        terms = [point(v) for v in s[0]]
        x = sum(terms)
        d = x - 4 * terms[0]
        string = sum(k * (point(a) - point(b)) for (a, b), k in s[1])
        np.testing.assert_array_equal(d, string)
        return x, d

    x, d = measures(state)
    y, e = measures(nxt)
    return y - x, e - d  # 12 times the centroid increment and 3 times the dipole


def path(a, b, left, right):
    # C,D -> E,F using the central edge. Restore the weak centre and its strings.
    x, y = left
    u, v = right
    state = c.canonical(a, 0)[0]
    chain = [state]
    for i, j in [(b, u), (a, b), (x, a), (b, v), (a, b), (y, a), (b, v)]:
        state = step(state, i, j)
        chain.append(state)
    assert state == c.canonical(b, 0)[0]
    return chain


def paths():
    for a in (c.A, c.B):
        for b in c.around(a):
            for left in permutations(set(c.around(a)) - {b}):
                for right in permutations(set(c.around(b)) - {a}):
                    yield path(a, b, left, right)


def graph():
    # Include every native contact between the trial configurations. Retain
    # the full incident diagonal, with symmetric colours making equal swaps quiet.
    vertices = sorted({translate(s) for chain in paths() for s in chain})
    index = {v: i for i, v in enumerate(vertices)}
    diag = []
    edges = []
    for i, state in enumerate(vertices):
        (weak, *colours), f = state
        exits = c.moves(frozenset(state[0]))
        inside = [(weak, b) for b in c.around(weak) if b in colours]
        diag.append(
            sum(v * v for _, v in f) / 18 + 8.5 * len(exits) + 0.5 * len(inside)
        )
        for a, b in (*exits, *inside):
            nxt = step(state, a, b)
            j = index.get(translate(nxt))
            if j is None:
                continue
            x, d = displacements(state, nxt)
            edges.append((i, j, *x, *d))
    rows = Counter(edges)
    for (i, j, x, y, a, b), m in rows.items():
        assert i != j and rows[j, i, -x, -y, -a, -b] == m
    pairs = np.array([(i, j, x, y, a, b) for i, j, x, y, a, b in edges if i < j])
    return np.array(diag), pairs


def solve():
    diagonal, edges = graph()
    i, j = edges[:, :2].T
    x = edges[:, 2:4] @ BASIS / 12
    d = edges[:, 4:] @ BASIS / 3
    size = len(diagonal)
    H = np.diag(diagonal)
    np.add.at(H, (i, j), -0.5)
    np.add.at(H, (j, i), -0.5)
    vals, vec = np.linalg.eigh(H)
    psi = vec[:, 0] * np.sign(vec[0, 0])
    assert psi.min() > 0
    W = psi[i] * psi[j]
    incidence = np.eye(size)[j] - np.eye(size)[i]

    def curvature(shift):
        fixed = shift.T @ (W[:, None] * shift)
        # Independent of any small energy splitting. Minimize the weighted
        # edge phase over vertex phase corrections in the same crystal sector.
        a = np.sqrt(W)[:, None] * incidence[:, 1:]
        b = np.sqrt(W)[:, None] * shift
        residual = b - a @ np.linalg.lstsq(a, b, rcond=1e-14)[0]
        relaxed = residual.T @ residual
        return dict(fixed=fixed.tolist(), relaxed=relaxed.tolist())

    def current(shift):
        # Direct static response: the diamagnetic term and all current lines.
        J = incidence.T @ (0.5 * W * shift[:, 0]) / psi
        gaps = vals[1:] - vals[0]
        weights = 2 * (vec[:, 1:].T @ J) ** 2 / gaps
        contact = W @ (shift[:, 0] ** 2)
        return dict(
            contact=contact,
            subtraction=weights.sum(),
            static=contact - weights.sum(),
            imaginary={
                str(x): contact - weights @ (gaps**2 / (gaps**2 + x * x))
                for x in (0.01, 1, 100)
            },
        )

    out = dict(
        vertices=size,
        edges=len(i),
        energy=vals[0],
        gap=vals[1] - vals[0],
        centroid=curvature(x),
        charge=curvature(d),
        response=dict(centroid=current(x), charge=current(d)),
    )
    # One edge removed from the electromagnetic phase prescription. This
    # changes a cycle and tests sensitivity to a flux that is not a gradient.
    fault = d.copy()
    fault[0, 0] += 1
    out["changed_phase"] = curvature(fault)["relaxed"][0][0]
    return out


def full():
    orbits = []
    for chain in paths():
        dx, dd = map(sum, zip(*(displacements(a, b) for a, b in zip(chain, chain[1:]))))
        assert not np.any(dd)
        assert np.array_equal(dx, 4 * (point(chain[-1][0][0]) - point(chain[0][0][0])))
        orbits.append(tuple(int(y) for y in dx))
    assert len(orbits) == 24
    t = Q(481, 1000)
    gap = Q(13) + Q(1, 6) - t
    assert (Q(8, 25) + Q(1, 3) - t) * gap > Q(3, 2)
    assert (Q(77, 200) + Q(1, 3) - t) * gap > 3
    trial = Q(35, 73)
    bound = 1 / (1 + 3 / (Q(13) + Q(1, 6) - trial) ** 2)
    return dict(
        steps_per_transfer=7,
        paths=len(orbits),
        directions=sorted({str(t) for t in orbits}),
        parents=c.check_geometry(),
        trial=str(51 + trial),
        outside=str(51 + t),
        connected_probability_at_least=float(bound),
    )


def verify(a, b):
    if isinstance(a, dict):
        # The geometry census uses integer keys before JSON encoding.
        assert set(map(str, a)) == set(b)
        for k, v in a.items():
            verify(v, b[str(k)])
    elif isinstance(a, list):
        for v, w in zip(a, b, strict=True):
            verify(v, w)
    elif isinstance(a, float):
        np.testing.assert_allclose(a, b, rtol=2e-5, atol=2e-13)
    else:
        assert a == b


def data():
    return dict(full=full(), projection=solve())


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    readings = data()
    if p.parse_args().verify:
        saved = json.loads((HERE / "readings.json").read_text())
        verify(readings, saved)
        print("Verified star transfers, isolation inequalities and current controls.")
    else:
        print(json.dumps(readings, indent=2, allow_nan=False))
