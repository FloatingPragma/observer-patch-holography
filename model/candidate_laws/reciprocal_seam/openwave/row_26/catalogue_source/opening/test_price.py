"""Check the balanced case directly on edges, and on different exterior graphs."""

from fractions import Fraction as F
from itertools import combinations
import json
import networkx as nx
import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.opening import (
    price as p,
)


def test_receipt():
    assert p.send.m.matches(p.HERE / "readings.json", p.run())


def test_dipole():
    rows = json.loads((p.HERE / "sample.json").read_bytes())[1]
    d = p.run()["cases"][1]
    a, b = d["partners"]
    keys = {r[0]: r[1] for r in rows}
    x = {int(i): F(t) for i, t in d["census"]["levels"].items()}
    outside = F(d["census"]["outside_level"])
    for _, key, adj, _, mask, _ in rows:
        div = sum(
            x.get(key, outside) - x.get(keys.get(j), outside)
            for j, k in zip(adj, mask, strict=True)
            if k != 3
        )
        assert div == int(key == a) - int(key == b)
    assert x[a] - x[b] == F(145, 204)
    balanced = [
        v
        for v in combinations(sorted(set(x) - {a, b}), 3)
        if sum(x[i] for i in v) == -F(3, 2)
    ]
    assert balanced == [(1360241234, 1360241241, 1360241573)]


@pytest.mark.parametrize("extension", ["free", "cycle", "joined"])
def test_all_bills(extension):
    banks = json.loads((p.HERE / "sample.json").read_bytes())
    for rows, d in zip(banks, p.run()["cases"], strict=True):
        keys = {r[0]: r[1] for r in rows}
        g = nx.Graph()
        rim = set()
        for _, i, adj, _, mask, _ in rows:
            for j, k in zip(adj, mask, strict=True):
                if k != 3:
                    if j in keys:
                        g.add_edge(i, keys[j])
                    else:
                        rim.add(i)
        if extension == "cycle":
            nx.add_cycle(g, sorted(rim))
        elif extension == "joined":
            nx.add_star(g, [0, *sorted(rim)])

        a, b = d["partners"]
        edges = [(a, b)] + [(i, j) for i, j in g.edges if {i, j} != {a, b}]
        nodes = list(g)
        D = nx.incidence_matrix(
            g, nodelist=nodes, edgelist=edges, oriented=True
        ).toarray()

        # NetworkX gives the tail a minus sign.
        def field(q):
            return np.linalg.lstsq(-D, q, rcond=None)[0]

        for trial in d["trials"]:
            q = np.array([int(i in trial["colours"]) - 3 * int(i == a) for i in nodes])
            old = field(q)
            new = old.copy()
            new[0] += 3
            after = field(q - 3 * D[:, 0])
            radiative = new - after
            assert abs(radiative @ after) < 1e-12

            def inside(x, bounds):
                lower, upper = map(lambda s: float(F(s)), bounds)
                assert lower - 1e-12 <= x <= upper + 1e-12

            inside(old[0], trial["seam"])
            inside(old @ old / 36, trial["stationary_before"])
            inside(after @ after / 36, trial["stationary_moved"])
            inside((new @ new - old @ old) / 36, trial["field_change_if_moved"])
            inside(radiative @ radiative / 36, d["transverse_on_move"])


def test_measured_phase():
    from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.opening import (
        phase,
    )

    assert p.send.m.matches(p.HERE / "phases.json", phase.data())
    _, patches, _ = p.send.m.source_data()
    for record, case in zip(phase.data()["cases"], p.run()["cases"], strict=True):
        patch = next(u for u in patches if u["ids"][:2] == case["faces"])
        e = next(
            i for i, t in enumerate(patch["taps"]) if [t[0], t[3]] == case["partners"]
        )
        # Two different finite completions of the cut for an independent
        # coherent-overlap check. Later phases need not coincide.
        left, right = map(np.array, (patch["left"], patch["right"]))
        A = np.array(patch["corners"]) / 6
        phases = []
        for closed in (False, True):
            C = np.eye(len(A))[left] - (right[:, None] >= 0) * np.eye(len(A))[right]
            if closed:
                C[right < 0] = 0
            K = (C / A) @ C.T
            lam, U = np.linalg.eigh(K)
            active = lam > 1e-9
            theta = np.arccos(1 - lam[active] / 18)
            trans = U[e, active] ** 2 / 4
            loss = sum(trans)
            vals = []
            for i, trial in enumerate(case["trials"]):
                for j, gain in enumerate(trial["field_change_if_moved"]):
                    static = float(F(gain)) - loss
                    n = np.arange(1, 5)
                    z = np.exp(
                        -1j * n * static / 3
                        + (np.exp(-1j * np.outer(n, theta)) - 1)
                        @ (trans / (3 * np.sin(theta)))
                    )
                    assert min(abs(z[:2])) > 0.82
                    expected = record["trials"][i]["by_gain_endpoint"][j]
                    np.testing.assert_allclose(
                        np.angle(z[:3]),
                        [float(F(x)) for x in expected],
                        atol=1e-13,
                        rtol=0,
                    )
                    vals.append(float(np.angle(z[3])))
            phases.append(vals)


def test_transverse_support():
    # The residual is exactly a sum of three known face circulations.
    case = p.run()["cases"][1]
    pp = next(x for x in p.send.m.source_data()[1] if x["ids"][:2] == case["faces"])
    levels = case["census"]["levels"]

    def v(x):
        return F(levels.get(str(x), case["census"]["outside_level"]))

    stream = {77348: -5, 77458: 29, 77352: -30}

    def w(i):
        return stream.get(pp["ids"][i], 0) if i >= 0 else 0

    sq = cost = 0
    for t, left, right in zip(pp["taps"], pp["left"], pp["right"], strict=True):
        x, y = t[0], t[3]
        field = F(w(left) - w(right), 204)
        grad = v(x) - v(y)
        assert field + grad == int([x, y] == case["partners"])
        sq += field**2
        cost += grad**2
    # These sums saturate both norms, so no off-patch remainder is possible.
    assert cost == F(145, 204) and sq == F(59, 204)
