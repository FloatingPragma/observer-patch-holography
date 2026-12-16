"""Check the remote decoder by local forward propagation and the actual booking."""

from collections import defaultdict
from fractions import Fraction as F
import json

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.electric import swap_term
from . import rail_flux, rail_work as r


def test_local_energy_and_current():
    q = r.charges()
    faces, data = r.survey()
    paths, c, a = r.launch(faces, data)
    e = q @ paths
    first, de, d, w = r.price(q, faces, data)
    # Check the divergence and the full field cross term on the first write.
    observed = np.zeros_like(q)
    for j, (left, right, *_) in enumerate(data["edges"]):
        observed[:, left] += e[:, j]
        observed[:, right] -= e[:, j]
    assert np.array_equal(observed, q)
    symbols = {1: 1, -3: 5, 0: 0}
    after = 18 * first + de
    for i in range(len(q)):
        term = swap_term(symbols[q[i, 2]], symbols[q[i, 3]], F(int(after[i]), 18))
        assert 18 * term.flux == after[i] + 18 * d[i]
    mixed = -(e @ c) * (2 // a) @ c[r.BC]
    assert np.array_equal(mixed, de)
    assert np.array_equal((after + 18 * d) ** 2 - after**2 - 18 * d * mixed, 18 * w)
    # The booking term needed in the price is visible to the two ends.
    assert np.sum(d * de != 0) == 732
    assert np.sum(np.sign(w) != np.sign(d * (2 * first + d))) == 40


def test_exact_forward_basis_and_action():
    faces, data = r.survey()
    chart = rail_flux.Chart(
        {k: row for k, *row in json.loads(rail_flux.OUT.read_text())["adjacency"]}
    )
    tap = tuple(data["panels"]["Q"]["tap"])
    list(chart.series(tap, 3))
    ids = [faces["homes"][i] for i in r.rm.NAMES]
    links = [(ids[i], ids[j]) for i, j, *_ in data["edges"]]
    for link in links:
        list(chart.series(link, 0))

    def pilot(link):
        e = defaultdict(F, {link: F(1), link[::-1]: F(-1)})
        b = [F(0)] * len(chart.area)
        x = defaultdict(F)
        observed = []
        for _ in range(3):
            for edge, h in e.items():
                x[edge] += h
            for j, boundary in enumerate(chart.boundary):
                b[j] -= sum(e[z] for z in boundary) / 3
                # x is the auxiliary potential in the action.
                assert b[j] == -sum(x[z] for z in boundary) / 3
            for j, boundary in enumerate(chart.boundary):
                for u, v in boundary:
                    h = b[j] / (3 * chart.area[j])
                    e[u, v] += h
                    e[v, u] -= h
            observed.append(1458 * e[tap])
        return observed

    T = np.array([pilot(edge) for edge in links], dtype=object)
    paths, _, _ = r.launch(faces, data)
    _, base, active = next(s for s in r.signals(faces, data) if s[0] == "Q")
    np.testing.assert_array_equal(paths @ T, base)
    booked = paths @ T
    booked[2, 1:] -= T[r.BC, :2]
    booked[3, 1:] += T[r.BC, :2]
    np.testing.assert_array_equal(booked, active)


def test_meter_and_reserved_controls():
    report = r.report()
    assert report == json.loads(r.OUT.read_text())
    assert report["classes"] == 98 and report["gap"] == 13
    assert report["same_current_prices"] == 47
    assert report["panels"]["P"]["active_classes_and_conflicts"] == [1283, 22]
    assert all(z[1] > 0 for z in report["panels"]["Q"]["by_write"].values())
    assert report["current_and_second"] == [495, 0]
    x, d, w = r.table()
    assert np.array_equal(
        x, r.charges() @ np.array(report["panels"]["Q"]["active"])[:, 1:]
    )
    assert r.groups(x, w) == [1135, 0]
    assert r.margin(x, d) >= 13
    for case in report["same_current"] + report["extremes"] + report["same_price"]:
        # Six integer bins of adversarial error, below half the proven gap.
        a, b = case["Q"]
        assert r.decode((a + 6) / 1458, (b - 6) / 1458) == (
            case["current"],
            case["work"],
        )
    with pytest.raises(ValueError):
        r.decode(10, 10)
    # Same incremental pulse for every fixed delta. Reverse the source
    # comparison and keep the work fixed instead.
    _, base, active = next(s for s in r.signals(*r.survey()) if s[0] == "Q")
    assert np.array_equal(r.charges() @ (active - base), np.outer(d, [0, -81, -162]))
    assert {1, -4} <= set(d[w == 12])
    assert [min(w[d == 1]), max(w[d == 1])] == [-71, 73]


def test_shared_faces_correct_the_wrong_launch():
    q = r.charges()
    faces, data = r.survey()
    e, _, d, w = r.price(q, faces, data)
    paths, c, _ = r.launch(faces, data)
    f, g = (q @ paths @ c)[:, [6, 7]].T
    _, base, active = next(s for s in r.signals(faces, data) if s[0] == "Q")
    for i in range(len(q)):
        on, off = [F(int(q[i] @ a[:, 1]), 1458) for a in (active, base)]
        assert r.shared(int(e[i]), int(f[i]), int(g[i]), on, off) == w[i]
        assert -18 * (on - off) == d[i]
    # Independently check the two face changes for the hidden circulation.
    chart = rail_flux.Chart(
        {h: row for h, *row in json.loads(rail_flux.OUT.read_text())["adjacency"]}
    )
    bc = (faces["homes"]["B"], faces["homes"]["C"])
    pair = [chart.face(*bc), chart.face(*bc[::-1])]
    change = np.zeros(2, dtype=int)
    for index, coefficient in zip([13, 14, None], rail_flux.WEIGHTS, strict=True):
        if index is None:
            edge = rail_flux.HEX[:2]
        else:
            u, k = faces["apertures"][index][0]
            edge = (u, chart.rows[u][k])
        cycle = set(chart.boundary[chart.face(*edge)])
        for j0, t in enumerate(pair):
            change[j0] += coefficient * sum(
                ((u, v) in cycle) - ((v, u) in cycle) for u, v in chart.boundary[t]
            )
    assert change.tolist() == [0, -1]
    s = np.zeros(11, int)
    s[[1, 3, 5]] = 1
    s[4] = -3
    i = int(np.flatnonzero(np.all(q == s, axis=1))[0])
    assert e[i] == 1 and d[i] == 1
    assert r.shared(1, int(f[i]), int(g[i]), F(-1, 18), 0) == 45
    assert r.shared(1, int(f[i]), int(g[i]) - 1, F(-1, 18), 0) == 43
