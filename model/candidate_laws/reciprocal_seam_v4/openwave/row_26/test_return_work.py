"""Exact signed propagation, charge bookings, and two independent price meters."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json

import numpy as np
from sympy import Matrix

from model.candidate_laws.reciprocal_seam.electric import swap_term
from . import rail_flux, return_work as r


def forward():
    # Independent local replay with the incidence carried by oriented darts.
    faces, data = r.field.survey()
    chart = rail_flux.Chart(
        {h: row for h, *row in json.loads(rail_flux.OUT.read_text())["adjacency"]}
    )
    taps = [tuple(data["panels"][t]["tap"]) for t in "PQ"]
    homes = [faces["homes"][s] for s in r.field.rm.NAMES]
    links = [(homes[i], homes[j]) for i, j, *_ in data["edges"]]
    for tap in taps:
        list(chart.series(tap, 4))
    for tap in links:
        list(chart.series(tap, 0))
    for a, b in links:
        e = defaultdict(F)
        e[a, b], e[b, a] = F(1), F(-1)
        y = [F(0)] * len(chart.area)
        readings = []
        for i in range(3):
            for j, boundary in enumerate(chart.boundary):
                y[j] -= sum(e[edge] for edge in boundary) / 3
            for j, boundary in enumerate(chart.boundary):
                for u, v in boundary:
                    inc = y[j] / (3 * chart.area[j])
                    e[u, v] += inc
                    e[v, u] -= inc
            if i == 0:
                e[a, b] -= 1
                e[b, a] += 1
            readings.append([1458 * e[t] for t in taps])
        yield np.array(readings, dtype=object).T.reshape(-1)


def test_inverse_on_every_link_and_all_omissions():
    curl, _, T = r.geometry()
    np.testing.assert_array_equal(np.stack(list(forward()), axis=1), T)
    for omit in range(6):
        v = Matrix(np.delete(T, omit, axis=0).tolist())
        assert v.rank() == 5 == v.col_join(Matrix(curl.tolist())).rank()
    # A current that gives the sharp separation and one giving no difference.
    assert abs(T[r.USED, 5]).max() == 3
    assert not np.any(curl[:, 2] - curl[:, 3])
    assert not np.any(T[:, 2] - T[:, 3])


def test_actual_charges_and_endpoint_phases():
    d = json.loads(r.SETTLED.read_text())
    symbols = d["types"]
    data = r.report()
    assert data == json.loads(r.OUT.read_text())
    assert data["P3_Q2"] == dict(classes=45, conflicts=0, gap=54)
    assert data["P4"] == dict(classes=45, conflicts=0, gap=1)
    assert data["Q"]["conflicts"] == 3
    assert data["nonadditive"] == 51
    assert data["examples"]["BK DL"]["price"] == 64
    assert data["examples"]["BK DL"]["signals"][3:] == [0, 0, 0]
    for name, j in r.launches():
        for n, edge in enumerate(d["edges"]):
            if edge["name"] not in name.split():
                continue
            a, b = [symbols[d["order"].index(s)] for s in edge["name"]]
            x = F(7, 13)
            out = swap_term(a, b, x)
            assert out.flux - x == j[n]
            back = swap_term(out.left, out.right, F(5, 9))
            assert (back.left, back.right) == (a, b)
            assert back.flux - F(5, 9) == -j[n]


def test_integer_resolution_and_reserved_reading():
    curl, areas, T = r.geometry()
    for _, j in r.launches():
        reports = T @ j / 1458
        expected = curl @ j
        energy = np.sum(expected**2 / areas) / 972
        for signs in product([-1, 1], repeat=5):
            values = reports[r.USED] + np.array(signs) * (0.999 / 972)
            f, price, held = r.read(values, integer=True)
            np.testing.assert_array_equal(f, expected)
            assert abs(held - reports[2]) < 1e-12
            assert abs(price - energy) < 1e-15
    j = np.sqrt(np.arange(10))
    f, _, held = r.read((T @ j)[r.USED] / 1458)
    np.testing.assert_allclose(f, curl @ j, atol=1e-12)
    assert abs(held - T[2] @ j / 1458) < 1e-13


def test_arbitrary_background_and_discriminating_control():
    # Bilinear identity on a closed test system, including arbitrary launch
    # fluxes. Geometry outside the ten contacts does not enter the cancellation.
    curl, areas, T = r.geometry()
    k = curl / (3 * np.sqrt(areas[:, None]))

    def free(e, y):
        b = y - k @ e
        return e + k.T @ b, b

    def H(e, y):
        return (e @ e + y @ y - y @ k @ e) / 108

    for name, j in r.launches():
        for z in (-2, 0, 3):
            initial = z * np.cos(np.arange(10))
            b = z * np.sin(np.arange(6))
            e1, y1 = free(initial, b)
            e2, y2 = free(e1 + j, y1)
            end = e2 - j
            blank, off = free(e1, y1)
            direct = H(end, y2) - H(blank, off)
            assert abs(direct + j @ (end - initial) / 108) < 2e-14
            corrected = direct + j @ (blank - initial) / 108
            assert abs(corrected - H(end - blank, y2 - off)) < 2e-14
            assert abs(corrected - r.read((T @ j)[r.USED] / 1458)[1]) < 2e-14
            if name == "BC":
                assert abs(corrected - 1 / 72) < 2e-14
            # No free step between opposite bookings, no pulse.
            assert np.max(abs((e1 + j) - j - e1)) < 1e-14
