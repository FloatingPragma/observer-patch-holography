"""Independent face incidence, two-order solution and a hidden price control."""

import json
from fractions import Fraction as F
from math import cos, hypot, pi, sin

import numpy as np
import pytest

from . import q_shape as qs


def test_replay():
    saved = json.loads(qs.OUT.read_text())
    read = json.loads(json.dumps(qs.report(), default=str))
    assert read["design"] == saved["design"]
    assert read["alternative"] == saved["alternative"]
    assert (
        read["manifest"]
        == saved["manifest"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    assert read["contact"] == saved["contact"] == [1597177764, 1597177784]
    assert read["settings"].keys() == saved["settings"].keys()
    for k, s in read["settings"].items():
        actual = s.pop("records")
        ref = saved["settings"][k].pop("records")
        assert s == saved["settings"][k]
        assert actual.keys() == ref.keys()
        for name, rates in actual.items():
            assert rates == pytest.approx(ref[name], abs=2e-14, rel=0)


def test_incidence_and_shape():
    p, h, s, ids = qs.q.apparatus()
    g = p.chart
    e, x, y = qs.observed(g, h, s, ids)
    edge = s.edges[1]
    assert e == {edge: 1, edge[::-1]: -1}
    # D on a single source link sees just its two faces.
    v = qs.turns(g, {1: -F(1, 9), 3: F(1, 18)})
    assert qs.linear((1, e), (-1, x)) == v
    w = qs.turns(
        g, {1: -1, 2: -3, 3: -1, 5: 3, 6: 3, 7: 6, 8: 6, 10: -3, 12: -6, 13: -3, 14: -3}
    )
    assert w.get(edge, 0) == 0 and len(w) == 98 and max(map(abs, w.values())) == 7
    assert qs.linear((486, y), (-1116, x), (630, e)) == w
    assert qs.inner(w, v) == F(29, 9)
    assert qs.inner(v, v) == F(19, 162)
    assert qs.inner(w, v) / 162 == F(29, 1458)
    # These are fields with zero divergence on the whole observed support.
    for add in (w, v):
        assert all(sum(a for (i, _), a in add.items() if i == j) == 0 for j, _ in add)
        assert all(d in g.index for d in add)


def test_independent_contact_solution():
    g = pi / 4
    data = qs.report()["settings"]
    for label, row in data.items():
        for name, record in row["records"].items():
            sign = 1 if "A" in name else -1
            d = F(sign, 9) if label == "gain" else 0
            w = hypot(g, d)
            hop = g**2 * (sin(w) / w) ** 2
            odd = (cos(w) ** 2 + (float(d) - g) ** 2 * (sin(w) / w) ** 2) / 2
            assert record["hop"] == pytest.approx(hop, abs=1e-14)
            assert record["odd"] == pytest.approx(odd, abs=1e-14)
            assert record["detuning"] == pytest.approx(float(d), abs=1e-14)
            assert record["change"] == 4 * sign
    assert data["gain"]["AB_increment"] == 3
    assert data["gain"]["records"]["AD"]["hop"] > 0.49
    assert data["gain"]["records"]["BD"]["odd"] > 0.57


def test_unmeasured_exterior_does_not_enter_moments():
    """Close the unused rim in two different weighted ways for a spectral control."""
    p, h, s, ids = qs.q.apparatus()
    g = p.chart
    links = sorted({tuple(sorted(d)) for d in g.index})
    # Each column stores the actual incident signs. Complete cut columns
    # by adding a separate residual face for this numerical control.
    c = np.array(
        [
            [int(g.index.get(d) == i) - int(g.index.get(d[::-1]) == i) for d in links]
            for i in range(len(g.area))
        ],
        float,
    )
    rim = -c.sum(axis=0)
    e = np.zeros(len(links))
    e[links.index(s.edges[1])] = 1
    trial = qs.observed(g, h, s, ids)
    data, settings = qs.design(g, trial)
    alt, hidden = qs.nonmonotone(g, h, s, ids, trial[0])
    assert data["moments"] == [F(1, 6), F(19, 162), F(65, 729), F(463, 6561)]
    assert min(alt["bernstein"]) > F(19, 100)
    assert np.linalg.matrix_rank(np.asarray(alt["constraints"], float)) == 4
    gamma = qs.turns(g, settings["shape"])
    for extra in [0.0, 1 / (9 * sum(abs(rim)))]:
        d = c.T @ (c / np.array(g.area, dtype=float)[:, None]) / 9 + extra * np.outer(
            rim, rim
        )
        x, u = np.linalg.eigh(d)
        assert min(x) > -1e-12 and max(x) < 4 / 3 + 1e-12
        weights = (u.T @ e) ** 2
        np.testing.assert_allclose(
            [weights @ x**j for j in range(1, 5)],
            np.array(data["moments"], float),
            rtol=0,
            atol=2e-14,
        )
        z = np.array([float(gamma.get(d, 0)) for d in links])
        np.testing.assert_allclose(
            z, 486 * (d @ d - (19 / 27) * d) @ e, rtol=0, atol=3e-14
        )
        # Use the analytic principal frequency, independent of the covariance bound.
        freq = 2 * np.arcsin(np.sqrt(np.maximum(0, x)) / 2)
        f = 1 / np.sinc(freq / pi)
        price = (u.T @ e) @ (f * (u.T @ z)) / 27
        assert price > float(data["principal_floor"]) > 0.01989
        untested = 1 + 3 * np.polynomial.polynomial.polyval(
            x, [0.0, *map(float, alt["monic"])]
        )
        assert min(untested) > 0.19
        residual = u @ ((untested - 1) * (u.T @ e))
        np.testing.assert_allclose(
            residual, [float(hidden.get(j, 0)) for j in links], rtol=0, atol=2e-14
        )
        assert abs(residual @ z) < 1e-12
        assert abs(residual @ d @ e) < 1e-12
        for i in ids:
            base = qs.q.sharp(h, s, i, False)
            base[s.edges[1]] = 0
            assert abs(residual @ [float(base.get(d, 0)) for d in links]) < 1e-12
        assert residual @ c[18] / 27 == pytest.approx(
            371270234497 / 158006632753800 / 9, abs=1e-14
        )
        assert not any(vertex in s.edges[1] for d in g.boundary[18] for vertex in d)


def test_explicit_error_budget():
    # Each zero-detuning copy has hop = odd = 1/2.
    for err in (0.001, 0.003):
        assert 2 * (pi / 4) * err / (0.5 - err) < 29 / 1458
    assert 2 * (pi / 4) * 0.001 / 0.499 < 0.00315
    assert 2 * (pi / 4) * 0.00005 / 0.49995 < 0.000261
