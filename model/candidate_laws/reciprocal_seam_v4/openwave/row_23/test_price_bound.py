"""Native return, arbitrary delay and an alias on real inputs."""

import json
from math import cos, hypot, pi, sin

import numpy as np
import pytest
from flint import arb, ctx

from . import price_bound as pb
from . import transfer_scale as ts


def test_certificate_and_real_only_inputs():
    data = json.loads(pb.SOURCE.read_text())
    assert json.loads(pb.OUT.read_text()) == pb.report()
    assert (
        data["manifest"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    s, order = ts.panel(True)
    assert not any(s.exterior)
    for key, sign in (("even", 1), ("odd", -1)):
        outer, inner = ts.frame(order, sign).T
        initial = [(outer + inner) / np.sqrt(2), outer]
        raw = [
            [sum(abs(s.evolve(n, v)[order[::3]]) ** 2) for v in initial] for n in (2, 4)
        ]
        source = data[key]["live_rates"]
        np.testing.assert_allclose(
            raw, np.array(source[:2])[:, [0, 2]], atol=1e-13, rtol=0
        )
        for row in source[:2]:
            row[1] = None
    with ctx.workprec(160):
        assert pb.bounds(data, "real") == pb.report()["real"]


def panel(g, chi, theta):
    d = 4 * chi
    w = hypot(g, d)
    h = np.array([[d, -g], [-g, -d]])
    return (cos(w) * np.eye(2) - 1j * sin(w) * h / w) @ np.diag(
        np.exp([1j * theta, -1j * theta])
    )


def records(u):
    states = np.array([[1, 1], [1, 1j], [np.sqrt(2), 0]]).T / np.sqrt(2)
    return np.array(
        [abs(np.linalg.matrix_power(u, j)[0] @ states) ** 2 for j in (1, 2)]
    )


@pytest.mark.parametrize("factor,theta", [(1, -0.52), (1.25, 0.35)])
def test_real_inversion_breaks_the_delay_but_retains_a_branch(factor, theta):
    g = pi / 4
    chi = factor / 108
    w = hypot(g, 4 * chi)
    scale = (pi - w) / w
    a = panel(g, chi, theta)
    alias = panel(scale * g, scale * chi, -theta)
    np.testing.assert_allclose(alias, -a.conjugate(), atol=1e-14, rtol=0)
    first, second = records(a), records(alias)
    np.testing.assert_allclose(first[:, [0, 2]], second[:, [0, 2]], atol=1e-14, rtol=0)
    assert abs(first[0, 1] - second[0, 1]) > 0.4
    for rowset, actual in ((first, chi), (second, scale * chi)):
        rows = [[arb(float(v)) for v in line] for line in rowset]
        assert abs(pb.real_price(*[row[::2] for row in rows]) - chi) < 1e-12
        assert abs(pb.full_price(*rows) - actual) < 1e-12
