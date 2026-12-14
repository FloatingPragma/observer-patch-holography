"""Check both signs of the charge, the preparation, the line and all rejected flags."""

from math import cos, pi, sin, sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import RATE
from ..chart_links import graph
from . import four, meter, tip

C = cos(pi/5)
D = 1/12
M = meter.line(RATE, D, C)


@pytest.mark.parametrize("hole", [False, True])
def test_two_columns_and_bound(hole):
    p, _ = graph.contacts()
    c = (p+p.T)/2
    z = (p-p.T)/2
    a = tip.launch(hole)
    y = -z @ a[:graph.N]/sin(pi/5)
    u = np.column_stack((a, np.r_[0*y, y]))
    np.testing.assert_allclose(u.conj().T @ u, np.eye(2), atol=1e-12)
    s, b = tip.contact(hole=hole)
    np.testing.assert_allclose(s @ s, tip.I, atol=1e-14)
    np.testing.assert_allclose(b @ b, 2*b, atol=1e-14)
    np.testing.assert_allclose(four.side(hole, True), RATE*(tip.I-s+b), atol=1e-14)
    for f in (-3, -1, 0, 1, 3):
        edge = tip.cable(f=f, hole=hole)
        assert edge.fluxes[1][0] == f+(-3 if hole else 3)
        f0, f1 = edge.electric
        d = f1-f0
        h = tip.release(f=f, hole=hole, bridge=False)
        q = h-(RATE+(f1+f0)/2)*tip.I
        expect = (RATE**2+d*d/4)*tip.I+RATE*d*np.kron(np.eye(2), c)
        np.testing.assert_allclose(q @ q, expect, atol=1e-13)
        block = np.array([[f0+RATE*(1-C), -RATE*sin(pi/5)],
                          [-RATE*sin(pi/5), f1+RATE*(1+C)]])
        live = tip.release(f=f, hole=hole)
        np.testing.assert_allclose(live @ u, u @ block, atol=1e-10)
        np.testing.assert_allclose(tip.comparison(6, f=f, hole=hole),
                                   expm(-6j*(live-f0*tip.I)), atol=1e-13)


def test_control_domains():
    r = tip.audit()
    assert [a["dimension"] for a in r["stocks"]] == [1, 1, 1, 30, 2]
    for a in r["stocks"][:4]:
        assert abs(a["price"]) < 1e-12
    for a in [r["stocks"][-1], r["vacancy"]]:
        assert abs(a["price"]-M) < 1e-12
        assert abs(a["spatial_weight"]-2) < 1e-12
    assert r["no_bridge"]["dimension"] == 24
    assert r["other_lift"]["price"] > 2*M
    assert r["other_lift"]["spatial_weight"] < 1e-12
    assert r["bias"][1]["price"] == pytest.approx(-1/36)
    assert r["bias"][1]["spatial_weight"] < 1e-12
    for marked in (r["mark"], r["neutral_mark"]):
        assert abs(marked["tip_drift"]) < 1e-12
        assert marked["energy"] > 1
        assert marked["after"] == pytest.approx(1/15)


def test_work_and_phase():
    r = meter.sample()
    assert r["predicted"][0] < M < r["predicted"][1]
    assert r["rates"] == 40
    for j in r["rows"]:
        prep = j["preparation"]
        target = M if j["label"] == 5 else 0
        for key in ("work", "clock"):
            assert j[key][0] <= target <= j[key][1]
            assert j[key][1]-j[key][0] < (.0003 if key == "work" else 1e-6)
        assert prep["width"] < 1e-9
        assert abs(prep["price"]-target) < 1e-12
        assert len(prep["losses"]) == tip.ROUNDS
        p, *bill = np.sum(prep["losses"], axis=0)
        assert abs(p+prep["kept"]-1) < 1e-12
        assert abs(sum(bill)+prep["kept"]*prep["price"]-sum(prep["initial"])) < 1e-12
    turn = sqrt(RATE**2+RATE*C*D+D**2/4)
    prob = (1-(RATE*C+D/2)/turn)/2
    assert abs(r["rows"][0]["probes"][-1]-prob) < 1e-8


def test_bad_clocks():
    with pytest.raises(ValueError, match="equal positive"):
        tip.comparison(3)
    with pytest.raises(ValueError, match="direction"):
        meter.clock([[50, 50]]*4, 100, .001)
    with pytest.raises(ValueError, match="turning point"):
        meter.refine((.3, .4), 10, [0, 1])
