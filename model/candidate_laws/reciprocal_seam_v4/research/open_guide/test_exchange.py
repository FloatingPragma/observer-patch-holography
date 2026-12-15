"""Compare every chart response with the four independent occupation preparations."""

import numpy as np
from scipy.linalg import expm

from ..source_motion import crossing
from . import exchange, lane, ordinary, spin_plan


def test_isolated_service_and_feeders():
    assert ordinary.feeds() == dict(outlet=[[3, 1]], fork=[[3, 28], [6, 1]])
    panel = ordinary.comparison()
    assert max(panel["amplitudes"]) < 1e-10
    assert panel["records"] == 904320 and panel["residual"] < 1e-10
    assert abs(panel["disconnected"]-panel["ordinary"]) < 1e-10
    assert panel["ordinary"]-panel["connected"] > .45


def test_two_rail_angles():
    chart = crossing.chart()
    assert chart["actions"] == 120
    assert max(chart["leakage"], chart["turn"], chart["axes"]) < 1e-9
    a, b, prep = spin_plan.inputs()
    assert np.linalg.norm(b[prep["turn"]]+a) < 1e-9
    x = abs(b @ a.conj())**2
    assert min(x) < 1e-10 and max(x) > .9999
    plan = spin_plan.forecast()
    run = exchange.sample(plan)
    for row in run["rows"]:
        assert row["passed"] == 120
        u = expm(-1j*spin_plan.COUNT*lane.operator(2, row["field"]))
        assert np.linalg.norm(u[2:4, 0]+u[2:4, 4]) < 1e-10
        scale = 2*abs(u[2, 0]*u[3, 4])**2
        assert scale > .016
        assert max(abs((1-x)*scale-row["exact"])) < 1e-10
        assert max(abs(np.subtract(row["copied"], scale/2))) < 1e-10
        assert min(row["altered"]) > .15
        assert abs(row["values"][prep["unit"]]) < run["bound"]
