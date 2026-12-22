"""Independent first-write covariance and an entropy competitor on legal openings."""
import json

import numpy as np
import pytest

from ..chime import memory
from ..unison import reader
from ..unison.round_screen import geometry
from . import opening, read


def test_first_rate_dense_instrument_and_later_reports():
    log, tape, _, _ = read.receive(opening.HERE / "records" / "L1-41502")
    c = geometry.chart(log["faces"])
    u, noise = opening.project(log, tape)
    data = {k: tape[k] for k in ("lo", "hi", "close")}
    data["rate"] = tape["rate"][:, :, 1]
    gain = reader.verify(log, data)[0][0]
    y = data["rate"][0] - memory.divergence(np.sqrt(c.weight)*gain, c.edges, c.area)

    # Use the local edge differences and independent probe columns in corner
    # coordinates, without a modal decomposition or the predictor in read.py.
    eye = np.eye(len(u))
    targets = memory.differences(eye, c.edges, c.area)*np.sqrt(c.weight)
    gates = np.hstack((targets, np.sqrt(1.5)*eye/(2*c.radius)))
    kick = -gates @ gates.T / 6
    logp = []
    stats = opening.summary(u, noise)
    for name, ctrl in stats["controls"].items():
        a = ctrl["variance"]
        response = np.hstack((np.sqrt(a)*kick, np.sqrt(a)*eye, gates/np.sqrt(12), np.sqrt(1.5)*eye))
        lower = np.linalg.cholesky(response @ response.T)
        z = np.linalg.solve(lower, y)
        np.testing.assert_allclose(z@z, ctrl["pivot"], rtol=1e-12)
        logp.append(-np.log(lower.diagonal()).sum() - (z@z)/2)
    np.testing.assert_allclose(logp[1]-np.array(logp),
                               [x["nominal_minus_control"] for x in stats["controls"].values()],
                               atol=1e-11)
    tape["rate"][1:, :, 1] += 1000.
    tape["lab"][1:] = 1
    np.testing.assert_allclose(opening.project(log, tape), (u, noise))
    tape["lab"][0, 0, 0] = 1
    with pytest.raises(ValueError, match="initial bits"):
        opening.project(log, tape)


def test_no_write_is_no_observation():
    log = dict(passes=0, initial_loads=[1]*20, final_loads=[1]*20)
    s = opening.summary(*opening.project(log, {}))
    assert s == dict(directions=0, variance=None, interval95=None, controls={})
    log["initial_loads"][:2] = [2,0]
    with pytest.raises(ValueError, match="opportunity"):
        opening.project(log, {})
    assert opening.summary(np.zeros(2), np.ones(2))["interval95"] == []


def test_cost_if_opportunity_floor_is_removed():
    c = opening.opportunity(80, np.array([.4, .75, 1.]))
    f = c["rival_equal_probability"]
    d = c["rate_kl_per_active_run"]
    p = np.array([f, 1-f, 1-f, f]).reshape(2,2)/2
    np.testing.assert_allclose(p.sum(axis=0), .5)
    np.testing.assert_allclose(p.sum(axis=1), .5)
    delta = np.sum(p*np.log(4*p)) + (p[0,1]+p[1,0]-.5)*d
    assert delta < 0
    np.testing.assert_allclose(delta, c["rival_cost_change_given_two"])


def test_eight_received_histories():
    saved = json.loads((opening.HERE / "opening.json").read_bytes())
    fresh = opening.audit()
    assert len(fresh["trials"]) == 8
    assert fresh["pooled"]["directions"] == 816
    for x, y in zip(fresh["trials"], saved["trials"], strict=True):
        assert (x["key"],x["receipts"]) == (y["key"],y["receipts"])
        np.testing.assert_allclose(x["interval95"], y["interval95"], atol=1e-10)
    np.testing.assert_allclose(fresh["pooled"]["interval95"], saved["pooled"]["interval95"])
    assert [t["within95"] for t in fresh["pooled"]["controls"].values()] == [False,True,False]
