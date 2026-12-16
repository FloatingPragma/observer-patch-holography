"""Check the charge-only inference against native generators on independent inputs."""

import numpy as np
import pytest
from scipy.linalg import expm

from . import certificate, experiment, native, reader, scale


@pytest.fixture(scope="module")
def result():
    return experiment.run(audit=True)


def test_balance_and_endpoint(result):
    assert result["manifest"] == "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
    assert result["priority"] == "7443c922d9d8fcf5551ec9677c648d51e2c3f8f054916eb5f8b45f6513e63a28"
    assert result["exterior"]["flux"] == {"1": [1, 2, 3], "5": [-3, -2, -1]}
    assert result["audit"]["panel"]["cut"] == 70
    assert certificate.dimension() == result["audit"]["panel"]["rank"] == 132
    for t in (12, 14, 18):
        _, lo, hi = native.first.SETTINGS[t]
        a, b = result["early"][1][t]["ratios"]
        assert lo < a < b < hi
        a, b = result["early"][5][t]["ratios"]
        assert a < 0 < b


def test_reader(result):
    r = result["timing"]
    for row in r["arms"].values():
        assert (row["counts"].sum(axis=1) == reader.COPIES).all()
        for estimates in row["readings"].values():
            assert abs(estimates["estimate"]-estimates["direct"]) < estimates["radius"]
        prediction = row["readings"]["home"]
        assert (abs(prediction["estimate"]-row["held_hits"]/reader.COPIES)
                < prediction["radius"]+row["held_radius"])
    for changed in r["inactive"]:
        assert abs(changed["estimate"]-changed["direct"]) > .02
    a, b = [r["arms"][k]["readings"] for k in ("plus", "minus")]
    assert a["Q"]["direct"] == pytest.approx(b["Q"]["direct"], abs=1e-12)
    assert b["home"]["direct"]-a["home"]["direct"] > .02
    assert b["total"]["direct"]-a["total"]["direct"] > .01


def test_direct_unsteady_launch(result):
    """Use all 140 columns of the registered exponential, without position blocks."""
    visitor = native.launch(5)
    s = visitor.sector
    rng = np.random.default_rng(7443)
    v = rng.normal(size=20)+1j*rng.normal(size=20)
    v /= np.linalg.norm(v)
    rho = np.outer(v, v.conj())
    assert np.linalg.norm(native.neutral.F @ rho-rho @ native.neutral.F) > .1
    operators = [expm(-1j*s._generator(layer)) for layer in s.layers]
    x = visitor.injection @ v
    probabilities = []
    active = []
    for t in range(1, 154):
        k = (t-1) % 3
        if t > 150:
            active.append(s.work(x, s.layers[k])["total"]/native.dynamics.WORK_PER_PHASE)
        x = operators[k] @ x
        if t in reader.PANEL:
            probabilities.append(abs(x)**2 @ visitor.labels)
    direct = dict(home=(abs(x)**2 @ visitor.labels)[-1],
                  total=np.mean(active), Q=np.trace(rho @ native.neutral.Q).real,
                  uniform=abs(v.sum())**2/20)
    for name, value in direct.items():
        prediction = reader.observe(np.array(probabilities), result["timing"]["reader"][name])
        assert abs(prediction["estimate"]-value) < reader.ERROR


def test_stationary_and_paid(result):
    for stock, name in ((5, "lower"), (1, "colour")):
        row = result["stationary"][stock]
        checked = result["audit"][name]
        assert abs(row["mean"]-checked["first"]) < checked["margin"]
        assert checked["second"]-checked["first"] > .10
        assert abs(sum(row["steps"]["switches"])) < 1e-12
        assert max(abs(np.asarray(row["changes"])).ravel()) < 1e-12
        # A stock-dependent common offset is invisible to every position record.
        visitor = native.launch(stock)
        rng = np.random.default_rng(322)
        v = visitor.injection[:, 0]
        u = visitor.evolve(3, np.eye(len(v)))
        offset = rng.uniform(.1, .2)
        a = np.linalg.matrix_power(u, 51) @ v
        b = np.linalg.matrix_power(u*np.exp(-3j*offset), 51) @ v
        np.testing.assert_allclose(abs(a)**2, abs(b)**2, atol=1e-13)
    assert abs(result["stationary"][5]["mean"]-.141068) < 1e-6
    assert abs(result["stationary"][5]["phase"]-.117783) < 1e-6
    s = result["scale"]
    assert s["preparation"]["port"] == 30
    assert .33 < s["preparation"]["survival"][-1] < .34
    assert sum(s["counts"]) == s["attempts"]
    assert s["bound"]["missing"] < .003
    assert scale.TAIL < 1.1e-7
    meter = s["meter"]
    assert s["bound"]["low"] < meter["mean"] < s["bound"]["high"]
    assert abs(meter["mean"]-result["stationary"][5]["mean"]) < meter["radius"]
    for row in meter["records"]:
        assert sum(row["fields"])+row["missed"] == s["attempts"]
        assert all(sum(counts) == s["attempts"] for counts in row["signs"])
    with pytest.raises(ValueError):
        scale.compare(native.launch(1))


def test_coherent_and_unobserved_waits():
    a = np.array([[.6, .8j], [.8j, .6]])
    v = np.array([1., 0.])
    clocks = np.array([np.linalg.matrix_power(a, n) @ v for n in range(16)])
    np.testing.assert_allclose(scale.filter_outputs(a, v, bins=16),
                               np.fft.fft(clocks, axis=0)/16, atol=1e-14)
    direct = sum(np.outer(x, x.conj()) for x in clocks)/16
    np.testing.assert_allclose(scale.dephase(a, v, depth=4, passes=1), direct, atol=1e-14)
