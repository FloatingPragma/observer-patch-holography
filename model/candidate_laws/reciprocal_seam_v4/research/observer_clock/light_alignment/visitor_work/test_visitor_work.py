"""Check the charge-only inference against native generators on independent inputs."""

import numpy as np
import pytest
from scipy.linalg import expm

from . import certificate, experiment, geometry, native, reader, scale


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


def test_shape_and_price_transfer(result):
    rows = result["geometry"]["records"]
    assert set(rows) == {"1235", "1544", "21352"}
    for sheet in rows.values():
        assert set(sheet) == {2, 3, 4, 5}
        for j, r in sheet.items():
            assert r["inferred"] == min(j, 7-j)
            rate = r["colour_hits"]/geometry.N
            assert abs(rate-r["predicted"]) < geometry.RADIUS
            assert abs(rate-geometry.FORECAST[5-r["inferred"]][1]) > .17
    with pytest.raises(ValueError):
        geometry.classify(.13)
    assert rows["1235"][2]["exterior"] == rows["1235"][3]["exterior"] == 14
    a = result["audit"]
    for j in (2, 3):
        assert len(geometry.orders(j)) == 720
    for stock in (1, 5):
        line = a["outer"][stock]
        assert line["first"]+line["margin"] < line["second"]-line["margin"]
    assert a["outer"][5]["first"] < a["lower"]["first"]
    assert a["outer"][1]["first"] > a["colour"]["first"]


@pytest.mark.parametrize("parent", [2, 3])
def test_vacant_guide(parent, result):
    """Compare every active generator with an independently empty environment."""
    sheet = native.guide.registration()["1235"]
    audit = result["audit"]
    rates = {}
    for stock in (1, 5):
        visitor, _ = native.registered(sheet, parent, stock)
        s = visitor.sector
        x = sheet[1][parent, 0][0]
        empty = native.dynamics.Sector(s.edges, {i: stock if i == x else 0 for i in s.owners},
                                       [0]*len(s.edges))
        layout = [*sheet[0], x]
        indices = [layout.index(empty.owners[w.index(stock)]) for w in empty.words]
        lift = visitor.labels[:, indices]/np.sqrt(20)
        for layer in s.layers:
            np.testing.assert_allclose(s._generator(layer) @ lift,
                                       lift @ empty._generator(layer), atol=1e-14)
        # A dense seven-site replay. Price an arbitrary phase on each fresh
        # copy, without using the 140-column sign or interval implementation.
        ops = [empty._generator(layer) for layer in empty.layers]
        period = np.eye(7)
        price = np.zeros((7, 7), complex)
        for op in ops:
            price += period.conj().T @ op @ period/3
            period = expm(-1j*op) @ period
        _, vectors = np.linalg.eig(period)
        bills = np.diag(vectors.conj().T @ price @ vectors).real
        v = vectors[:, bills.argmin()]
        row = (audit["outer"][stock] if parent == 2 else
               audit["lower" if stock == 5 else "colour"])
        assert abs(bills.min()-row["first"]) < 1e-12
        rates[stock] = np.asarray(row["recoil"])
        theta = np.random.default_rng(550+parent).normal(size=7)
        twist = np.exp(1j*theta[indices])
        delta = 0.
        for op in ops:
            for phase in (twist, twist.conj()):
                y = v*phase
                delta += (np.vdot(y, op @ y)-np.vdot(v, op @ v)).real/6
            v = expm(-1j*op) @ v
        expected = sum(rate*(1-np.cos(theta[layout.index(a)]-theta[layout.index(b)]))
                       for (a, b), rate in zip(row["edges"], row["recoil"], strict=True))
        assert abs(delta-expected) < 1e-12
    bounds = audit["recoil"][parent]
    assert sorted(rates[1]/rates[5])[3] < bounds["at_most"] < bounds["required_above"]
    with pytest.raises(ValueError):
        certificate.recoil_bound(row, row)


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
