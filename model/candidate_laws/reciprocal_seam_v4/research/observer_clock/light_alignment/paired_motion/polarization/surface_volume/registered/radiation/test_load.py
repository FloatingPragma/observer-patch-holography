"""Tests of a persistent, electrically active delivery and soft field modes."""

from fractions import Fraction as F

import numpy as np
import pytest

from . import exterior, hold, load, read


@pytest.fixture(scope="module")
def bank():
    return read.apparatus()[:2]


@pytest.mark.parametrize("rim", hold.RIMS)
def test_modal_history_and_static_cost(bank, rim):
    sources = load.solve(*bank, rim)
    c, j, area = load.completion(*bank, rim)
    bounds = exterior.certify(*bank)
    for key, sign in read.LOAD.items():
        charge = j @ sign
        # Independently solve the least squares projection, without area scaling.
        dual = np.linalg.lstsq(c.T, charge, rcond=1e-12)[0]
        static = np.linalg.norm(charge-c.T @ dual)**2/12
        source = sources[key]
        lo, hi = bounds[key]["static"]
        assert float(lo)-1e-12 <= static <= float(hi)+1e-12
        assert abs(source.static-static) < 1e-12
        assert abs(source.works()["centred"]-sum(abs(q) for q in sign)/12) < 1e-12
        records = load.history(*bank, key)
        electric = 3*charge
        flux = np.zeros(len(area))
        accum = 0.
        for n, row in enumerate(records, 1):
            np.testing.assert_allclose(electric @ j, np.array(row, float), rtol=0, atol=1e-12)
            accum -= electric @ charge/36
            assert abs(np.angle(source.phase(n))-accum) < 1e-12
            flux -= (c @ electric)/3
            electric += c.T @ (flux/area)/3


def test_cost_not_fixed_by_short_means(bank):
    a, b = [load.solve(*bank, rim) for rim in ("double", "collar")]
    for name in read.LOAD:
        assert abs(a[name].static-b[name].static) > 1e-5
        assert abs(abs(a[name].phase(4))-abs(b[name].phase(4))) > 1e-9
        assert abs(np.angle(a[name].phase(4)/b[name].phase(4))) < 1e-12


def test_stencil_calibration_and_held_records():
    result = hold.run()
    for model in result["models"].values():
        assert len(model["homes"]) == 2
        for home in model["homes"].values():
            assert home["price"][0] < 1/108 < home["price"][1]
            for first in home["first"].values():
                assert abs(first["energy"]-.02774907) < first["radius"] < .00000106
                assert first["raw"] > .048
            assert len(home["tests"]) == 4
            for row in home["tests"]:
                assert row["error"] < row["allowance"] < .000040
                assert row["visibility"] > .90
                for work in row["work"]:
                    assert abs(sum(work["charge_work"])-work["target"]) < 1e-13
                    assert abs(sum(work["field_work"])-work["target_field"]
                               -work["return_field"]) < 1e-13


def test_positive_trace_and_finite_path_reduction(bank):
    cert = exterior.certify(*bank)
    for key, bound in zip(read.LOAD, (55, 33, 169), strict=True):
        assert cert[key]["variance"] > F(bound, 1000)
    for n, rim in enumerate(("double", "collar"), 1):
        c, j, area = load.completion(*bank, rim)
        v = .009
        r = c @ j
        direct = r.T @ np.linalg.solve(c @ c.T+np.diag(v*area), r)
        reduced = exterior.response(*bank, n, v)
        for key, sign in read.LOAD.items():
            assert abs(sign @ direct @ sign-reduced[key]) < 1e-12


def test_growing_one_or_all_exits(bank):
    lap, rim, current, area = exterior.network(*bank)
    for grow in (True, False):
        # Put three additional unit faces in series on each long exit.
        nodes = np.repeat(np.arange(len(rim)), rim.astype(int))
        nlong = len(nodes) if grow else 1
        size = len(rim)+len(nodes)+2*nlong
        v = .032
        h = np.eye(size)*v
        h[:len(rim), :len(rim)] = lap+np.diag(v*area)
        i = len(rim)
        for num, node in enumerate(nodes):
            for _ in range(3 if num < nlong else 1):
                h[node, node] += 1
                h[i, i] += 1
                h[node, i] = h[i, node] = -1
                node, i = i, i+1
        loadings = np.pad(current, ((0, size-len(rim)), (0, 0)))
        direct = loadings.T @ np.linalg.solve(h, loadings)
        for key, value in exterior.ended(*bank, 3, v, grow).items():
            s = read.LOAD[key]
            assert abs(s @ direct @ s-value) < 1e-12
    data = exterior.run()
    last = data["comparisons"][-1]
    for key, sign in read.LOAD.items():
        cert = data["exact"][key]
        r = sum(map(abs, sign))-12*float(cert["static"][0])
        root = np.sqrt(last["scale"])
        assert abs((r-last["all"][key])/root-float(cert["variance"])) < .001
        assert 0 < (r-last["one"][key])/root < .001


def test_filter_from_raw_electric_series(bank):
    c, j, area = load.completion(*bank, "collar")
    v = .25
    z = np.exp(-2*np.arcsinh(np.sqrt(v)/6))
    j = j @ np.array([1., -1.])
    e, flux = 3*j, np.zeros(len(area))
    samples = []
    actual = exterior.response(*bank, 2, v)["pair"]
    for step in range(192):
        samples.append(round(float(j @ e/3), 8))
        flux -= (c @ e)/3
        e += c.T @ (flux/area)/3
        if step in (3, 31, 191):
            est = exterior.filtered(samples, 2, z, 1e-8)
            assert abs(est["v"]-v) < 1e-12
            assert abs(est["value"]-actual) < est["radius"]
    assert est["radius"] < 2e-8
    with pytest.raises(ValueError):
        exterior.filtered([], 2, z, 1e-8)
