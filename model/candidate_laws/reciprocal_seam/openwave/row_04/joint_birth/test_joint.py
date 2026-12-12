"""Alternative calculations in seam variables and with the exact coherent norm."""

import copy
import json

import numpy as np
import pytest

from . import acquire, outside, read


def doc(name):
    return json.loads((read.HERE / (name + ".json")).read_text())


def test_acquisition_and_field_marginals():
    d = doc("readings")
    assert d == acquire.run(False)
    assert read.compare(d) == doc("comparison")
    for n, r in d["banks"]["ordinary"].items():
        for control in ("marked", "shuffled"):
            other = d["banks"][control][n]
            for key in ("p1", "mean", "square"):
                assert r[key] == other[key]
        assert r["blank"] == d["banks"]["shuffled"][n]["blank"]
        assert r["stay_square"] == d["banks"]["marked"][n]["stay_square"]
    b = doc("comparison")["bounds"]
    assert sum(lo > 0 for lo, hi in b["ordinary"].values()) == 11
    assert all(hi < 0 for name in ("marked", "shuffled") for lo, hi in b[name].values())
    assert b["ordinary"]["7"][1] < 0 < b["ordinary"]["8"][0]
    assert b["ordinary"]["150"][1] < 0


def test_seam_updates():
    data = doc("readings")
    f, _ = acquire.preparation.complete()
    j = f.edges.index((1, 3))
    h = f.edges.index((54, 55))
    e = np.eye(len(f.edges))[j] * 3
    flux = np.zeros(len(f.area))
    E = [e.copy()]
    for _ in range(152):
        flux -= f.c.T @ e / 3
        e = e + f.c @ (flux / f.area) / 3
        E.append(e.copy())
    for t, row in data["banks"]["ordinary"].items():
        n = int(t)
        if n > 151:
            continue
        centre = (E[n - 1][h] + E[n + 1][h]) / 2
        np.testing.assert_allclose(
            np.array(row["mean"]) * 2,
            [E[n - 1][h], E[n + 1][h], centre, 1.4 * E[n][h] - centre],
            atol=2e-11,
            rtol=0,
        )


def test_full_test():
    r = doc("array")
    assert r == outside.simulate()
    d = doc("readings")
    summary = doc("comparison")
    result = outside.assess(r, d, summary)
    assert result == doc("outside")
    f, _ = acquire.preparation.complete()
    alpha = 3 * f.write[:, f.edges.index((1, 3))]
    for n, value in result["lower"].items():
        z = float(np.vdot(alpha, 2 * (1 - (f.phase ** int(n)).real) * alpha).real)
        assert 0.00244 < value < z * np.exp(-z) / 4 < value + 1.1e-6
    for pairs in r["signs"].values():
        for branch in pairs:
            for v in branch:
                v[:] = [0, 0]
    assert max(outside.assess(r, d, summary)["lower"].values()) < 0
    r["stay_products"][0] += 10**10
    with pytest.raises(ValueError):
        outside.assess(r, d, summary)


def test_changed_instrument():
    d = doc("readings")
    d["scale"] = 1 / 81
    with pytest.raises(ValueError):
        read.compare(d)
    response = copy.deepcopy(
        json.loads(outside.INPUT.read_bytes())["calibration"]["differences"]
    )
    response[0][0][0] = "1"
    with pytest.raises(AssertionError):
        outside.certify(response)
