"""Check the comparison theorem and re-evaluate every depth witness."""

import json

import numpy as np
import pytest
from scipy.linalg import expm

from . import project, warped as w


@pytest.mark.parametrize("a,b", [(0, 1), (0.75, 1.25), (1, 2)])
def test_layer_controls(a, b):
    # From the regular flat centre move outward through two nonconstant
    # shells. Transport (f, df/dτ) without a Riccati approximation.
    nu = np.array([1.0, 1.994, 7.5, 16.3, 31.9])
    f0 = np.stack((np.ones_like(nu), nu), axis=1)
    lam = nu * (nu + 1)

    def advance(y, c, d):
        return np.array(
            [
                expm(d * np.array([[0, 1], [x, -c]])) @ z
                for x, z in zip(lam, y, strict=True)
            ]
        )

    inside = advance(f0, b, 0.11)
    rim = advance(inside, a, 0.13)
    gain = lam * inside[:, 0] / rim[:, 1]
    assert (gain > w.envelope(nu, a, 0.13)).all()
    assert (gain < w.envelope(nu, b, 0.13)).all()
    assert (np.diff(inside[:, 0] / rim[:, 0]) < 0).all()
    np.testing.assert_allclose(
        w.envelope(nu, 1, 0.13), (nu + 1) * np.exp(-0.13 * nu), rtol=1e-13
    )


def test_two_histories():
    saved = json.loads((w.HERE / "warped.json").read_bytes())
    live = w.report()
    assert live["limits"] == saved["limits"]
    panel = json.loads((w.HERE / "limits.json").read_bytes())
    for label, key in project.KEYS.items():
        data = saved["cases"][key]
        info = (
            w.run.receive(key, 0, w.run.HERE / "phase")[0]
            if label == "phase"
            else w.window.read()[0]
        )
        *_, power, _, nu, _ = project.predictors(info)
        band = 1 + np.searchsorted(project.CUTS, nu)
        # Independent ideal projection. Check using per-mode power rather
        # than the two actual signed inner products at each paired cut.
        groups = live["cases"][key]
        assert groups["error"] < live["margin"]
        for row, repeat in zip(data["bounds"], groups["bounds"], strict=True):
            a, b = row["gamma"]
            for k in ("some_deeper", "some_shallower"):
                v = row[k]
                assert repeat[k]["envelope"] == pytest.approx(v["envelope"], abs=1e-7)
                tested = next(
                    x for x in panel[label]["tests"] if x["bands"] == v["bands"]
                )
                y = np.array(tested["gains"])
                tol = 4 * np.array(tested["se"]) + 1e-7
                weights = []
                for j in v["bands"]:
                    z = power[:, band == j]
                    weights.append(z.sum(1))
                keep = (weights[0] > 1e-12) & (weights[1] > 1e-12)

                def avg(j, c):
                    p = power[keep][:, band == j]
                    x = nu[band == j]
                    h = 0.5 * c + np.sqrt((0.5 * c) ** 2 + x * (x + 1))
                    return p @ (h * np.exp((c - h) * v["depth"])) / p.sum(1)

                i, j = v["bands"]
                if k == "some_deeper":
                    extreme = (avg(j, a) / avg(i, b)).min()
                    bound = (y + tol)[1] / (y - tol)[0]
                    assert extreme > bound + live["margin"]
                else:
                    extreme = (avg(j, b) / avg(i, a)).max()
                    bound = (y - tol)[1] / (y + tol)[0]
                    assert extreme < bound - live["margin"]
                assert extreme == pytest.approx(v["envelope"], abs=1e-7)
                assert bound == pytest.approx(v["measured"], abs=1e-12)
            spread = max(
                0, row["some_deeper"]["depth"] - row["some_shallower"]["depth"]
            )
            assert row["spread"] == pytest.approx(spread, abs=1e-12)
            assert (spread > 0) == (label == "confirm")
