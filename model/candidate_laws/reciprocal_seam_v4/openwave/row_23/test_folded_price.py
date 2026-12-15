"""Independent reads of the phase gradients and the chart obstruction."""

import json
import numpy as np

from . import folded_price as f

DATA = json.loads(f.OUT.read_bytes())
X = np.array(DATA["xyz"]).reshape(6, 2, 3)


def test_replay():
    fresh = f.read()
    for new, saved in zip(fresh.pop("cases"), DATA["cases"], strict=True):
        for group in ("rates", "prices"):
            readings = new.pop(group)
            assert readings.keys() == saved[group].keys()
            for key, value in readings.items():
                np.testing.assert_allclose(value, saved[group][key], atol=2e-12, rtol=0)
        assert new == {k: saved[k] for k in ("bias", "parity", "added")}
    assert fresh == {k: v for k, v in DATA.items() if k != "cases"}
    assert (
        DATA["survey_sha256"]
        == json.loads(f.slab.OUT.read_bytes())[3]["archive_sha256"]
    )


def test_held_and_controls():
    # Infer the rank contrast from measured pitch changes, with no absolute pitch.
    launch = json.loads(f.k.OUT.read_bytes())["cases"][0]["launches"][0]

    def ratio(n):
        z = []
        for a, b, x, y in launch["reports"][n][:2]:
            assert abs(a - b) < 1e-12 and a > 0.0015
            z.append(1 - x / a + 1j * (1 - y / a))
        return z[0] / z[1]

    w = np.angle(ratio(0) / ratio(1))
    assert abs(w - 1 / 3) < 1e-13
    for row in DATA["cases"]:
        p = row["prices"]
        measured = {}
        for labels, rates in row["rates"].items():
            i, j, k, last = labels
            lower = int(j)
            upper = int(k)
            predicted = (upper - lower) * w
            if row["added"] and lower <= 3 < upper:
                predicted += 18 / 216
            assert min(np.array(rates)[:, :2].flat) > 0.125
            gap = p[i + last] + p[j + k]
            measured[labels] = f.contrast(*rates[:2])
            assert abs(p[i + j] + p[k + last] - gap - predicted) < 5e-12
            assert abs(p[i + k] + p[j + last] - gap) < 5e-12
            assert abs(measured[labels] - predicted) < 1e-10
            assert abs(f.contrast(*rates[2:])) < 1e-10
        assert abs(measured["0145"] - measured["0134"] - measured["0345"]) < 1e-10
        assert abs(measured["0134"] - measured["0125"] - measured["0235"]) < 1e-10
    assert 2 * np.arcsin(2 * np.sqrt(2) * 1e-4 / 0.125) < 0.0046
    assert 4 * np.arcsin(2 * np.sqrt(2) * 1e-6 / 0.0015) < 0.0076


def test_spatial_transfer():
    # One vector for both home choices on the same unwrapped branch.
    e, o = np.diff(X[1:5], axis=0).transpose(1, 0, 2)
    m = np.vstack((e, o))
    y = np.ones(6) / 3
    k = np.linalg.solve(e, y[:3])
    np.testing.assert_allclose(o @ k, [0.194501, 0.017225, 0.483035], atol=1e-6)
    s = np.linalg.svd(m, compute_uv=False)
    assert min(s) > 0.0335
    residual = y - m @ np.linalg.lstsq(m, y, rcond=None)[0]
    assert np.linalg.norm(residual) > 0.2009
    # Perturb each holder by <=.0002 in Euclidean norm.
    dm = np.sqrt(6) * 0.0004
    dk = (np.linalg.norm(y) + np.sqrt(6) * 0.06) / (min(s) - dm)
    assert dk < 30 and dm * dk + np.sqrt(6) * 0.06 < 0.2009


def test_radial_orders():
    # Each squared distance difference is u^T D u for u=(1-t,t).
    def gram(pair):
        i, j = map(int, pair)
        a = X[i] - X[j]
        return a @ a.T

    for a, b in [("04", "01"), ("13", "34"), ("03", "05"), ("45", "34")]:
        assert (gram(a) - gram(b)).min() > 2.13
    assert np.max(np.linalg.norm(X[:, None] - X, axis=-1)) < 5
