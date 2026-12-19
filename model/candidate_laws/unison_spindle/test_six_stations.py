"""Checks of the actual transfer, masked comparison, depth and timing."""

import json
import numpy as np
from scipy.stats import chi2
from . import six_moments as m, six_ranges as fit, six_stations as st
from . import six_times as t, six_timing as clock


def read(name):
    return json.loads((st.HERE / f"six_{name}.json").read_bytes())


def test_signed_return_and_independent_controls():
    # Choose the strongest observed example for a numerical audit, not selection.
    path = st.HERE / "clock_replica"
    key = "L2-113093"
    row = json.loads((path / "manifest.json").read_bytes())[key]
    info, tape, _ = st.clock_trial.read(path, key, row)
    first = tape["lo"][0] - tape["hi"][0]
    p = st.settings(info, first, False)
    assert clock.replay(info, first, p) < 2.0e-4
    y = tape["rate"]
    masked = y.copy()
    masked[:, p["faces"][4:, 1:].ravel()] = np.nan
    out = st.panel(p, masked, "out", False)
    assert out == st.panel(p, y, "out", False)
    assert np.isfinite(out["y"]).all()
    assert np.isnan(st.panel(p, masked, "return", True)["y"]).all()
    original = read("stations")["records"][key]
    for kind in ("out", "return"):
        target = st.panel(p, y, kind, True)
        np.testing.assert_allclose(target["y"], original["held"][kind]["y"], atol=2.0e-4)
    check = st.target(p, y)
    for label, value in clock.timing(p, y).items():
        stats = check[label]["through_partner"]
        np.testing.assert_allclose(value["log_ratio"][-1], stats["dot"] - 0.5 * stats["info"])
        np.testing.assert_allclose(value["information"][-1], stats["info"])
        assert value["information"][0] < 1.0e-15
    times = m.moments(p, y, st.TEST)
    np.testing.assert_allclose(times["values"], read("moments")[key]["held"]["values"], atol=0.01)


def test_masked_geometry_and_independent_chart():
    a = read("stations")
    answer = read("ranges")
    r = {k: v for k, v in a["records"].items() if "out" in v}
    assert len(a["records"]) == 12 and len(r) == 9 and len(answer["checks"]) == 6
    train = [v for v in r.values() if v["group"] == "fit"]
    assert len(train) == 3
    for mode in ("arc", "chord"):
        cal = {kind: fit.calibrate(train, kind, mode) for kind in ("out", "return")}
        assert cal["out"]["resolved"] and not cal["return"]["resolved"]
        assert not any(x["anchor"]["certified"] for x in answer[mode]["by_sphere"].values())
        for key, x in answer[mode]["by_sphere"].items():
            for model in ("space", "plane"):
                u, v = [np.asarray(x[model][k]) for k in ("origin0", "origin319")]
                np.testing.assert_allclose(u - u[5], v, atol=1.0e-12)
                np.testing.assert_allclose(np.linalg.norm(v[4]), x["lengths"][model])
            # Only the angle comparison is allowed to change with this argument.
            if key == answer["checks"][0]:
                pred = fit.predict(r[key]["out"], cal, 0.0)
                assert pred["lengths"]["surface"] == 0.0
                assert abs(pred["space"]["loss"] - x["space"]["loss"]) < 0.1
    for k in (26, 32):
        stats = fit.paths([r[n] for n in answer["checks"]], k)
        assert stats["early"]["ideal_accuracy"] < 0.504
        assert stats["through_partner"]["ideal_accuracy"] > 0.89


def test_known_distances_and_held_probe():
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [2, 2, 1]], float)
    d = np.linalg.norm(points[fit.LEFT] - points[fit.RIGHT], axis=1)
    cal = dict(slope=1.0, offset=3.0, cov=np.zeros((2, 2)), resolved=True)
    V = np.eye(14) * 1.0e-8
    assert fit.diagnosis(3 - d, V, cal)["certified"]
    np.testing.assert_allclose(fit.embed(3 - d, V, cal, 3)["length"], np.sqrt(3), atol=1.0e-5)
    points[:, 2] = 0.0
    planar = np.linalg.norm(points[fit.LEFT] - points[fit.RIGHT], axis=1)
    assert not fit.diagnosis(3 - planar, V, cal)["certified"]


def test_moment_prediction_and_gain_control():
    data = read("moments")
    final = read("times")
    cal = t.train_model([r for r in data.values() if r["group"] == "fit"])
    assert cal["improvement"] < 1.0
    for key, pred in final["checks"].items():
        h = t.observations(data[key]["held"])
        a, b, V, C, W = h
        np.testing.assert_allclose(V, 48 * np.eye(2), atol=1.0e-9)
        np.testing.assert_allclose(C, 0, atol=1.0e-9)
        np.testing.assert_allclose(W, 4092 * np.eye(2), atol=1.0e-8)
        assert t.intervals(h) == [[[1.0, 32.0]], [[1.0, 32.0]]]
        for lag, score in enumerate(pred["held_window"], 1):
            x = lag - 16.5
            np.testing.assert_allclose(score, np.sum((b - x * a) ** 2) / (4092 + 48 * x * x))
        for model in ("space", "plane"):
            assert pred[model]["in_window"]
    assert max(final["common_lag_chi2"]) < chi2.ppf(0.95, 8)
    # Synthetic meter check only. A box of height 3 lasts from 17 to 32.
    # Its known centroid is 24.5. Preserve the real detector noise budget.
    pulse = np.array([3.0 * (n > 16) for n in m.T])
    positive = (np.full(2, pulse.sum()), np.full(2, pulse @ (m.T - 16.5)), V, C, W)
    for pieces in t.intervals(positive):
        assert len(pieces) == 1
        lo, hi = pieces[0]
        assert 16.5 < lo < 24.5 < hi < 32.0
    assert t.loss(positive, 24.5)[0] == 0.0


def test_derivative_and_variance_with_reused_readings():
    panel = t.observations(read("moments")["L2-6093"]["other"], True)
    a, b, V, C, W = panel
    times = np.linspace(11, 30, len(a))
    v, g = t.loss(panel, times)
    for delta in np.eye(len(a)):
        fd = (
            t.loss(panel, times + 1.0e-5 * delta)[0] - t.loss(panel, times - 1.0e-5 * delta)[0]
        ) / 2.0e-5
        np.testing.assert_allclose(fd, g @ delta, atol=1.0e-6)
    full = np.block([[V, C], [C.T, W]])
    H = np.hstack([np.diag(16.5 - times), np.eye(len(a))])
    y = H @ np.r_[a, b]
    np.testing.assert_allclose(v, y @ np.linalg.solve(H @ full @ H.T, y))
