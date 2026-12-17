"""Reproduce the four-station release and independently check its response."""

import math

import networkx as nx
import numpy as np

from . import junction as j
from .registration import eigenframe, source
from .test_motion import same, saved


def test_registration_and_exterior():
    _, g, links, _ = source(3)
    info = j.registration()
    same(info, saved("junction")["registration"])
    for i in j.LEAVES:
        reduced = nx.restricted_view(g, [], [(j.HUB, i), (i, j.HUB)])
        assert not nx.has_path(reduced, j.HUB, i)
        assert links[j.HUB, i][1] == links[i, j.HUB][1]
    for origin in j.SITES:
        s, _ = j.apparatus(origin)
        fields = j.EXTERIOR | dict(zip(s.edges, s.fluxes[0], strict=True))
        assert all(g.has_edge(*e) for e in fields)
        q = {
            h: sum(fields.get((h, k), 0) - fields.get((k, h), 0) for k in g[h])
            for h in g
        }
        assert {h: a for h, a in q.items() if a} == {
            origin: 1,
            1048: 1,
            1051: 1,
            1054: -3,
        }


def test_two_pilot_frames_and_replay():
    data = saved("junction")
    same(j.run(), data)
    a = j.decode(data)
    same(a, data["analysis"])
    d = np.array(a["displacements"])
    f = eigenframe()
    c = 1 / math.sqrt(5)
    x = (1 + c) / 2
    expected = [[x, -x, 0], [-x, 1, -c], [0, -c, 1]]
    np.testing.assert_allclose(d @ d.T, expected, atol=1e-12, rtol=0)
    assert abs(np.linalg.det(d @ d.T) - (1 - c) / 10) < 1e-12
    assert min(a["least_raw_singular"]) > 0.126
    assert a["largest_prediction_or_frame_error"] < 1e-11
    assert a["velocity_singular"][-1] > 0.000058
    # The central reports alone have only two axes.
    mouths = np.array(data["registration"]["mouths"])
    assert np.linalg.matrix_rank(f[mouths[:, 0]], tol=1e-10) == 2
    steps = (f[mouths[:, 0]] - f[mouths[:, 1]]) / 2
    np.testing.assert_allclose(steps @ steps.T, expected, atol=1e-12, rtol=0)


def calculated_response(e):
    # Half-detuning e=1/216. Setting it to zero suppresses electric phases.
    g = math.pi / 4
    w = math.hypot(g, e)
    p = (g * math.sin(w) / w) ** 2
    phi = math.atan(e * math.tan(w) / w)
    angle = np.array([-2 * phi, phi - g + 3 * e, 2 * phi - 2 * g + 4 * e])
    h = p * np.sqrt(1 - p) ** np.arange(3) * np.cos(angle)
    return p, np.diag(h) @ np.array([[1, -p, -p * (1 - p)], [0, 1, -p], [0, 0, 1]])


def test_three_motion_responses_and_controls():
    saved_run = saved("junction")
    data = saved_run["trials"]
    p, response = calculated_response(1 / 216)
    np.testing.assert_allclose(data["isolated_switch"], p, atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        saved_run["analysis"]["leaf_response"], response, atol=1e-12, rtol=0
    )
    single = np.array(data["single"])
    expected = [(1 - p) ** 3, p, p * (1 - p), p * (1 - p) ** 2]
    np.testing.assert_allclose(single[0, 1, :4], expected, atol=1e-12, rtol=0)
    _, control = calculated_response(0)
    assert np.linalg.matrix_rank(control, tol=1e-12) == 2
    assert np.linalg.svd(response, compute_uv=False)[-1] > 0.006
    balanced = np.array(data["balanced_pairs"])
    for k, (pos, neg) in enumerate(balanced, 1):
        np.testing.assert_allclose(pos[0], neg[0], atol=1e-13, rtol=0)
        # Mark the location before release and discard its outcome.
        marked = pos[0, :4] @ single[:, 1, :]
        np.testing.assert_allclose(
            marked, neg[0, :4] @ single[:, 1, :], atol=1e-13, rtol=0
        )
        np.testing.assert_allclose((pos[1] + neg[1]) / 2, marked, atol=1e-13, rtol=0)
        assert (pos[1, k] - neg[1, k]) / 2 > 0.007
    np.testing.assert_allclose(
        data["mixtures"][-2]["read"][1][:4], 0.25, atol=1e-13, rtol=0
    )
    for trial in data["mixtures"]:
        x = np.array(trial["read"])
        np.testing.assert_allclose(
            x[:, 1:4] + x[:, 4:], [[1, 0, 0]] * 2, atol=1e-12, rtol=0
        )


def test_changed_law_without_electric_price(monkeypatch):
    # Counterfactual in this test only. Keep the electric readings and the
    # same switches, remove only the phase they cost on both stages.
    sector = j.Sector

    def zero_price(*args):
        s = sector(*args)
        s.electric.fill(0)
        return s

    monkeypatch.setattr(j, "Sector", zero_price)
    pairs = np.array(j.trials()["balanced_pairs"])
    response = (pairs[:, 0, 1, 1:4] - pairs[:, 1, 1, 1:4]) / 2
    np.testing.assert_allclose(response, calculated_response(0)[1], atol=1e-12, rtol=0)
    assert np.linalg.matrix_rank(response, tol=1e-12) == 2


def test_predict_other_four_mixtures_from_measured_corners():
    cases = saved("junction")["trials"]["mixtures"][:8]
    # First three columns are supplied settings, one bias. Fit on the four
    # corners of even parity. Forecast the remaining four presence readings.
    t = np.array([case["knobs"] for case in cases])
    x = np.column_stack([np.ones(len(t)), t])
    y = np.array([case["read"][1][1:4] for case in cases])
    train = t.prod(axis=1) == 1
    weights = np.linalg.solve(x[train], y[train])
    np.testing.assert_allclose(x[~train] @ weights, y[~train], atol=1e-12, rtol=0)
    # Across the entire cube this is the best RMS Euclidean residual
    # of any affine plane, even if given all eight targets before fitting.
    centered = y - y.mean(axis=0)
    s = np.linalg.svd(centered, compute_uv=False) / math.sqrt(len(t))
    assert s[-1] > 0.00075
    # Three changes of electrical reading provide an equally good code.
    field = np.array([case["read"][1][4:] for case in cases])
    np.testing.assert_allclose(
        y + field, np.tile([1, 0, 0], (8, 1)), atol=1e-12, rtol=0
    )
