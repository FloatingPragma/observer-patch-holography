"""Check the signed-chord reconstruction and its falsifying controls."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import six_cuts as cuts

DATA = json.loads(Path(cuts.__file__).with_suffix(".json").read_bytes())
ETA = np.diag([-1.0, 1.0, 1.0, 1.0])


def chord(panel):
    w = np.array(panel["real_upper_triangle"])
    d = np.zeros((8, 8))
    i, j = np.triu_indices(8, 1)
    d[i, j] = d[j, i] = 1 / w
    return d


def compare(a, b):
    if isinstance(a, dict):
        assert set(a) == set(b)
        for k, v in a.items():
            compare(v, b[k])
    elif isinstance(a, list):
        for v, w in zip(a, b, strict=True):
            compare(v, w)
    elif isinstance(a, float):
        assert abs(a - b) < 2e-9
    else:
        assert a == b


def test_receipt():
    compare(DATA, cuts.clean(cuts.make()))


def exact(directions, gain):
    t = directions[:, None] - directions
    return np.einsum("ijk,kl,ijl->ij", t, ETA, t) / np.outer(gain, gain)


@pytest.mark.parametrize(
    "a,b,c",
    [
        (0, [1, 0, 0, 0], 0),
        (1, [0, 0, 0, 0], 0),
        (1, [0, 0.8, 0.1, 0], 0),
        (1, [0.6, 0.2, 0, 0.1], 0.22),
    ],
)
def test_gain_signs(a, b, c):
    x = cuts.settings()
    b = np.asarray(b)
    h = a + x @ b + c * np.sum((x @ ETA) * x, axis=1)
    d = exact(x, h)
    six = d[np.ix_(cuts.SIX, cuts.SIX)]
    k, _, _ = cuts.curvature(six)
    assert abs(k - (4 * a * c - b @ ETA @ b)) < 2e-12
    assert np.max(abs(d[:, cuts.SIX] @ np.linalg.solve(six, np.ones(6)) - 1)) < 1e-12
    if k > 1e-8:
        r = cuts.infer(d)
        assert max(f["largest_gram_residual"] for f in r["frames"]) < 1e-12
    else:
        with pytest.raises(ValueError):
            cuts.infer(d)


def test_time_alone_cannot_fill_frame():
    x = cuts.settings()
    x[:, 1:] = 0
    with pytest.raises(ValueError):
        cuts.curvature(exact(x, x[:, 0])[:6, :6])


@pytest.mark.parametrize("field", ["0", "-1"])
def test_two_frames_and_excluded_pairs(field):
    panel = DATA["panels"][field]
    d = chord(panel)
    r = cuts.infer(d)
    assert abs(r["curvature"] - 1) < 0.0001
    six = d[np.ix_(cuts.SIX, cuts.SIX)]
    assert sum(np.linalg.eigvalsh(six) > 0) == 2
    # Any one-time de Sitter embedding at lower positive curvature needs
    # another spatial direction. Higher curvature needs another time.
    for ratio, inertia in [(-1, (2, 4)), (0.5, (5, 1)), (1, (4, 1)), (2, (4, 2))]:
        eig = np.linalg.eigvalsh(1 - ratio * r["curvature"] * six / 2)
        assert (sum(eig > 1e-10), sum(eig < -1e-10)) == inertia
    flat = (six[0, 1:] + six[1:, 0, None] - six[1:, 1:]) / 2
    eig = np.linalg.eigvalsh(flat)
    assert (sum(eig > 1e-10), sum(eig < -1e-10)) == (4, 1)
    assert abs(panel["unity_trigger_curvature"]) < 0.001
    assert abs(panel["mismatched_bearing_chord"] - d[5, 6]) > 0.01
    assert np.max(abs(r["closure_error"])) < 0.00003
    assert (
        min(f["largest_gram_residual"] for f in panel["changed_gain"]["frames"]) > 0.004
    )
    for base, f in zip(cuts.BASES, r["frames"], strict=True):
        # Change only the withheld reading and require the forecast to stay fixed.
        blind = d.copy()
        blind[5, 6] = blind[6, 5] = panel["mismatched_bearing_chord"]
        alt = cuts.infer(blind)["frames"][cuts.BASES.index(base)]
        assert alt["held_chord_prediction"] == f["held_chord_prediction"]
        assert alt["largest_gram_residual"] > 0.005
        assert f["largest_gram_residual"] < 0.00002
        # Signed embedding of the five anchors, then solve for each extra cut.
        g = 1 - r["curvature"] * d / 2
        eig, v = np.linalg.eigh(g[np.ix_(base, base)])
        assert eig[0] < 0 < eig[1]
        co = v * np.sqrt(abs(eig))
        met = np.diag(np.sign(eig))
        points = np.linalg.solve(co @ met, g[base, :]).T
        assert np.max(abs(points @ met @ points.T - g)) < 0.00002
        assert np.max(abs(points[base] - co)) < 1e-12
        l, m, squares = cuts.chart(points @ met @ points.T)
        assert np.all(np.diff(m) > 0)
        assert np.max(abs(l - g)) < 0.000021
        assert np.min((l - np.eye(8))[np.triu_indices(8, 1)]) > 1.007
        x = cuts.settings() / 0.15
        assert abs(m - x[:, 0]).max() < 0.00054
        assert (
            abs(squares - np.sum((x[:, None, 1:] - x[:, 1:]) ** 2, axis=2)).max()
            < 0.00032
        )
        gram = (squares[:, 0, None] + squares[:, 0] - squares) / 2
        eig = np.linalg.eigvalsh(gram)
        assert max(abs(eig[:-3])) < 1e-11 and eig[-3] > 0.11


def test_perturbed_chord_bounds():
    rng = np.random.default_rng(107)
    d = chord(DATA["panels"]["0"])
    p = cuts.infer(d)
    for _ in range(30):
        u = np.triu(rng.uniform(-cuts.ERR, cuts.ERR, d.shape), 1)
        q = cuts.infer(d + (u + u.T))
        assert abs(q["curvature"] - p["curvature"]) <= p["curvature_uncertainty"]
        for f, g in zip(p["frames"], q["frames"], strict=True):
            assert (
                abs(g["largest_gram_residual"] - f["largest_gram_residual"])
                <= f["gram_residual_uncertainty"]
            )
