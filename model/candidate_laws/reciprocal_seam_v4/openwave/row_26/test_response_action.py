"""Replay the signed observations with separate Lüders branches and no spectral fit."""

import json
import numpy as np
from . import response_action as a, one_visit


def check(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for k in x:
            check(x[k], y[k])
    elif isinstance(x, str) or isinstance(x, list) and isinstance(x[0], str):
        assert x == y
    else:
        np.testing.assert_allclose(x, y, atol=2e-11, rtol=0)


def test_replay():
    r = a.read()
    check(r, json.loads(a.OUT.read_bytes()))
    for row in r["trials"].values():
        vals = np.asarray(row["directed_singular"])
        assert vals[10] > 0.04 and vals[11] < 1e-12
        pred = row["predicted"]
        assert pred["fit_error"] < 1e-12 and pred["least_gram"] > 0.028
        assert (
            pred["new_directions"][1] > 0.51 and abs(pred["new_directions"][0]) < 1e-12
        )
        p, r0 = pred["held_interior"]
        assert p < -0.1 and r0 > 0.34
        g = np.asarray(row["early"])
        assert np.max(abs(g.sum(axis=2) - g[0].sum(axis=1))) < 1e-12
    g = np.asarray(r["trials"]["uniform"]["early"])
    np.testing.assert_allclose(
        32 * (g[2] - 2 * g[1] @ g[1] + g[0]),
        [[10, -7, -3], [-7, 18, -11], [-3, -11, 14]],
        atol=1e-13,
        rtol=0,
    )
    for key in ["uniform_early_whole", "uniform_early_wait"]:
        h = np.asarray(r[key])
        np.testing.assert_allclose(h[2], 2 * h[1] @ h[1] - h[0], atol=1e-12, rtol=0)
        assert np.max(abs(g[1] - h[1])) >= 0.49


def on_axis(z, site, r):
    x = np.moveaxis(z, site, 0)
    return np.moveaxis(np.tensordot(np.outer(r, r.conj()), x, axes=(1, 0)), 0, site)


def bits(z, j, i, stops):
    # Actual two outcome projections, including both branches of the first.
    # Store probability of equal signs, averaging all twelve rays separately.
    output = np.zeros(len(stops))
    z = z.reshape((3,) * 6 + (-1,))
    for basis in one_visit.bases():
        for ray in basis.T:
            first = on_axis(z, j, ray)
            x = np.stack([first, z - first], axis=-1)
            for n in range(max(stops) + 1):
                if n in stops:
                    yes = on_axis(x, i, ray)
                    output[stops.index(n)] += (
                        np.linalg.norm(yes[..., 0]) ** 2
                        + np.linalg.norm((x - yes)[..., 1]) ** 2
                    ) / 12
                if n != max(stops):
                    for b in [1, 3, 0, 2, 4]:
                        x = (x + 1j * x.swapaxes(b, b + 1)) / (1 + 1j)
    return 2 * output - 1


def test_signed_pair():
    r = json.loads(a.OUT.read_bytes())
    h = np.array(r["ab_signed_means_and_slopes"])
    cases = dict(one_visit.tables())
    stops = [0, 1, 2, 9, 10]
    for j, i in [(0, 5), (3, 2), (1, 0)]:
        base = bits(cases["dephased"], j, i, stops)
        for k, name in enumerate(a.LABELS[1:], 1):
            np.testing.assert_allclose(
                bits(cases[name], j, i, stops) - base,
                h[k, stops, i, j],
                rtol=0,
                atol=1e-12,
            )
    # Every measured sign product is in [-1,1] also on the negative arm.
    for sign in (-1, 1):
        for k in range(1, 5):
            assert np.max(abs(a.arm(h, k, sign / 128))) < 1 + 1e-13
    np.testing.assert_allclose(h[4], -h[3], rtol=0, atol=1e-13)


def test_rank_tolerance():
    # Direct unsymmetrized time-shift matrix. A uniformly bounded error
    # across 15x15 entries changes its smallest retained value by < .034.
    assert 15 * 9 / 4 * 0.001 < 0.034
    r = json.loads(a.OUT.read_bytes())
    for row in r["trials"].values():
        assert row["directed_singular"][10] > 0.04
    # An inverse norm tests the Gram margin at the uniform reference.
    h = np.array(r["ab_signed_means_and_slopes"])
    g = a.moments(h[0])
    m, j = a.chart_matrices(g, 4)
    assert abs(np.linalg.inv(m)).sum(axis=1).max() < 50
    assert 11 * (9 / 4) * 0.0008 * 50 < 1
    assert np.min(np.linalg.eigvalsh(m - j)) > -1e-12
    assert np.min(np.linalg.eigvalsh(m + j)) > 0
