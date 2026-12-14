import json
from math import pi, tan

import numpy as np
from scipy.linalg import eigh

from . import echo_sky as es


def test_comparison_and_errors():
    ref = json.loads(es.OUT.read_bytes())
    assert es.read() == ref
    assert ref["detector_degrees"] == [30, 30, 60]
    # Robustness to errors on the SIX UNIT directions in a common orientation.
    eps = 1e-6
    assert ref["least_cubic"] > 105 * eps
    aperture_error = 0.0044 + 0.000055
    assert tan(pi / 6 + aperture_error) / tan(pi / 6 - aperture_error) < 1.03
    lo, hi = ref["sites"]["centroid"]["one_way_scale_bracket"]
    assert lo > 3.89 and hi < 3.75
    d = np.array(ref["sites"]["send"]["distances"])
    assert np.all(2 * 4.42 * (d - 3 * eps) > es.BIN - 1)
    assert np.all(2 * 4.42 * (d + 3 * eps) < es.BIN)


def test_unscaled_modes_and_independent_cosine_law():
    # Solve with the area matrix on the right, then discard all axis choices.
    chart, *_ = es.echo.sphere_input.build(False)
    c = np.zeros((len(chart.seams), chart.faces))
    for j, edge in enumerate(chart.curl):
        for k, s in edge.items():
            c[k, j] = s
    areas = np.diag(np.array(chart.areas, float))
    vals, vecs = eigh(c.T @ c, areas, subset_by_index=[0, 4])
    assert abs(vals[0]) < 1e-10 and vals[1] > 0.10 and vals[4] - vals[3] > 0.17
    ref = json.loads(es.OUT.read_bytes())
    r = es.unit(vecs[ref["aperture"], 1:4])
    t = es.unit(vecs[ref["targets"], 1:4])
    for name, x in [("centroid", es.unit(r.sum(0))), ("send", r[1])]:
        data = ref["sites"][name]
        dist = np.arccos(t @ x)
        np.testing.assert_allclose(dist, data["distances"], atol=1e-9, rtol=0)
        sep = []
        for i, j in [(0, 1), (1, 2), (0, 2)]:
            cos = (t[i] @ t[j] - np.cos(dist[i]) * np.cos(dist[j])) / (
                np.sin(dist[i]) * np.sin(dist[j])
            )
            sep.append(np.degrees(np.arccos(cos)))
        np.testing.assert_allclose(sep, data["degrees"], atol=1e-6, rtol=0)
    # Unknown common orientation and an adversarial location inside the aperture.
    weights = np.array([0.1, 0.7, 0.2])
    x = es.unit(weights @ r)
    v = t - np.outer(t @ x, x)
    ang = es.angles(v)
    n, d = es.angular_coefficients(r, *t[:2])
    m, e = es.angular_coefficients(r, *t[1:])
    poly = es.cyclic(abs(n), e) - 1.5 * es.cyclic(abs(m), d)
    assert poly.min() > 2e-4
    lower = (weights @ d @ weights) * (weights @ abs(m))
    ratio = 1.5 + np.einsum("ijk,i,j,k", poly, weights, weights, weights) / (3 * lower)
    assert abs(ratio - tan(np.radians(ang[0])) / tan(np.radians(ang[1]))) < 1e-10
    result = es.compare(r[:, ::-1], t[:, ::-1])
    assert result["sites"] == ref["sites"]
