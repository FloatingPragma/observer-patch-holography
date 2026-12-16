"""Two measured stars, independent gains, and a propagating control."""

import json

import numpy as np
import pytest

from . import registered_ratio as r


def test_routes_and_calibration():
    d = json.loads(r.faces.OUT.read_text())
    for home, row in (
        ("A", [(3, 11), (6, 4), (5, 7)]),
        ("E", [(8, 10), (6, 14), (9, 7)]),
    ):
        assert [r.opposite(d, home, x) for x in r.PANELS[home]] == row
        for i, j in row:
            assert not {h for h, k in d["apertures"][i]} & {
                h for h, k in d["apertures"][j]
            }
            assert all(abs(m[i][j]) < 1e-14 for m in d["first_four"][:2])
            assert d["first_four"][2][i][j] > 0.017
        for panel in "PQ":
            ls = r.lengths(panel, home, d)
            np.testing.assert_allclose(
                ls["projected"] ** 2, [0.3, 0.8, 1.5], atol=1e-14, rtol=0
            )
            np.testing.assert_allclose(
                ls["full"] ** 2, [0.5, 1, 1.5], atol=1e-14, rtol=0
            )


def test_held_and_filters():
    data = json.loads(r.faces.OUT.read_text())
    old = json.loads(r.OUT.read_text())
    new = r.report()
    assert old["lag_sha256"] == new["lag_sha256"] == r.faces.SIGNAL
    assert old["pilot_extract_sha256"] == new["pilot_extract_sha256"]
    i, j = np.indices((15, 15))

    def filter_pair(a, z):
        # Endpoint-dependent delays and gains, plus a static pair amplitude.
        return a * (1 + i + j**2) * (1 + i * z) * z ** (j % 4 + i % 3)

    for home, held in [("E", 4.02111084), ("A", 3.97200100)]:
        ob = new["panels"][home]
        saved = old["panels"][home]
        y = np.asarray(ob["scores_and_error"])
        assert abs(y[1, 0] - held) < 1e-8
        assert y[:, 1].max() < 0.0017
        assert list(map(list, ob["pairs"])) == saved["pairs"]
        np.testing.assert_allclose(y, saved["scores_and_error"], atol=1e-12, rtol=0)
        for k in ("ratio", "ratio_bounds"):
            np.testing.assert_allclose(ob[k], saved[k], atol=1e-12, rtol=0)
        for name, prediction in ob["predictions"].items():
            assert prediction["residual"] > 0.22
            assert prediction["error_bound"] < 0.00308
            for k, v in prediction.items():
                assert abs(saved["predictions"][name][k] - v) < 1e-12
            # On a calibrated exponential transfer the two candidate
            # length triples make distinguishable middle predictions.
            x = np.zeros_like(i, dtype=float)
            for pair, length in zip(
                ob["pairs"], r.lengths("Q", home, data)[name], strict=True
            ):
                x[pair] = x[pair[::-1]] = length
            known = [filter_pair(z ** (2 * x + (i != j)), z) for z in r.Z]
            p = r.panel(home, data, known)["predictions"]
            assert abs(p[name]["residual"]) < 1e-12
            assert max(abs(w["residual"]) for w in p.values()) > 0.05
        matrices = [filter_pair(r.faces.transform(z), z) for z in r.Z]
        yh = np.asarray(r.panel(home, data, matrices)["scores_and_error"])
        np.testing.assert_allclose(yh[:, 0], y[:, 0], atol=1e-12, rtol=0)
    e, a = (new["panels"][h]["ratio_bounds"] for h in "EA")
    assert -0.594 < e[0] < e[1] < -0.550
    assert -0.765 < a[0] < a[1] < -0.702
    with pytest.raises(ValueError):
        r.score((8, 10), [r.faces.transform(z) for z in r.Z], eps=0.1)
