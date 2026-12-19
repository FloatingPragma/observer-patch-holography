"""Evidence regression and algebraic detector controls, separate from the two surveys."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, toeplitz
from scipy.special import spherical_jn
from scipy.stats import norm

from . import radial

HERE = Path(__file__).parent


def test_stored_intervals():
    report = json.loads((HERE / "radial.json").read_bytes())
    assert report["plan"] == sha256((HERE / "RADIAL_PLAN.md").read_bytes()).hexdigest()
    assert report["alpha"] == radial.ALPHA == 0.01 / 72
    # + favours first, - favours second, . includes zero.
    expected = {
        ("long", 1): ("-+-------", "-.-......"),
        ("long", 8): ("-+-.-----", "-+-...-.."),
        ("short", 1): (".........", "........."),
        ("short", 8): (".........", "........."),
    }
    for key, folder in (("long", "level3"), ("short", "level3_repeat")):
        path = HERE.parent / "circulation" / folder / "manifest.json"
        assert report[key + "_digest"] == sha256(path.read_bytes()).hexdigest()
        n = next(iter(json.loads(path.read_bytes())["cases"].values()))["writes"]
        for h, panel in zip((1, 8), report[key]["panels"], strict=True):
            assert h == panel["h"]
            assert panel["blocks"] == (n - 129) // h
            assert panel["last"] == 128 + h * panel["blocks"] < n
            rows = panel["comparisons"]
            assert [(r["first"], r["second"]) for r in rows] == radial.COMPARISONS
            for detector, target in zip(
                ("magnetic", "electric"), expected[key, h], strict=True
            ):
                gain, width = np.array(
                    [(r[detector]["gain"], r[detector]["width"]) for r in rows]
                ).T
                assert np.all(width > 0)
                verdict = np.select(
                    [gain > width, gain < -width], ["+", "-"], default="."
                )
                assert "".join(verdict) == target


def test_neumann_normalization_and_filters():
    nodes, weights = np.polynomial.legendre.leggauss(100)
    radius = (nodes + 1) / 2
    for ell in (1, 2, 3):
        alpha = radial.roots(ell)
        assert len(alpha) == 8 and np.all(np.diff(alpha) > 0)
        assert alpha[0] ** 2 > ell * (ell + 1)
        np.testing.assert_allclose(spherical_jn(ell, alpha, True), 0, atol=1e-12)
        # Direct integral of the volume measure for a unit angular harmonic.
        basis = spherical_jn(ell, alpha[:, None] * radius)
        gram = (basis * (radius**2 * weights / 2)) @ basis.T
        boundary = spherical_jn(ell, alpha) ** 2
        predicted = boundary * (1 - ell * (ell + 1) / alpha**2) / 2
        np.testing.assert_allclose(gram, np.diag(predicted), atol=1e-13)
        for q in (0, 2):
            masses = boundary / np.diag(gram) / alpha**q
            kernel = radial.covariance("ball", ell, 0.06, 0.03, 0.3, q)
            t = np.arange(24)
            direct = (
                0.3
                * np.exp(-0.03 * t)
                * (np.cos(np.outer(t, 0.06 * alpha)) @ masses)
                / masses.sum()
            )
            np.testing.assert_allclose(kernel, direct, atol=1e-12)
            C = toeplitz(kernel) + np.eye(24)
            assert np.linalg.eigvalsh(C).min() >= 1 - 1e-10
            for h in (1, 8):
                beta = radial.weights(kernel, h)
                # Prediction error is orthogonal to each past observation.
                np.testing.assert_allclose(
                    C[:16, :16] @ beta, C[:16, 16 : 16 + h].sum(1), atol=1e-12
                )


def test_prefix_isolation_and_band_rotations(monkeypatch):
    rng = np.random.default_rng(471)
    bands = [3, 5, 3, 4]
    sd = np.repeat([0.2, 0.3, 0.45, 0.55], bands)
    R = np.diag(sd**2)
    h, y, j = rng.normal(size=(3, 161, 15))
    # Supply a temporally correlated calibration signal for training.
    h[1:] += h[:-1].copy()
    h *= sd
    calls = []
    forecast = radial.forecast

    def observe(models, past):
        calls.append(past.copy())
        return forecast(models, past)

    monkeypatch.setattr(radial, "forecast", observe)
    original = radial.score(y, h, j, R)
    for horizon, past in zip((1, 8), calls, strict=True):
        starts = range(128, len(h) - horizon, horizon)
        expected = np.stack([h[t - 16 : t, 8:] / sd[8:] for t in starts])
        np.testing.assert_allclose(past, expected)
    # Poison every channel except the permitted training rectangle.
    altered = h.copy()
    altered[128:] += 10
    altered[:, 8:] -= 3
    changed = radial.score(3 * y, altered, -j, R)
    assert changed["fits"] == original["fits"]
    for a, b in zip(original["panels"], changed["panels"], strict=True):
        assert a["rules"] == b["rules"] and a["comparisons"] != b["comparisons"]
    # Change the basis independently in each complete graph eigenspace.
    rotation = block_diag(*(np.linalg.qr(rng.normal(size=(n, n)))[0] for n in bands))
    other = radial.score(y @ rotation, h @ rotation, j @ rotation, R)
    for a, b in zip(original["panels"], other["panels"], strict=True):
        for key in a["rules"]:
            np.testing.assert_allclose(a["rules"][key], b["rules"][key], atol=1e-12)
        for u, v in zip(a["comparisons"], b["comparisons"], strict=True):
            for name in ("magnetic", "electric"):
                for k in ("gain", "width"):
                    np.testing.assert_allclose(u[name][k], v[name][k], atol=1e-9)


def test_predictable_and_shared_endpoint_errors():
    rng = np.random.default_rng(617)
    p = rng.normal(size=(200, 7))
    q = -p
    R = np.diag(np.arange(1, 8))
    # Independent opening endpoints, repeated once with the opposite sign.
    D = np.diff(np.eye(len(p) + 1), axis=0)
    delta = p - q
    variance = 12 * np.sum(delta * (D @ D.T @ delta @ R))
    for h in (1, 8):
        result = radial.contrast(p, q, p, q, h, R)
        gain = np.sum(delta**2)
        np.testing.assert_allclose(result["magnetic"]["gain"], gain)
        np.testing.assert_allclose(result["electric"]["gain"], -gain)
        cutoff = np.log(302400)
        width = result["magnetic"]["width"]
        logs = [width * 2.0 ** (-i) - 2 * h * gain * 4.0 ** (-i) for i in range(21)]
        np.testing.assert_allclose(max(logs), cutoff)
        z = result["electric"]["width"] / np.sqrt(variance)
        np.testing.assert_allclose(norm.sf(z), 0.01 / 144)
        assert gain > max(width, result["electric"]["width"])
