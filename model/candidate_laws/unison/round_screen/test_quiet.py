"""Verify posterior covariance against a direct joint Gaussian conditioning."""

from pathlib import Path
import json
import numpy as np

from . import quiet, response, repeat
from .. import covariance


def test_dense_filter():
    # Independent construction in the input standard normal variables.
    n = 10
    rng = np.random.default_rng(501)
    for k in (0.00850, 0.465):
        h = s = 1 / 3
        draws = np.eye(2 + 6 * n)
        x, p = np.sqrt(1.5) * draws[:2]
        output = []
        for j in range(n):
            a, b, c, d, e, f = draws[2 + 6 * j : 8 + 6 * j]
            output.append(np.sqrt(k) * x + a / np.sqrt(s))
            p = p - h * k * x / 2 + b * np.sqrt(s * k / 4)
            output.append(p + c / np.sqrt(2 * s))
            x = x + h * p + d * np.sqrt(s / 2)
            output.append(np.sqrt(k) * x + e / np.sqrt(s))
            p = p - h * k * x / 2 + f * np.sqrt(s * k / 4)
        A = np.stack(output)
        D = np.stack([x, p])
        K = np.linalg.solve(A @ A.T, A @ D.T).T
        residual = D - K @ A
        truth = rng.standard_normal(6 * n + 2)
        obs = A @ truth
        y, v, z = obs.reshape(-1, 3).T
        x0, p0, xx, pp, xp = covariance._prefix(
            np.array([k]),
            y[:, None],
            v[:, None],
            z[:, None],
            np.zeros((n, 1)),
            np.array([n]),
            h,
            s,
        )
        np.testing.assert_allclose(K @ obs, np.array([x0, p0]).ravel(), atol=1e-12)
        np.testing.assert_allclose(
            residual @ residual.T,
            np.array([[xx, xp], [xp, pp]]).reshape(2, 2),
            atol=1e-12,
        )


def test_quiet_comparison():
    r = quiet.run()
    assert r["width"] == 99
    assert 0.0344 < r["quiet"][-1]["vacuum_tv_upper"] < 0.03441
    np.testing.assert_allclose(r["check"][-1]["chi2"], 30.8731761, atol=1e-6)
    assert r["check"][-1]["extra_one_sided_95"] is None
    hot = quiet.quietness(np.stack([np.eye(2) * 1.5] * 2))
    np.testing.assert_allclose(hot["vacuum_tv_upper"], np.sqrt(0.75))
    d = json.loads(Path(repeat.__file__).with_suffix(".json").read_text())
    accepted = [a for a in d["attempts"] if a["duration"] >= 195]
    assert [a["seed"] for a in accepted] == [9804, 13804]
    assert all(r["back"][5] == 317 for r in accepted)
    for a in accepted:
        assert repeat.supported(a["back"], "tx", a["duration"]) == (
            [179, 183, 187, 191, 195],
            316,
        )
        assert repeat.supported(a["receive"], "rx", a["duration"]) == (
            [176, 180, 184, 188, 192],
            316,
        )
    assert d["p"] > 0.05


def test_impulse_inference_and_meter_gain():
    received = response.run()
    for r in received.values():
        for key in ("forward", "reverse"):
            assert np.max(np.abs(np.subtract(r[key]["ratio"], 1))) < 0.005
        assert max(d["late"] for d in r["rate"] + r["close"]) < 0.011
    log, tape, _ = response.receive.load("series")
    tape["rate"][:, :, 2] *= 1.125
    wrong = response.audit(log, tape, response.series.OFFSET)
    assert min(wrong["forward"]["ratio"]) > 1.59
    assert max(wrong["reverse"]["ratio"]) < 0.80
