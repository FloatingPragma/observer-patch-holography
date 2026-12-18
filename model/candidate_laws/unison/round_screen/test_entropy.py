"""Check the conditional likelihood against direct dense Gaussian integration."""

import json
from pathlib import Path

import numpy as np

from . import bands, entropy, law, receive
from ..randomness import thermal


def _dense_log(k, y, z, p, d, variance):
    """One mode over all its passes, retaining correlations between reports."""
    h, s = law.H, law.S
    basis = np.eye(2 + 6 * len(y))
    x, u = basis[:2] * np.sqrt(variance)
    q = r = 0.0
    rows, data = [], []
    for t in range(len(y)):
        a, b, c, e, f, g = basis[2 + 6 * t : 8 + 6 * t]
        rows.append(np.sqrt(k) * x + a / np.sqrt(s))
        data.append(y[t] - np.sqrt(k) * q)
        u = u - h * k * x / 2 + b * np.sqrt(s * k / 4)
        r += d[t] - h * k * q / 2
        rows.append(u + c / np.sqrt(2 * s))
        data.append(p[t] - r)
        x = x + h * u + e * np.sqrt(s / 2)
        q += h * r
        rows.append(np.sqrt(k) * x + f / np.sqrt(s))
        data.append(z[t] - np.sqrt(k) * q)
        u = u - h * k * x / 2 + g * np.sqrt(s * k / 4)
        r -= h * k * q / 2
    cov = np.array(rows) @ np.array(rows).T
    return -0.5 * (np.linalg.slogdet(cov)[1] + data @ np.linalg.solve(cov, data))


def test_all_twelve_modes_and_omitted_common_position_control():
    log, tape, _ = receive.load(1801)
    system = bands.modes(bands.chart(log["faces"]))
    k, y, z, p, d = entropy.reports(log, tape, system)
    assert len(k) == 12 and k[0] > 0
    assert (
        thermal.summarize(*entropy.sufficient(k, y[:0], z[:0], p[:0], d[:0]))[
            "directions"
        ]
        == 0
    )
    expected = 0
    for t in range(1, len(p) + 1):
        info = entropy.sufficient(k, y[:t], z[:t], p[:t], d[:t])
        result = thermal.summarize(*info)
        assert result["directions"] == 24
        assert result["expected_log_nominal_over_hotter"] > expected
        expected = result["expected_log_nominal_over_hotter"]
    for j in range(len(k)):
        args = k[j], y[:, j], z[:, j], p[:, j], d[:, j]
        log_ratio = _dense_log(*args, thermal.V) - _dense_log(*args, thermal.HOT)
        row = thermal.summarize(*(a[2 * j : 2 * j + 2] for a in info))
        np.testing.assert_allclose(
            log_ratio, row["log_nominal_over_hotter"], atol=2e-12
        )
    # Drop the pin on the common mode only. Rate data cannot recover its position.
    base, _ = thermal.information(
        np.zeros(1), y[:, :0], z[:, :0], p[:, :1], d[:, :0], law.S
    )
    assert np.linalg.matrix_rank(base[0]) == 1


def test_archived_controls_and_rounding():
    saved = json.loads(Path(entropy.__file__).with_suffix(".json").read_text())
    actual = entropy.run()
    for previous, row in zip(saved["rows"], actual["rows"], strict=True):
        assert row["receipts"] == previous["receipts"]
        assert row["directions"] == 20 * 4 ** row["level"] + 4
        assert row["first_expected_nats"] <= row["expected_log_nominal_over_hotter"]
        np.testing.assert_allclose(row["interval95"], previous["interval95"], rtol=1e-8)
    assert sum(r["opening_nonsingles"] for r in actual["rows"]) == 1242
    assert actual["rows"][0]["log_nominal_over_hotter"] < 0
    assert actual["pooled"]["directions"] == 4284
    assert (
        actual["common"]["interval95"][0]
        < 0.5
        < thermal.HOT
        < actual["common"]["interval95"][1]
    )
    for key in ("pooled", "first_pass"):
        lo, hi = actual[key]["interval95"]
        assert 0.5 < lo < thermal.V < hi < thermal.HOT
        np.testing.assert_allclose(
            actual[key]["log_nominal_over_hotter"],
            saved[key]["log_nominal_over_hotter"],
            rtol=1e-8,
        )
    low, high = actual["pooled"]["central95"]
    cold, nominal, hot = [
        a["compatible_analog"] for a in actual["rounding"]["controls"]
    ]
    assert hot[1] < low < nominal[0] < nominal[1] < high < cold[0]
    for key, (lo, hi) in zip(
        ("quiet_start_chi2", "nominal_chi2", "hotter_chi2"),
        (cold, nominal, hot),
        strict=True,
    ):
        assert lo <= actual["pooled"][key] <= hi
