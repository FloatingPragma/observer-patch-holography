"""Exact calibration, withheld comparisons and matched shell controls."""

import json

import numpy as np
import pytest

from . import ranges, transfer

INFO = json.loads((ranges.HERE / "results.json").read_text())["levels"]
EXTRA = json.loads((ranges.HERE / "transfer.json").read_text())["levels"]
V = ranges.H.T / np.sqrt(3)
OFF = np.array(
    [
        [1.0, 0, 0],
        [0, 1.0, 0],
        [0, 0, 1.0],
        [1, 2.0, -2.0],
        [1.0, -1.0, 0],
        [-2.0, -1.0, 1.0],
    ],
    float,
)
U = OFF / np.linalg.norm(OFF, axis=1)[:, None]


def block(x, k):
    out = ranges.metric(x, x, k)
    np.fill_diagonal(out, 0.0)
    return out


def test_flat_and_intrinsically_round():
    for k, samples in [(0, OFF), (0.03, U)]:
        table = block(np.vstack((V, samples)), k)
        D = table[:4, :4]
        answer = ranges.root(D) if k else 0
        assert abs(answer - k) < 1e-13
        fit = ranges.chart(D, table[:4, 4:], (answer, 3) if k else 0)
        y, omega, meta = fit
        assert meta["panel_mae"] < 1e-9
        np.testing.assert_allclose(block(y, omega), table[4:, 4:], atol=1e-9)


@pytest.mark.parametrize("vary", [False, True])
def test_known_ambient_latitudes(vary):
    # Training anchors lie on a common latitude in both tests.
    k = 0.03
    h = np.sqrt((1 + 3 * np.cos(np.sqrt(0.75) * np.arccos(-1 / 3))) / 4)
    z = np.full(8 + len(U), h)
    if vary:
        z[8:] = np.linspace(-0.35, 0.65, len(U))
    angular = np.vstack((V, -V, U))
    samples = np.column_stack((angular * np.sqrt(1 - z * z)[:, None], z))
    table = block(samples, k)
    charts = []
    for a in [slice(4), slice(4, 8)]:
        D = table[a, a]
        freq = np.sqrt(0.75) * ranges.root(D)
        assert abs(freq - k) < 1e-14
        p, _, _ = ranges.chart(D, table[a], (freq, 4))
        charts.append(p)
    for side in (0, 1):
        models, unit, data = transfer.variants(charts[side], charts[1 - side], side, k)
        np.testing.assert_allclose(block(models["other"], k), table[8:, 8:], atol=1e-9)
        err = transfer.shell_tests(table, np.arange(8, len(z)), models, k, unit)["mse"]
        assert err["other"] < 1e-20
        if vary:
            assert err["optimal_fixed"] > 0.01 and data["correlation"] > 0.999999
        else:
            assert err["optimal_fixed"] < 1e-12 and err["fixed"] < 1e-20


def test_receipt_totals_and_bounds():
    for row, follow in zip(INFO, EXTRA, strict=True):
        n = row["held"]
        assert row["pairs"]["all"]["pairs"] == n * (n - 1) // 2
        assert row["manifest_sha256"] == follow["manifest_sha256"]
        for team, t in zip(row["teams"], follow["teams"], strict=True):
            assert team["panel"] == t["panel"]
            contrast = team["contrast"]
            assert (
                contrast["determinant"] == ranges.determinant(contrast["scatter"]) > 0
            )
            assert (
                abs(contrast["error_each_entry"] - contrast["rms_axes"][0] / 2) < 0.01
            )
            for f in (".25", ".5", ".75"):
                alt = t["0" + f]
                first, second = alt["challenge"]
                assert second["angle_degrees"] - first["angle_degrees"] > 1
                assert alt["mse"]["optimal_fixed"] <= alt["mse"]["fixed"] + 1e-9
    for team in EXTRA[-1]["teams"]:
        assert team["0.75"]["held_error_sufficient"] > 0
        assert team["0.5"]["held_error_sufficient"] == 0


@pytest.mark.skipif(
    not ranges.DEFAULT.is_dir(), reason="Requires the mounted v5 journals"
)
def test_hidden_entries_do_not_select_panels():
    for level, expected in enumerate(INFO, 1):
        _, d, _ = ranges.load(ranges.DEFAULT, level)
        chosen, pair, hold = ranges.select(d)
        anchors = np.setdiff1d(np.arange(len(d)), hold)
        assert set(chosen) <= set(anchors) and chosen == expected["selected"]
        d[np.ix_(hold, hold)] = 1
        np.fill_diagonal(d, 0)
        chosen2, pair2, _ = ranges.select(d)
        assert chosen == chosen2 and pair == pair2


@pytest.mark.skipif(
    not ranges.DEFAULT.is_dir(), reason="Requires the mounted v5 journals"
)
def test_direct_held_pairs():
    _, d, _ = ranges.load(ranges.DEFAULT, 1)
    _, pair, hold = ranges.select(d)
    for tag, p in zip("ab", pair, strict=True):
        D = d[np.ix_(p, p)]
        k = ranges.root(D)
        gram = np.cos(k * D)
        q = np.cos(k * d[np.ix_(p, hold)])
        G = q.T @ np.linalg.pinv(gram, rcond=1e-9) @ q
        n = np.sqrt(np.diag(G))
        estimate = np.arccos(np.clip(G / n[:, None] / n, -1, 1)) / k
        tri = np.triu_indices(len(hold), 1)
        actual = d[np.ix_(hold, hold)]
        mae = abs((estimate - actual)[tri]).mean()
        assert abs(mae - INFO[0]["pairs"]["all"]["scores"][tag + "1"][0]) < 1e-8
