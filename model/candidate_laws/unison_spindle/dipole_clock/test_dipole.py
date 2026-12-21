"""Cross-check clock budgets, electric reports, two probe descriptions and deliveries."""

import json
from math import sqrt

import numpy as np
import pytest
from scipy.special import eval_legendre, spherical_jn

from ...chime import sphere
from ...unison import versions
from ...unison_loom import quantum_surface as quantum, relativity as kg
from .. import field_transfer as transfer
from . import (
    bulk,
    directed,
    early,
    flight,
    generate,
    pair,
    radius,
    split,
    validation,
    wall,
)
from .read import HERE

pytestmark = pytest.mark.usefixtures("archive_arithmetic")


def data(name):
    return json.loads((HERE / (name + ".json")).read_bytes())


@pytest.mark.parametrize(
    "group,pin", [("neutral", radius.PIN), ("check", validation.PIN)]
)
def test_openings_and_stops(group, pin):
    root = HERE / group
    runs = data(group + "/manifest")
    assert radius.trial_booking.digest(root / "manifest.json") == pin
    expected = {
        f"L2-{seed}": stock for seed, stock in generate.openings(group == "check")
    }
    assert list(expected) == list(runs)
    for key, stock in expected.items():
        folder = root / "records" / key
        log = json.loads((folder / "home.json").read_bytes())
        assert log["initial_loads"] == stock
        assert len(log["faces"]) == 320 and log["schedules_checked"] == 2
        assert log["stop_flags"][:-1] == [3] * runs[key]["writes"]
        assert log["stop_flags"][-1] != 3
        assert set(log["final_loads"]) != {0, 1, 2} and not {0, 2} <= set(
            log["final_loads"]
        )
        if group == "neutral":
            assert sum(stock) == 320 and set(log["final_loads"]) == {1}
        with (
            np.load(folder / "pass.npz") as y,
            np.load(folder / "versions.npz") as book,
        ):
            versions.audit(log, dict(y), dict(book))


def test_integer_dual():
    pair_ids = np.array([[0, 1]])
    prices = dict(flow=[[30000, 40000, 0]], price=[[0, 50000]])
    check = flight.bound(
        np.array([[3, 4, 0], [-3, -4, 0]]), pair_ids, [((0,), None, None)], prices
    )
    assert check["intercept"] == 0 and check["slope"] == 50000
    with pytest.raises(ValueError):
        flight.bound(
            np.zeros((2, 3)),
            pair_ids,
            [((0,), None, None)],
            {**prices, "price": [[0, -1]]},
        )


def test_native_dipoles():
    saved = data("early")
    chained = data("directed")
    radial = data("radius")["fresh"]["cases"]
    pairs = data("pairs")["cases"]
    for key, info, tape, *_ in radius.receipts():
        mesh, tab, D, Q, U, *_ = flight.ledger(info)
        codes = sphere._codes(info).reshape(320, -1, 3).astype(int)
        load = (codes[:, :, -1] // 3 % 3).T
        np.testing.assert_array_equal(Q, load - np.asarray(info["initial_loads"]))
        i, j = mesh.pair.T
        np.testing.assert_array_equal(D.T, np.eye(320)[i] - np.eye(320)[j])
        row = saved["cases"][key]
        n = row["labels"]
        H = Q[:n] @ U
        W = np.rint((H - H.mean(axis=0)) * 10**6).astype(np.int64)
        W[-1] = -W[:-1].sum(0)
        w = W / 10**6
        for name, values in [
            ("close", tape["close"][:n]),
            ("next_open", (tape["lo"] + tape["hi"])[1 : n + 1] / 2),
        ]:
            assert np.sum(w * ((values @ D.T) @ U)) == pytest.approx(row[name])
        np.testing.assert_allclose(np.sum((w @ (U[i] - U[j]).T) ** 2) * 1.5, row["var"])
        _, _, checks = early.limits(info, HERE / "early" / (key + ".json"), False)
        assert checks == row["checks"]
        cert = data("through/" + key)
        assert (
            flight.bound(Q[:n].T @ W, mesh.pair, directed.transfers(info), cert)
            == chained["checks"][key]
        )
        assert (
            min(saved["individual"][key][k]["z"] for k in ("local", "ordered"))
            > early.CUT
        )
        # Independent addition formula for the highest degree, using no chosen harmonics.
        idx = np.flatnonzero(abs(load - 1).sum(1) == 2)
        K = eval_legendre(6, np.clip(U @ U.T, -1.0, 1.0))
        delta = load[idx] - 1.0
        delta -= delta.mean(0)
        score = np.sum((delta @ K) * (tape["close"][idx] @ D.T))
        assert score == pytest.approx(radial[key]["meters"]["6"]["close"], abs=2e-8)
        centres = np.stack([load[idx].argmax(1), load[idx].argmin(1)], axis=1)
        np.testing.assert_array_equal(centres, pairs[key]["centres"])
        trip = pairs[key]["witness"]
        a, b = trip["home"], trip["via"]
        t = trip["first_close"] - 1
        h = [a, b, a]
        sign = trip["tag"]
        assert np.all(load[np.arange(t, t + 3), h] == 1 + sign)
        assert np.linalg.norm(U[a] - U[b]) > trip["microchord"] / 1e6 > 0.12025
        # Trace every actual ordered move of that sign between the three closing labels.
        for step in range(2):
            loc = h[step]
            for layer in mesh.visits:
                for edge in layer:
                    left, right, post, other = tab[t + step + 1, edge]
                    if i[edge] == loc:
                        assert left == 1 + sign
                        if post == 1:
                            assert other == 1 + sign
                            loc = j[edge]
                    elif j[edge] == loc:
                        assert right == 1 + sign
                        if other == 1:
                            assert post == 1 + sign
                            loc = i[edge]
            assert loc == h[step + 1]


def test_cubic_brightness():
    # A known non-unit brightness and genuinely interior, equal-radius pair.
    mid = np.array([0.2, -0.4, 0.0])
    z = np.array([0.0, 0.0, 1.0])
    g, a = 1.7, 0.32
    x, y = mid + a * z, mid - a * z

    def h(q):
        return (5 * (z @ q) ** 3 - 3 * (z @ q) * (q @ q)) / 2

    endpoints, scale = pair.invert(
        g * (x - y)[None, :],
        g * (np.outer(x, x) - np.outer(y, y))[None],
        np.array([g * (h(x) - h(y))]),
    )
    np.testing.assert_allclose(endpoints[0], np.stack([x, y]))
    assert scale[0] == pytest.approx(g)


@pytest.mark.parametrize("k", [0.517, 1.19075, 1.26228, 4.7])
def test_cancel_initial_and_probes(k):
    # Full quantum covariance from propagation, versus independent one-step noise.
    t, alpha = 17, 0.58
    D, K, var, kicks = split.operators(t, alpha)
    a, b = quantum.response(t, k, alpha)
    R = (D + k * K).toarray() * np.sqrt(var)
    np.testing.assert_allclose(R @ a, 0.0, atol=2e-13)
    probe = kg.ACTION * R @ b
    np.testing.assert_allclose(probe @ probe.T, np.diag(k * k * kicks), atol=1e-15)


def test_robin_ball():
    panel = data("sampling")
    reading = wall.calibrate(panel["layout"]["calibration"])
    assert reading["speed"] > panel["synchronous"]["required"]
    for ell, k in enumerate(reading["roots"], 1):
        # The derivative recurrence uses the next order.
        assert (ell + reading["beta"]) * spherical_jn(ell, k) == pytest.approx(
            k * spherical_jn(ell + 1, k)
        )
        grid = np.linspace(0.01, k - 0.0001, 500)
        assert np.all(
            (ell + reading["beta"]) * spherical_jn(ell, grid)
            > grid * spherical_jn(ell + 1, grid)
        )
    for b in (0.05, 0.10, 0.15):
        # Central radial proper distance by analytic integration.
        geom = wall.geometry(b)
        assert geom["radius"] == pytest.approx(
            np.arctan(sqrt(b / (1 - b))) / sqrt(b * (1 - b))
        )
        assert geom["volume_ratio"] > 1.0 and geom["arrival_slope"] < 1.0
    for key, row in data("wall")["pools"].items():
        assert abs(row["flat"]) < 1.0 and min(row["fixed"], row["growing"]) > 20
        assert row["gain_flat"]["compatible"]
        assert row["gain_growing"]["compatible"] == (key == "neutral")


def test_check_panel():
    saved = data("validation")
    ball = data("bulk")
    derivative = data("wall")
    beta = ball["calibration"]["beta"]
    comparisons = []
    residuals = []
    for key, info, tape, *_ in radius.receipts("check", validation.PIN):
        inst, source, _ = transfer.prepare(info, tape["lo"][0] - tape["hi"][0])
        y = transfer.projected(tape, inst)
        # Use the radial evolution and raw pointers, independent of wall.readings.
        arg = {name: values[..., :8] for name, values in source.items()}
        forecast, _ = bulk.evolve(ball["calibration"], **arg)
        variance = np.ones_like(forecast) / kg.S
        variance[1::3] *= inst["alpha"][:8]
        loss = np.sum((forecast - y[:, :8]) ** 2 / variance)
        block = ball["panels"]["check"]["cases"][key]
        assert loss == pytest.approx(block["loss"], rel=1.0e-6)
        w = forecast[2:-1:3]
        close = tape["close"][:-1] @ inst["P"][:, :8]
        after = (tape["lo"][1:] + tape["hi"][1:]) @ inst["P"][:, :8] / 2
        b = 0.05 + 0.10 * np.arange(1, len(w) + 1)[:, None] / 640
        ratio = 1 - 2 * b / beta
        residuals.append(
            [np.sum(w * (after - ratio * close)), 3 * np.sum(w**2 * (1 + ratio**2))]
        )
        np.testing.assert_allclose(
            block["hypothetical"]["growing"][:-1],
            np.array(block["hypothetical"]["flat"][:-1]) * (1 - 0.75 * b[:, 0]),
            atol=1.0e-11,
        )
        row = saved["cases"][key]
        for kind in ("fixed", "free"):
            got = split.compare(
                inst, source, y, validation.GROUPS, validation.CUT, kind == "free"
            )
            for name, g in got.items():
                assert g["z"] == pytest.approx(row[kind][name]["z"], abs=2e-6)
                assert abs(g["z"]) < validation.CUT
            if kind == "fixed":
                comparisons.append(got)
                assert got["three"]["right"] >= got["four"]["left"]
    diff, var = np.sum(residuals, axis=0)
    assert diff / sqrt(var) == pytest.approx(
        derivative["pools"]["check"]["growing"], rel=1.0e-6
    )
    pooled = {}
    for label in split.GROUPS:
        coeff = np.sum([x[label]["coefficients"] for x in comparisons], axis=0)
        pooled[label] = split.interval(
            coeff, comparisons[0][label]["reference"], validation.CUT
        )
    assert pooled["three"]["right"] < pooled["four"]["left"]
