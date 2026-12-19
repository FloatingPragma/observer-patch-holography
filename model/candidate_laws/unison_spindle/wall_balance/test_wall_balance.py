"""Independent checks of the delivered measurements, geometry and exclusions."""

import json
import numpy as np
import pytest

from scipy.special import eval_legendre
from scipy.stats import ncx2

from ...unison_loom import moment_map, relativity as kg
from ..dipole_clock import radius
from . import (
    angular,
    collar,
    examples,
    generate,
    history,
    meter,
    order,
    power,
    smooth,
    stations,
)


def saved(name):
    return json.loads((power.HERE / (name + ".json")).read_bytes())


def test_source_integrals():
    angular.proof()
    q = np.diag([1.0, -0.5, -0.5])
    for d in [np.zeros(3), np.array([0.3, -2.0, 6.0])]:
        row = examples.quadrature(dict(value=(d, q)))
        assert row["quadrupole_power"] == pytest.approx(1 / 5)
        assert row["degree_four"] == pytest.approx(6 * np.sqrt(5) / 35)


def test_examples():
    data = saved("examples")
    n = np.asarray(data["direction"])
    g = data["coupling"]
    for key, r in data["cases"].items():
        wave = r["wave"]
        for tag in ("value", "rate"):
            wave[tag] = [np.array(a) for a in wave[tag]]
        pt = collar.point(wave, n, g)
        got = collar.check(pt, g)
        np.testing.assert_allclose(
            got["ricci"], r["observer_zero"]["ricci"], atol=2e-10
        )
        R = np.asarray(got["ricci"])

        # Directly sum the four null contractions. Opposite mixed terms cancel.
        def light(angle):
            v = np.array([1.0, np.cos(angle), np.sin(angle), 0.0])
            return v @ R @ v

        def difference(t):
            return (
                light(t)
                + light(t + np.pi)
                - light(t + np.pi / 2)
                - light(t - np.pi / 2)
            ) / 2

        np.testing.assert_allclose(
            [difference(0.0), difference(np.pi / 4)], got["directional"], atol=1e-12
        )
        flat = collar.point(wave, n, 0.0)
        assert collar.check(flat, 0.0)["error"] < 1e-12
        with pytest.raises(ArithmeticError):
            collar.check(flat, g)
        # Deliberately remove the trace-free radial metric response.
        cut = pt["normal_K"][1:, 1:]
        cut[:] = np.eye(2) * np.trace(cut) / 2
        with pytest.raises(ArithmeticError):
            collar.check(pt, g)
        isotropic = dict(wave, value=[np.zeros(3), np.zeros((3, 3))])
        assert (
            np.linalg.norm(
                collar.check(collar.point(isotropic, n, g), g)["directional"]
            )
            < 1.0e-11
        )


def test_confidence_inversion():
    results = saved("power")
    for panel in results["panels"].values():
        for example in [panel["pool"]] + [r["bands"] for r in panel["cases"].values()]:
            for i, r in example.items():
                row = r["raw"]
                scale = results["calibration"]["mean_square"][int(i) - 1]
                assert row["signal"] + row["difference"] == pytest.approx(
                    row["close"] + row["following"]
                )
                low, high = np.array(r["power"]) * row["labels"] / (scale * 1.5)
                assert ncx2.cdf(row["signal"], row["df"], high) == pytest.approx(
                    power.TAIL, abs=1.0e-10
                )
                if low:
                    assert ncx2.sf(row["signal"], row["df"], low) == pytest.approx(
                        power.TAIL, abs=1.0e-10
                    )
                assert min(r["p_noise"], r["p_blank"]) > power.TAIL


def test_smoothing_matrix():
    # Explicit normal equations and a second likelihood calculation.
    D = np.eye(5) - np.eye(5, k=-1)
    values = np.arange(15.0).reshape(5, 3)
    delta = values[::-1] / 4
    r = np.array([0.2, 0.1, 0.4])
    check = meter.smooth(values, delta, r)
    np.testing.assert_allclose(
        D.T @ (D @ check - delta), r * (values - check), atol=2.0e-12
    )
    high = values / 3
    y = values / 2
    c = np.array([0.03, 0.02, 0.04])
    low = values / 7
    z = values / 8
    score = order.compare(high, low, y, z, c, 3.0)
    w = (score["index"] + 1) / (200 * 3 * max(c))
    h = c * high
    m = np.sum(h * high)
    lam = m / (3 * np.sum(h**2) + m / (2 * w))
    t = w * c / (1 - 6 * w * c)
    # Exact maximizing means under the boundary null, both set to lam*high/(2*w).
    mu = lam * high / (2 * w)
    moment = np.sum(
        lam * h * mu
        + 1.5 * lam**2 * h**2
        - 0.5 * np.log(1 + 6 * t)
        - t * mu**2 / (1 + 6 * t)
    )
    assert score["log_bound"] == pytest.approx(np.sum(lam * h * y - t * z * z) - moment)


def test_fresh_electric_and_time():
    saved_power = saved("power")["panels"]["fresh"]["cases"]
    recorded = saved("meter")["panels"]["fresh"]["cases"]
    selected = saved("history")["cases"]
    hits = {f"L2-{seed}": s for seed, s in generate.seeds()}
    assert list(saved_power) == list(hits)
    chart = None
    for key, info, tape, seals in power.receipts("fresh"):
        assert info["initial_loads"] == hits[key]
        assert seals["changed_signs"] > 0 and sum(seals["histogram"].values()) == 320
        if chart is None:
            chart = info["faces"]
            report = stations.quadrature(info)
            w = np.array(report["weights"])
            assert (
                report["basis"] == 81
                and w.min() > 0.001
                and w.sum() == pytest.approx(1.0)
            )
            U = moment_map.bearings(info)
            for j in range(1, 9):
                assert np.max(abs(eval_legendre(j, U @ U.T) @ w)) < 1.0e-11
        assert info["faces"] == chart
        # Edge-space SVD instead of diagonalizing the corner Laplacian.
        C, _ = kg.oriented(info)
        edge, values, _ = np.linalg.svd(
            C / np.sqrt(abs(C).sum(0) / 6), full_matrices=False
        )
        cols = edge[:, np.argsort(values)[4:9]]
        Z = (tape["close"][:-1] + (tape["lo"][1:] + tape["hi"][1:]) / 2) @ cols
        seen = saved_power[key]["bands"]["2"]
        assert np.sum(Z**2) / 6 == pytest.approx(seen["raw"]["signal"])
        assert seen["required"] > 0
        est, P, c = meter.design(info, tape["close"], tape["rate"])
        y = (tape["lo"][1:] + tape["hi"][1:]) @ P / 2
        score = order.select(est, y, c, 3.0)
        for tag, t in score.items():
            assert t["log_bound"] == pytest.approx(
                recorded[key][tag]["log_bound"], abs=2e-6
            )
            assert t["high"] == recorded[key][tag]["high"]
            if tag == "rise":
                assert min(t["high"]) > max(t["low"])
            else:
                assert min(t["low"]) > max(t["high"])
        for tag in ("increase", "decrease"):
            block = selected[key]["blocks"][tag]["early"]
            i, j = block["first"] - 1, block["last"]
            n = j - i
            score = np.sum(Z[i:j] ** 2) / 6
            assert score == pytest.approx(block["score"][1])
            direct = power.limits(score, 5 * n, saved("history")["dyadic_tail"])
            vector = [
                history.endpoint(
                    np.array([score]),
                    np.array([5 * n]),
                    saved("history")["dyadic_tail"],
                    k,
                )[0]
                for k in (False, True)
            ]
            np.testing.assert_allclose(vector, direct, atol=1e-7)


def test_smooth_step():
    lag = np.arange(-7.0, 8.0)
    for other in [False, True]:
        np.testing.assert_allclose(
            smooth.fraction(lag, 7, other), (lag > 0).astype(float), atol=1e-13
        )
    panels = saved("smooth")["panels"]
    assert sum(r["n"] for r in panels.values()) == 102384
    for p in panels.values():
        for r in p["cases"].values():
            assert r["half_write"] > 0.01 and max(r["errors"]) < 1e-6


def test_pins_and_measurement_pools():
    assert saved("power")["pins"] == power.PINS
    assert saved("power")["loom"] == power.LOOM
    assert saved("power")["pins"]["neutral"] == radius.PIN
    for panel in saved("meter")["panels"].values():
        for tag in ("rise", "fall"):
            assert sum(
                t[tag]["log_bound"] for t in panel["cases"].values()
            ) == pytest.approx(panel["pool"][tag])
