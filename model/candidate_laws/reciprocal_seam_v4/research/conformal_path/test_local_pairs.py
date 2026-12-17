"""Registered local readings and analytic tests of the two-width reconstruction."""

import json
import math
from itertools import combinations

import numpy as np
import pytest
from scipy.integrate import quad

from . import local_pairs as est
from . import local_pairs_source as src
from .merged_chart import board
from .merged_source import recurrence


def saved(stem):
    return json.loads((est.HERE / (stem + ".json")).read_bytes())


def rotation(angle, parity):
    x, y = np.cos(angle), np.sin(angle)
    return np.array([[x, -y * parity], [y, x * parity]])


def test_calibration_including_singular_delays():
    u = rotation(1.33, -1)
    v = np.array([0.6, -0.8])
    for z in [0.0, 0.25, 1.0, 2.0, 4.0, 8.0, 12.0]:
        s = z * np.outer(v, v)
        a, b = est.kernel(u, s, 0), est.kernel(u, s / 4, 0)
        assert (a * a).sum() == pytest.approx(est.norm_square(z))
        frame, mat, error = est.relation(a, b)
        np.testing.assert_allclose(frame, u, atol=1e-11)
        np.testing.assert_allclose(mat, s, atol=1e-11)
        assert error < 1e-11
    with pytest.raises(ValueError):
        est.relation(np.zeros((2, 2)), np.zeros((2, 2)))
    with pytest.raises(ValueError):
        est.frame(np.ones((2, 2)))
    with pytest.raises(ValueError):
        est.displacement(np.zeros((2, 2)), np.eye(2))


def test_withheld_in_arbitrary_frames():
    rng = np.random.default_rng(111)
    for _ in range(24):
        axes = {
            i: rotation(rng.uniform(-np.pi, np.pi), rng.choice([-1, 1]))
            for i in est.NAMES
        }
        p = {i: rng.uniform(-1, 1, 2) for i in est.NAMES}

        def make(a, b, axes=axes, p=p):
            u = axes[a] @ axes[b].T
            d = axes[a] @ (p[a] - p[b])
            return u, np.outer(d, d) / 2

        links = {}
        for a, b in est.LINKS:
            u, s = make(a, b)
            links[a + b] = est.relation(est.kernel(u, s, 0), est.kernel(u, s / 4, 0))
        uu, ss = est.infer(links)
        true_u, true_s = make("C", "D")
        np.testing.assert_allclose(uu, true_u, atol=1e-10)
        np.testing.assert_allclose(ss, true_s, atol=1e-10)
        for t in [0.0, 1.0, 1.5]:
            np.testing.assert_allclose(
                est.kernel(uu, ss, t), est.kernel(true_u, true_s, t), atol=1e-10
            )


def test_angular_integral_and_pulse():
    t = 1.123
    z = 1.51
    # Integrate the original two directional weights, without the Bessel formula.
    theta = np.arange(128) * np.pi / 64
    ct, st = np.cos(theta), np.sin(theta)
    expected = est.kernel(np.eye(2), np.diag([z, 0]), t)
    for i, angular in enumerate((ct * ct, st * st)):

        def integrand(k, angular=angular):
            return (
                4
                * k**3
                * np.exp(-k * k)
                * np.cos(t * k)
                * (angular * np.cos(k * math.sqrt(2 * z) * ct)).mean()
            )

        assert expected[i, i] == pytest.approx(quad(integrand, 0, np.inf)[0], abs=1e-10)
    for width in (2, 4, 24):
        m = 24 * width**2
        for val in (0.0, 1.0e-4, 0.02, 1.0, 9.0):
            angle = 2 * np.arcsin(np.sqrt(val) / 6)
            h = np.cos(angle * np.arange(34 * width))[:, None, None]
            got = est.blur(h, width, width)[0, 0]
            assert got == pytest.approx(
                np.cos(angle * width) * (1 - val / 36) ** m, abs=2e-12
            )
    with pytest.raises(ValueError):
        est.blur(np.zeros((10, 2, 2)), 2)


def test_local_phases_by_spectral_sum():
    chart = board(2)
    owners = np.flatnonzero(
        np.all(
            chart.cell[chart.points] != np.roll(chart.cell[chart.points], 1, axis=1),
            axis=1,
        )
    )
    group = {
        k: {"owner": o} for k, o in zip("AC", (owners[0], owners[-1]), strict=True)
    }
    ap = src.apertures(chart, group)
    w, q = np.linalg.eigh(chart.matrix.toarray())
    h = np.array(list(recurrence(chart, ap, np.eye(4), 99)))
    data = src.observations(h, list(group))
    for key, index in [
        ("A", np.s_[:, :2, :2]),
        ("C", np.s_[:, 2:, 2:]),
        ("AC", np.s_[:, :2, 2:]),
    ]:
        np.testing.assert_allclose(est.recover(data[key]), h[index], atol=6e-13)
    theta = 2 * np.arcsin(np.sqrt(w[1:]) / 6)
    b = ap @ q[:, 1:]
    for n in (0, 1, 9, 50, 100):
        amp = (np.cos((n + 0.5) * theta) / np.cos(theta / 2) - 1) / w[1:]
        f = np.eye(4) + (b * amp) @ b.T
        np.testing.assert_allclose(f[:2, 2:].ravel(), data["AC"][n], atol=1e-11)
        np.testing.assert_allclose(np.diag(f)[:2], data["A"][n][:2], atol=1e-11)


def test_challenge_and_control():
    case = saved("local_pair_phases")
    assert case["chart"] == saved("merged_counts")["chart"]
    names = case["stations"]
    for i, j in combinations(names.values(), 2):
        assert not {i["owner"], *i["peers"]}.intersection([j["owner"], *j["peers"]])
    assert names["C"]["owner"] == 63016 and names["D"]["owner"] == 64803
    sign = case["increments"]
    train = {k: sign[k] for k in est.NAMES + est.LINKS}
    assert "CD" not in train
    plans = [est.forecast(train, r) for r in est.RANGES]
    saved_runs = saved("local_pair_readings")
    for plan, old in zip(plans, saved_runs, strict=True):
        for k, x in est.evaluate(plan, sign).items():
            np.testing.assert_allclose(x, old[k], rtol=1e-8, atol=1e-10)
    assert saved_runs[0]["no_cross"] < max(saved_runs[0]["max_errors"])
    last = saved_runs[-1]
    assert last["lag"] == [0, 59, 88]
    assert np.all(np.array(last["max_errors"]) < [0.029, 0.006, 0.019])
    assert last["ae_aligned_variance"] < 0.031
    assert 3.46 < last["ae_unaligned_variance"]
    assert last["reversed_cd"] > 1.7
    assert last["self_floor"] > 8e-10
    erased = {**sign, "CD": np.zeros_like(sign["CD"])}
    assert est.report(erased)[-1]["predicted"] == plans[-1]["predicted"]
    check = saved("local_pair_check")
    assert all(case["chart"][k] == v for k, v in check["archive"].items())
    assert check["increments_per_pair"] == len(sign["CD"]) == 1538
    assert check["max_phase_error"] < 4.8e-14
    assert max(check["max_after_filtering"].values()) < 1.3e-11


def test_outward_bounds():
    from flint import arb, ctx

    from .local_pairs_bound import certify

    with ctx.workprec(150):
        data = json.loads(
            (est.HERE / "local_pair_phases.json").read_bytes(), parse_float=str
        )
        bounds = certify(data["increments"], "1e-12")
        for row, b in zip(bounds, ("0.031", "0.020", "0.046"), strict=True):
            assert row["max_error"] < arb(b)
        assert bounds[0]["reversed"] > arb("1.70")


def test_spectrum_on_all_local_combinations():
    from flint import arb, ctx

    from .local_pairs_bound import certify_spectrum

    with ctx.workprec(150):
        data = json.loads(
            (est.HERE / "local_pair_phases.json").read_bytes(), parse_float=str
        )
        local = {k: data["increments"][k] for k in "ABCDE"}
        weights = certify_spectrum(local, "1e-12")
        assert weights["below_1_over_48"] > arb("0.05")
        assert weights["between_1_over_200_and_1_over_24"] > arb("0.70")
        local["E"] = [["1", "1", "1"]] * 1538
        with pytest.raises(ArithmeticError):
            certify_spectrum(local, "1e-12")
