"""Finite end terms, independent calibration and delayed charge forecasts."""

import json
from math import acos, sin

import numpy as np
import pytest
from flint import arb, ctx

from . import guide_action as ga
from . import wave


@pytest.fixture(scope="module")
def record():
    return ga.report()


def test_calibration_and_record(record):
    saved = json.loads(ga.OUT.read_text())
    for key in ("manifest_sha256", "receivers", "counts"):
        assert saved[key] == record[key]
    for row, fixed in zip(record["results"], saved["results"], strict=True):
        for key in (
            "field",
            "launch",
            "gradient",
            "frequency",
            "predicted_frequency",
            "rates",
        ):
            np.testing.assert_allclose(row[key], fixed[key], rtol=0, atol=1e-11)
        for model, fit in row["forecasts"].items():
            frozen = fixed["forecasts"][model]
            np.testing.assert_allclose(
                fit["rates"], frozen["rates"], rtol=0, atol=1e-10
            )
            assert fit["max_gain"] == pytest.approx(frozen["max_gain"], rel=1e-9)
    rates = json.loads(ga.strict_price.OUT.read_text())["calibration"]
    g0, chi0 = ga.prices(wave.registration())
    with ctx.workprec(128):
        p, a = (arb(rates[key], 1e-9) for key in ("sharp", "strict"))
        r = (a - arb(1) / 2) / p
        s = (1 + r**2).sqrt()
        g = (p.sqrt() * s).asin() / s
        assert abs(g - g0) < 1.3e-9
        assert abs(2 * r * g / 9 - chi0) < 4e-10


def test_exact_guide_support_and_initial_data():
    reg = wave.registration()
    g, chi = ga.prices(reg)
    for f in (-1, 0):
        u, potential = ga.action(f, g, chi)
        guide = wave.Guide(reg, f)
        # Compare the entire propagator with the 12-order native generator.
        d = guide.d
        gauge = (-1.0) ** np.arange(6).repeat(2) * np.exp(
            1j * d * np.tile([0, 1, 1, 0], 3)
        )
        a, b, c = guide.steps
        native = gauge.conj()[:, None] * (a @ c @ b) * gauge
        phase = np.vdot(u, native) / 12
        assert abs(abs(phase) - 1) < 1e-13
        np.testing.assert_allclose(native, phase * u, atol=2e-13, rtol=0)
        np.testing.assert_allclose(
            potential, (np.eye(12) - u).conj().T @ (np.eye(12) - u), atol=2e-13, rtol=0
        )
        _, _, bulk = ga.interior(f, g, chi)
        delta = potential - bulk
        # A uniform left interior price at -1 shrinks the allowed support.
        left = 2 if f == -1 else 3
        assert abs(delta[:left, :left]).max() > 0.45
        assert abs(delta[10:, 10:]).max() > 0.45
        delta[:left, :left] = delta[10:, 10:] = 0
        assert abs(delta).max() < 1e-13
        for k in ga.PITCHES:
            for parity in (0, 1):
                x = ga.profiles(k, parity)
                np.testing.assert_allclose(x.conj().T @ x, np.eye(2), atol=2e-15)
            rows = ga.response(k, u, potential)
            early = rows[[0, 0, 1], [0, 1, 1], 1:]
            late = rows[:, 2:, 1:].reshape(-1, 3)
            assert np.linalg.svd(early, compute_uv=False)[-1] > 3e-5
            assert np.linalg.svd(late, compute_uv=False)[-1] > 0.028


def test_controls_and_resolution(record):
    assert len(record["results"]) == 8
    for row in record["results"]:
        raw = np.array(row["rates"])[:, 2:]
        errors = {}
        for model, fit in row["forecasts"].items():
            assert fit["max_gain"] < 6200
            errors[model] = abs(raw - np.array(fit["rates"])).max(axis=0)
        assert errors["full"].max() < 1e-11
        assert errors["end"][0] < 1e-11
        assert errors["end"][1] > 0.014
        assert errors["active"][1] > 0.006

    # Detectability allowing a fresh nuisance fit even in a competing family.
    def error(n):
        return 1e-9 + 2 * (3 * n * (1.3e-9 + 22.5 * 4e-10) + 4.5 * 4e-10)

    assert 6200 * error(1) + error(31) < 0.00042


def test_signed_gradient_frequency_and_global_remainder(record):
    g, chi = ga.prices(wave.registration())
    c2 = sin(g) ** 2
    for row in record["results"]:
        p, mass, _ = ga.interior(row["field"], g, chi)
        d = acos(1 - mass / 2)
        k = row["gradient"]
        w = row["frequency"]
        assert abs(k - row["launch"]) < 1e-12
        assert abs(w - row["predicted_frequency"]) < 1e-12
        scale = d**2 + c2 * k**2
        discrepancy = w**2 - scale
        middle = (p - c2) * k**2 + (w**4 - d**4 - p * k**4) / 12
        assert middle - (w**6 - d**6) / 360 <= discrepancy <= middle + p * k**6 / 360
        if abs(k) < 0.1:
            assert abs(discrepancy) < scale * 0.00022
        else:
            assert discrepancy < -0.0022 * scale


def test_three_early_numbers_are_necessary_for_arbitrary_mixtures():
    """At exact registered prices, certify ranks directly from full layer generators."""
    from flint import acb, acb_mat, arb_mat

    with ctx.workprec(192):
        i, g = acb(0, 1), arb.pi() / 4
        for f in (-1, 0):
            fields = [3 + 4 * f] + [-3 - f, f] * 5
            energy = [
                arb(sum((e + 3 * (j < t)) ** 2 for j, e in enumerate(fields))) / 108
                for t in range(12)
            ]
            cuts = []
            for links in ga.LAYERS:
                h = acb_mat(12, 12)
                for j in range(12):
                    h[j, j] = -i * energy[j]
                for j in links:
                    h[j, j] -= i * g
                    h[j + 1, j + 1] -= i * g
                    h[j, j + 1] = h[j + 1, j] = i * g
                cuts.append(h.exp())
            u = cuts[0] * cuts[2] * cuts[1]
            for pitch in ga.PITCHES:
                k = arb(round(100 * pitch)) / 100
                s = (1 + 2 * k.cos() + 2 * (2 * k).cos()).sqrt()
                norm = (5 + s**2).sqrt()
                rows = {}
                for parity in (0, 1):
                    z = acb_mat(12, 2)
                    for j in range(6):
                        t = 2 * j + parity
                        d = arb(2 * f + 3) / 72 if t % 4 in (1, 2) else arb(0)
                        phase = (-1) ** j * (i * d).exp() / norm
                        z[t, 0] = phase * ((i * k * (j - 3)).exp() if j else -s)
                        z[t, 1] = phase * (1 if j else s)
                    for n in range(8):
                        a, b = z[6 + parity, 0], z[6 + parity, 1]
                        c = a * b.conjugate()
                        rows[parity, n] = [
                            abs(a) ** 2 - abs(b) ** 2,
                            2 * c.real,
                            -2 * c.imag,
                        ]
                        z = u * z
                early = arb_mat([rows[0, 0], rows[0, 1], rows[1, 1]])
                late = arb_mat([rows[0, 3], rows[0, 7], rows[1, 7]])
                assert abs(early.det()) > 1e-7 and abs(late.det()) > 2e-5


def test_restore_prior_count_ten_without_a_new_fit():
    g, chi = ga.prices(wave.registration())
    saved = json.loads(ga.cp.OUT.read_text())
    for reading in saved["comparisons"]:
        u, stiffness = ga.action(reading["field"], g, chi)
        j = np.arange(6) - 3
        source = np.exp(1j * reading["launch"] * j[:, None]) + ga.cp.PHASES
        source /= np.linalg.norm(source, axis=0)
        for parity in (0, 1):
            x = np.zeros((12, 3), complex)
            x[parity::2] = source
            y = u @ x
            for p in np.array(reading["rates"][parity]).T:
                np.testing.assert_allclose(
                    abs(x[6 + parity]) ** 2, p, rtol=0, atol=1e-12
                )
                x, y = y, 2 * y - stiffness @ y - x
