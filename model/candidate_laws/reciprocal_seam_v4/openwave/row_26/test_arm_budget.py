"""Independent direct pair probabilities and normalized budgets on signed launches."""

import json
from math import pi, sqrt

import numpy as np
import pytest

from . import arm_budget as a

s = a.s
SAVED = json.loads(a.OUT.read_text())


def test_minimum_per_one_sided_trial_and_nearest_tick_calibration():
    m = s.d.marks
    for row in SAVED["centered"]:
        n = row["n"]
        lo = a.lower(n)
        assert lo == pytest.approx(row["one_tap_floor"])
        # One insertion. The unit launch is half occupied and the
        # derivative is supported at the two adjacent ticks.
        centre = 3 * n // 8
        indices = np.arange(centre - 1, centre + 2)
        p, signal = m.launch(
            np.array([centre]), np.array([1 / sqrt(pi)]), indices, m.blank()
        )
        assert p == pytest.approx(0.5)
        power = m.read(n, p, m.probabilities(p, signal)["agree"])
        dates = m.ORIGIN + indices / n
        moments = np.array([pi / n * (power @ dates**k) for k in range(3)])
        assert a.s.required(moments, a.U) == pytest.approx(lo * a.U**2)
        seq = np.arange(centre - 2, centre + 3)
        p, signal = m.launch(
            indices, np.array([1, 2, 1]) * 2 / sqrt(15 * pi), seq, m.blank()
        )
        assert p == pytest.approx(0.5)
        power = m.read(n, p, m.probabilities(p, signal)["agree"])
        moments = np.array(
            [pi / n * (power @ (m.ORIGIN + seq / n) ** k) for k in range(3)]
        )
        np.testing.assert_allclose(
            moments, [2 * n / 3, n / 3, n / 6 + 16 / (15 * n)], atol=1e-9
        )
        assert s.required(moments, a.U) / a.U**2 == pytest.approx(
            row["three_tap_floor"]
        )
        for saved in row["pulses"]:
            new = a.pulse(n, saved["width"])
            assert new == pytest.approx(saved, rel=1e-8, abs=1e-8)
            idx, g = m.shape(saved["width"], n)
            v = np.pad(g, 2)
            h = n * (v[2:] - v[:-2]) / 2
            assert pi / n * (h @ h) == pytest.approx(new["price"], rel=1e-8)


def test_eleven_settings_directly_without_off_path_readings():
    idx, g = s.d.source(1 / 80, ((0, 1), (6, -0.75)))
    target = s.signs(idx, g)
    for control in SAVED["controls"]:
        stop = control["stop"]
        a0, b0 = a.forms(stop)
        bound = control["sufficient_eta_times_copies"]
        assert a.sweep(stop)["sufficient_eta_times_copies"] == pytest.approx(bound)
        packet = s.packet(idx, g, stop)
        total = np.zeros(2)
        seen = np.zeros((len(packet), len(packet)), int)
        for menu in a.menus(len(packet)):
            i, j, z = menu
            if z == 1 and np.array_equal(i, j):
                signed = np.sum(abs(packet) ** 2, axis=1)
            else:
                assert len(np.unique(np.r_[i, j])) == len(i) + len(j)
                plus, minus = [
                    np.sum(abs(packet[i] + sgn * z * packet[j]) ** 2, axis=1) / 2
                    for sgn in [1, -1]
                ]
                assert (plus + minus).sum() <= np.vdot(packet, packet).real + 1e-12
                signed = plus - minus
            seen[i, j] += 1
            coefficients = a.outcomes(a0, b0, menu)
            total += coefficients @ signed / 11
            # Both output signs and a continuous set of radii in the proof.
            last = np.zeros((2, len(i)))
            for r in np.linspace(a.U, a.V, 41):
                loss = (coefficients[0] - sqrt(1 - r * r) * coefficients[1]) / (2 * r)
                current = r * r + np.outer([1, -1], loss) / bound
                assert np.min(current - last) >= -1e-12 and np.max(current) < 1
                last = current
        assert np.all(seen.diagonal() == 1)
        assert all(
            np.all(seen.diagonal(k) == (2 if k == 2 else 1)) for k in range(1, 5)
        )
        np.testing.assert_allclose(
            total, [target[1], target[2] + target[0] / 4], atol=1e-9, rtol=0
        )
        # Keep first occupied result, all other copies still count.
        norm = np.vdot(packet, packet).real
        copies = 40
        eta = bound / copies
        r = a.U
        loss = (total[0] - sqrt(1 - r * r) * total[1]) / (2 * r)
        conditional = r * r - loss / (bound * norm)
        small = 1e-6
        prob = -np.expm1(-copies * np.log1p(small * norm))
        assert prob * (r * r - conditional) / small == pytest.approx(
            s.required(target, r) / eta, rel=1e-5
        )
