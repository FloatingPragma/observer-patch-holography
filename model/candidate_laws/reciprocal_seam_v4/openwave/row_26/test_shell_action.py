"""Distinct controls on the entropy, length, and optical calibrations."""

import json
import numpy as np
from scipy.integrate import quad
from . import shell_action as m


def test_registered_slope_and_clock():
    data = json.loads(m.OUT.read_bytes())
    assert m.read() == data
    assert data["measured_area"] is data["measured_mass"] is None
    assert abs(data["other_shell"]["matched"]) <= 3
    assert np.all(3 * m.r.TICKETS[2] - 2 * m.r.TICKETS[1] == 30)
    s = m.r.f.st.src.o.patch.prepare()[0]
    rows = data["pulse"]
    assert rows["290"]["work"] == rows["291"]["work"] == rows["480"]["work"]
    for name, row in rows.items():
        hs = np.asarray(row["slopes"]) / m.UNIT
        assert (np.ptp(hs, axis=0) > 1e-7).any()
        assert np.ptp(3 * hs[:, 2] - 2 * hs[:, 1]) < 5.01e-10
        dq = row["score_change"] / m.UNIT
        w = row["work"] / m.UNIT
        if name in ("291", "480"):
            assert abs(dq - 8 * w / np.pi) <= (104 + 8 / np.pi) * 0.5 / m.UNIT
            assert (
                abs(m.UNIT / row["required_L_over_tick"] - 95 * np.pi**2 / (24 * s))
                < 1e-5
            )
        eps = 1.0001e-6
        low = 3 * 0.5500 * (dq - 104 * eps) / (95 * np.pi * (w + 8 * np.pi * eps))
        high = 3 * 0.5501 * (dq + 104 * eps) / (95 * np.pi * (w - 8 * np.pi * eps))
        lo, hi = (0.0227, 0.0231) if name == "290" else (0.0139, 0.0142)
        assert lo < low < high < hi < 5 / 8


def test_fixed_volume_measurement_and_bend():
    # Synthetic spherical controls with fixed proper volume. Use actual shifted endpoints.
    from scipy.optimize import brentq

    def trial(mass, core, lapse=True):
        def f(x):
            return 1 - 2 * mass * min(x * x / core**3, 1 / x)

        def radius(r):
            def delta(y):
                v = quad(
                    lambda x: x * x / np.sqrt(f(x)),
                    0,
                    y,
                    points=[core],
                    epsabs=1e-12,
                    epsrel=1e-12,
                )[0]
                return v - r**3 / 3

            return brentq(delta, r - 0.1, r + 0.1, xtol=1e-14)

        a, b = radius(2), radius(3)

        def tick(x):
            return np.sqrt(f(x)) if lapse else 1.0

        def q(x):
            return 0.5 * a * tick(x) / (x * tick(a))

        phi = quad(lambda x: q(x) / (x * np.sqrt(f(x) * (1 - q(x) ** 2))), a, b)[0]
        bend = phi + np.arcsin(q(b)) - np.pi / 6
        return np.array(
            [4 * np.pi * (4 - a * a), 4 * np.pi * (9 - b * b), tick(b) / tick(a), bend]
        )

    h = 1e-5
    slopes = []
    for core in (0.65, 1.65):
        slopes.append((trial(h, core) - trial(-h, core)) / (2 * h))
    assert abs(slopes[0][0] - slopes[1][0]) > 1
    for inner, outer, ratio, bend in slopes:
        assert abs((3 * outer - 2 * inner) / (20 * np.pi) - 1) < 1e-8
        assert abs(ratio - 1 / 6) < 1e-8
        assert abs(bend - 2 * (np.sqrt(8 / 9) - np.sqrt(3 / 4))) < 1e-8
    other = (trial(h, 0.65, False) - trial(-h, 0.65, False)) / (2 * h)
    np.testing.assert_allclose(other, [*slopes[0][:2], 0, slopes[0][3] / 2], atol=1e-7)


def test_steady_work_control():
    data = json.loads(m.OUT.read_bytes())
    states, (a, b) = m.r.f.st.src.inputs()
    # Determine mixing using local sign scores, separately from the rounded repeats.
    r, u, h = (states[k] for k in ("reference", "uniform", "second_harmonic"))
    score = m.r.f.price
    fraction = (score(r).sum() - score(h).sum()) / (score(u).sum() - score(h).sum())
    rho = fraction * u + (1 - fraction) * h - r
    assert abs(score(rho).sum()) < 1e-11
    assert abs(b @ a @ rho @ a.conj().T @ b.conj().T - rho).max() < 1e-11
    for n in range(5):
        v = m.r.channels(rho)[:, -3:].sum(axis=1)
        x, y = v[0], v[3]
        assert (
            max(
                abs(np.array([x, y]) - np.array(data["matched_odd_change"][n]) / m.UNIT)
            )
            < 1e-8
        )
        assert abs(9 * x + 4 * y) < 1e-11
        assert 0.02696 < np.pi / 2 * (x + y) < 0.02697
        assert (
            abs(np.pi / 2 * (x + y) - data["matched_action_change"][n] / m.UNIT) < 1e-8
        )
        # Reflect the path after each visit so the upcoming end is always first.
        idx = np.arange(243).reshape((3,) * 5).T.ravel()
        rho = (a @ rho @ a.conj().T)[np.ix_(idx, idx)]
