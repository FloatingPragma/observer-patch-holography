"""The detector, the stationary domain and the static metric derivative."""

import json

import numpy as np

from . import six_radii as s, work_metric as w


def close(a, b, tol=2e-13):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def test_receipt_and_pressure():
    receipt = json.loads(w.OUT.read_bytes())
    assert receipt == w.report()
    for name, rho in w.inputs():
        arm = receipt["arms"][name]
        for u in (s.A, s.B):
            close(u @ rho @ u.conj().T, rho)
        # Independent contact formula for the centred components.
        q, _, pressure, _, _ = s.scores(rho)
        close(q, s.scores(rho, 0)[0])
        target = (q, (pressure + s.scores(rho, 0)[2]) / 2)
        close(np.array(arm["energy_pressure"]) / w.SCALE, target)
        plus_minus = np.array(arm["pulse"]) / w.SCALE
        a, b, ab, ba = (plus_minus[:, 1] - plus_minus[:, 0]).T
        close(ab, ba)
        close((a + b + ab, ab), target)
        # An independent smaller rotation on three of the sites.
        z = w.marker(rho)
        for site in (0, 2, 5):
            close(w.pulse(z, site, np.pi / 12), plus_minus[site, 1] / 2)


def test_filter_and_stationarity_matter():
    for name in ("dephased", "outer"):
        z = w.marker(dict(w.inputs())[name])
        unfiltered = w.response(z, False)
        close(unfiltered[2, 1] - unfiltered[2, 0], [-1 / 3] * 4)
    # A single sharp launch violates the two layer condition.
    z = w.marker(np.diag([0, 0, 1, 0, 0, 0]))
    raw = w.response(z)
    assert np.max(abs(raw[:, 1, 2] - raw[:, 0, 2] - w.spatial(z)[1])) >= 0.49


def action(fields, lapse, length, area, rho):
    """Recompute the unvaried functional with displaced physical coefficients."""
    k = area * length / lapse
    g = area * lapse / length
    v = w.V * area * length * lapse

    def mean(square, coeff):
        return np.einsum(
            "tsj,jk,tsk,s->", square, rho, square.conj(), coeff
        ).real / len(square)

    return (
        mean(np.diff(fields, axis=0), k)
        - mean(fields[:-1], v)
        - mean(np.diff(fields[:-1], axis=1), np.sqrt(g[:-1] * g[1:]))
    ) / 2


def test_independent_strain_and_duration_variations():
    frames = w.impulses()
    arms = dict(w.inputs())
    for eps, alt in [(0, 1), (-0.1, 1.44), (0.1, 0.81)]:
        r = np.array([1, 1, 1 + eps, 1 + eps, 1, 1])
        lapse = np.sqrt(1 + w.G / w.V * (w.D @ r) / r)
        area = np.sqrt(w.G) * r**2 * alt ** (np.array([1, -1] * 3) / 2)
        length = r**2 * lapse / area
        reference = w.tube(frames, arms["dephased"], r)
        for name, rho in arms.items():
            got = w.tube(frames, rho, r)
            z = w.marker(rho)
            e, p = w.spatial(z)
            close(
                got - reference,
                np.stack([e - p] * 2) * w.G
                - w.G * np.outer(np.ones(2), [1, 2, 2, 2, 2, 1]) / 6,
            )
            if name == "alternating":
                close([e.sum(), p.sum()], [4, 2])
                close(got[0].sum(), 2)
                assert got[1].sum() / 2 >= w.G - 1e-13
            for i in range(6):

                def varied(n, strain):
                    return action(
                        frames / r[None, :, None],
                        lapse * np.exp(n * s.EYE[i]),
                        length * np.exp(strain * s.EYE[i]),
                        area,
                        rho,
                    )

                h = 1e-5
                close(
                    [
                        (varied(-h, 0) - varied(h, 0)) / (2 * h),
                        (varied(0, h) - varied(0, -h)) / (2 * h),
                    ],
                    got[:, i],
                    2e-10,
                )


def test_held_alternating_field_and_frequency():
    z = w.impulses() @ w.wall.SIGNS
    close(z[2:], -z[:-2])
    close(z @ w.D, 2 * z)


def test_intermediate_field_elimination_and_squared_recurrence():
    # Two steps at fixed endpoints. The intermediate equation has a null
    # vector, so keep its component fixed explicitly on this solvable family.
    x, y, z = w.impulses()[:3]
    matrix = w.G * (2 * s.EYE - w.D)
    kernel = np.outer(w.wall.SIGNS, w.wall.SIGNS) / 6
    perturb = np.outer(s.dif[1], s.dif[1])
    close(matrix @ y, x + z)
    close(matrix @ kernel, 0)
    close(perturb @ kernel, 0)
    # Squaring creates a coupling across 290 without changing the first variation.
    close((matrix @ perturb + perturb @ matrix)[1, 3], -w.G)
    arms = dict(w.inputs())

    def reduced(eps, rho):
        m = matrix + eps * perturb
        field = np.linalg.solve(m + kernel, x + z + kernel @ y)
        close(m @ field, x + z)
        return np.trace(rho @ field.conj().T @ (0.5 * m @ field - x - z)).real

    step = 1e-5
    for name, expected in (("dephased", 1 / 6), ("outer", 1 / 6), ("middle", 1 / 4)):
        rho = arms[name]
        close(np.trace(rho @ y.conj().T @ perturb @ y) / 2, expected)
        close((reduced(step, rho) - reduced(-step, rho)) / (2 * step), expected, 2e-10)


def test_genuine_lag_two_term_sign():
    z = w.impulses()
    arms = dict(w.inputs())
    contrast = arms["outer"] - arms["dephased"]
    # One real product per starting visit. No extra 1/2 in this convention.
    for a, b in zip(z[:-2], z[2:], strict=True):
        moment = (b[2] @ contrast @ a[2].conj()).real
        close(moment, -1 / 24)
        energy, pressure = 1 / 12, 1 / 12
        close([-energy / moment, pressure / moment], [2, -2])
