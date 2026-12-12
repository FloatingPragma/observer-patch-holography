"""Independent Green, detector and causal response checks."""

import json
import numpy as np
from scipy.integrate import solve_ivp
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous.flight import (
    packet as p,
)

DATA = json.loads((p.HERE / "traces.json").read_text())


def test_green_and_row_width():
    # Solve the driven finite row equation with outgoing boundary values.
    nu = 0.1
    expected = p.strengths(nu)["cold"][0]
    np.testing.assert_allclose(
        expected, p.HEIGHT / p.C * p.r.UNIT * p.r.derived(nu)[0][0]
    )
    errs = []
    for row in DATA["green"]:
        step = row["step"]
        q = 2 * np.arcsin(np.sin(step * nu / 2) / (np.sqrt(2) * p.H))
        factor = np.exp(1j * q)
        op = (
            np.diag(np.ones(8), k=1)
            + np.diag(np.ones(8), k=-1)
            - 2 * np.cos(q) * np.eye(9, dtype=complex)
        )
        op[0, 0] += factor
        op[-1, -1] += factor
        right = np.zeros(9, complex)
        for a in p.r.g.U:
            b = a @ p.r.g.B
            link = (1 - factor ** a[1]) / (8 * np.sin(q / 2) ** 2)
            j = (
                step
                * nu**2
                * p.r.P**2
                * p.r.ETA
                * p.r.derived(nu)[0][0]
                * b[0] ** 2
                * link
                / (6 * p.KAPPA)
            )
            right[4] -= j / (2 * p.H)
            right[4 + a[1]] += j / (2 * p.H)
        actual = np.linalg.solve(op, right)[-1] * factor ** (-4)
        np.testing.assert_allclose(actual, 1j * nu * row["phase"], atol=1e-16)
        errs.append(abs(row["phase"] / expected - 1))
    assert max(np.array(errs)[1:] / errs[:-1]) < 0.251


def test_pulse_observers():
    for row in DATA["tests"]:
        measured = row["predictions"]["cold"]
        assert measured["clock"] > measured["phase"] > 0 and measured["angle"] < 0
        assert row["predictions"]["isolated"]["angle"] == 0
        assert (
            row["predictions"]["dimer"]["angle"]
            > 0
            > row["predictions"]["dimer"]["clock"]
        )
        for key in ("clock", "angle"):
            for replay in (
                measured["time_domain"],
                row["retarded"]["source"],
                row["retarded"]["with_imaginary"],
            ):
                np.testing.assert_allclose(replay[key], measured[key], atol=1e-13)
            assert abs(row["retarded"]["imaginary"][key]) < 1e-13
        assert row["retarded"]["imaginary"]["relative_norm"] > 1e-5
        near = np.array(row["first"]) @ [1, 1j]
        far = np.array(row["second"]) @ [1, 1j]
        np.testing.assert_allclose(near, far * p.BETA, atol=1e-20)
        base = np.array(row["incident"]) @ [1, 1j]
        times = np.array(row["clock_axis"])
        # The saved trace is decimated. The time moment remains recoverable.
        dt = 2 * np.vdot(times * base, near).real / np.vdot(base, base).real
        np.testing.assert_allclose(dt, measured["clock"], rtol=5e-7)


def test_phase_and_population_controls():
    t = np.arange(-500, 501, dtype=float)
    m = np.exp(-(t**2) / 2000 - 0.12j * t)
    tilt = (t / 1000 + 0.12j) * m
    angle = 0.07
    delay = 0.34
    first = tilt * delay
    second = first + tilt * (p.BETA - 1) / p.C * angle
    obs = p.readings(t, m, tilt, first, second)
    np.testing.assert_allclose([obs["angle"], obs["clock"]], [angle, delay], atol=1e-14)
    # An arbitrary constant phase is not a pulse delay.
    obs = p.readings(t, m, tilt, 1j * m, 1j * m)
    assert abs(obs["clock"]) < 1e-14 and abs(obs["angle"]) < 1e-14
    # The same positive amplitude at both stations suppresses direction change.
    # Additional coverage can reverse its sign.
    for multiplier in (1, p.BETA, 2):
        b = p.readings(t, m, tilt, first, first * (multiplier / p.BETA))
        assert np.sign(b["angle"]) == np.sign(multiplier - p.BETA)


def test_integral_vs_differential_equation():
    q = np.diag([-1, 0, 1])
    h = np.array([[1, 0.4, 0], [0.4, 0, 0.4], [0, 0.4, 1]])
    initial = np.array([[0.1, 1j, 1], [-1j, 0.7, 0.1], [1, 0.1, 0.2]], complex)
    t = np.linspace(-9, 10, 51)
    nu = np.array([0.04, 0.11, 0.14])
    weights = np.array([0.1, 0.5, 0.4])

    def rhs(x, state):
        r, s = state.reshape(2, 3, 3)
        pilot = np.exp(-1j * x * nu) @ weights
        return (
            -1j * np.stack([h @ r - r @ h, h @ s - s @ h - pilot * (q @ r - r @ q)])
        ).ravel()

    init = np.stack([initial, initial * 0]).ravel()
    states = solve_ivp(
        rhs, [t[0], t[-1]], init, t_eval=t, rtol=2e-12, atol=2e-14
    ).y.T.reshape(-1, 2, 3, 3)
    direct = np.einsum("ij,tji->t", 1j * (h @ q - q @ h), states[:, 1])
    np.testing.assert_allclose(
        p.causal.evolve(h, q, initial, t, nu, weights), direct, atol=2e-10
    )
