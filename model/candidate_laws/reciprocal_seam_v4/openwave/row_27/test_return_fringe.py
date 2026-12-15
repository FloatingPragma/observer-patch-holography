"""Two independent checks of V's local timing and coherent-launch comparison."""

import json
from math import pi
import numpy as np

from . import return_fringe as f


def test_local_clock():
    # An invariant input lets us discard the pulses and compute the surviving
    # cross terms directly in the six-order representation.
    u = f.rc.ordered_gate()
    a, b, c, d = u[18:, 18:], u[18:, :18], u[:18, 18:], u[:18, :18]
    local = f.pulse_records(u)
    values = {}
    for name, z in f.rc.ARMS.items():
        rho = f.rc.weight(z)
        earlier, away = a, c
        harmonics = []
        for _ in range(2, 6):
            later = b @ away
            harmonics.append(np.trace((earlier @ a).conj().T @ later @ rho))
            earlier, away = later, d @ away
        second, time = local[name]
        x, y = f.isolate(second), f.isolate(time)
        assert abs(x - harmonics[0]) < 1e-14
        assert abs(y + np.arange(4, 0, -1) @ harmonics) < 2e-13
        assert abs(x) > 0.131 and abs(y / x) < 3.94
        assert (
            abs(f.isolate(3 * time + 5) / f.isolate(2 * second + 1) - 1.5 * y / x)
            < 2e-13
        )
        values[name] = y / x
    assert np.ptp([s for s, _ in local.values()], axis=0).max() < 1e-14
    assert values["selected"].imag > 0.006 and values["remaining"].imag < -0.0046
    eps = 4.75e-5
    assert eps * (1 + 3.94) / (0.131 - eps) < 0.0018


def test_delay_and_frequency():
    u = f.rc.ordered_gate()
    data = f.records(u)
    g = pi / 4
    delta = 1 / 216
    w = np.hypot(g, delta)
    scale = np.exp(-1j * (g + delta))
    left = scale * (np.cos(w) - 1j * delta * np.sin(w) / w)
    r = scale * (np.cos(w) + 1j * delta * np.sin(w) / w)
    h = scale * 1j * g * np.sin(w) / w
    e = np.exp(-2j * delta)
    pair = (1 + 1j / 3) / (1 + 1j)
    clock = h**2 * e**2 * abs(r) ** 2 * pair

    second, _ = f.pulse_records(u)["blank"]
    local = h**2 * e**2 * abs(r) ** 2 * np.conj(r * pair)
    assert abs(f.isolate(second) - local) < 1e-13

    # Direct reflection and its angular derivative on a frequency grid.
    a, b, c, d = u[18:, 18:], u[18:, :18], u[:18, 18:], u[:18, :18]
    total = np.zeros_like(a)
    first = np.zeros_like(a)
    grid = 512
    for x in np.exp(2j * pi * np.arange(grid) / grid):
        resolvent = np.linalg.inv(np.eye(len(d)) - x * d)
        transfer = x * a + x**2 * b @ resolvent @ c
        derivative = transfer + x**2 * b @ resolvent @ resolvent @ c
        assert abs(transfer.conj().T @ transfer - np.eye(6)).max() < 2e-12
        q = transfer.conj().T @ derivative
        total += q / grid
        first += q / x / grid
    for z in f.rc.ARMS.values():
        rho = f.rc.weight(z)
        hits, delay = f.read(data, z)
        expected = (
            e**8 * left * (1 / 3 - 4j / 9 - 1j * z) + left * r * (e**5 + e**2) * pair
        )
        assert abs(f.harmonic(hits[:, 1]) - clock) < 1e-13
        assert abs(delay.mean() - 4) < 1e-12
        assert abs(f.harmonic(delay) - expected) < 1e-12
        # Grid errors only. The mean and first harmonic are also derived analytically.
        assert abs(np.trace(total @ rho) - 4) < 1e-8
        assert abs(np.trace(first @ rho) - expected) < 1e-8


def test_receipt():
    actual = f.report()
    saved = json.loads(f.OUT.read_bytes())

    def check(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for k in a:
                check(a[k], b[k])
        else:
            np.testing.assert_allclose(a, b, rtol=0, atol=1.01e-10)

    for key in ("groups", "predicted_high_minus_low", "two_drives_local_then_delayed"):
        check(actual.pop(key), saved.pop(key))
    assert actual == saved


def test_entropy_units():
    # Use the labelled drives rather than the hard-coded sector directions.
    coeff = f.units.coefficients()
    vectors = np.array(f.units.axes()["drive_for_unit_step"], dtype=float)
    np.testing.assert_allclose(
        np.array(coeff, dtype=float) @ vectors, np.eye(4) / 6000, atol=1e-16
    )
    axes = np.array(f.units.readings(), dtype=float) @ vectors
    u = f.rc.ordered_gate()
    data = f.two_drives(u, f.records(u))
    a, b, c, d = u[18:, 18:], u[18:, :18], u[:18, 18:], u[:18, :18]
    echoes = [a]
    for j in range(4):
        echoes.append(b @ np.linalg.matrix_power(d, j) @ c)

    def pair(rho):
        raw = [
            np.trace((x @ a).conj().T @ y @ rho)
            for x, y in zip(echoes[:-1], echoes[1:], strict=True)
        ]
        return np.array([raw[0], -np.arange(4, 0, -1) @ raw])

    def delay(rho):
        # The second-bin reference and the uncapped first delay harmonic.
        return np.array(
            [
                np.trace(a.conj().T @ b @ c @ rho),
                np.trace(np.kron(np.eye(3), rho) @ d),
            ]
        )

    for j, name in enumerate(("binary", "ternary")):
        dx, dw = axes[:2, j]
        dm = np.array([dx - 2 * dw / 3, 4 * dw / 3, -dx - 2 * dw / 3])
        drho = np.einsum("k,kij->ij", dm, f.units.doors.sectors())
        assert (
            abs(
                dm
                @ np.array(
                    [np.log(2) + 0.3 * np.log(3), np.log(2) / 2 + 0.375 * np.log(3), 0]
                )
                - np.log(j + 2) / 6000
            )
            < 1e-16
        )
        for i, read in enumerate((pair, delay)):
            x, y = read(f.rc.weight(0))
            dx, dy = read(drho)
            slope = ((dy * x - dx * y) / x**2).imag
            assert abs(slope - data[name]["slopes"][i]) < 1e-12
            assert abs(abs(dx) - data[name]["reference_motion"][i]) < 1e-12
            assert (2 * j - 1) * data[name]["high_minus_low"][i] > 7e-5
            assert (2 * j - 1) * slope > 3.5e-5
    # Uniform error per raw mean. Both signed contrasts survive.
    error = 4.75e-8
    assert 2 * error * (1 + 6.1) / (0.131 - error) < 6e-6
