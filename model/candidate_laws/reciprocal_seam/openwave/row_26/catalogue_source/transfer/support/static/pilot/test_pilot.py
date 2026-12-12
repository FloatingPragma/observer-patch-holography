"""Independent dynamic, static variational and entropy checks."""

import json

import numpy as np
import pytest

from . import read as m


@pytest.fixture(scope="module")
def chart():
    return m.fixture()


def test_receipt():
    assert json.loads(json.dumps(m.run())) == json.loads(
        (m.HERE / "readings.json").read_text()
    )


def test_motion(chart):
    _, (links, owners, d, c, _), P, B, A = chart
    # Independent propagation with a changing common field. Keep every
    # neighbouring face, including the one past the old boundary.
    area = np.array(
        [
            len(x)
            for path in (m.r.leak.halo.PARENT, m.r.leak.halo.HALO)
            for x in json.loads(path.read_bytes())["faces"]
        ]
    )
    C = np.array(c, float)
    P = np.array(P, float)
    h = np.zeros(len(area))
    h[:2] = [1, -1]
    x = -np.array(d.T, float) @ np.array([int(i in m.r.MAIN) for i in owners])
    x += C[:, 6] - 2 * C[:, 7]
    gains = np.array([0.7, 1.3, 1.1, 1.5, 0.9, 0.8])
    G = 1 + np.abs(P) @ (gains - 1)

    def step(e):
        y = h - C.T @ (G * e) / (3 * area)
        return e + C @ y / 3, area * y

    e0, f0 = step(x)
    for group in m.GROUPS:
        pulse = np.zeros(len(links))
        for i in group:
            a, b = m.r.WORD[i]
            pulse[links.index(tuple(sorted((a, b))))] = 1 if a > b else -1
        e, f = step(x + pulse)
        assert np.count_nonzero(abs(f - f0) > 1e-12) == 6
        for i in group:
            ends = np.flatnonzero(C.T @ P[:, i])
            assert len(ends) == 2
            estimate = 9 * (1 - P[:, i] @ (e - e0)) / np.sum(1 / area[ends])
            assert abs(estimate - gains[i]) < 1e-12
            np.testing.assert_allclose(3 * np.abs((f - f0)[ends]), gains[i], atol=1e-12)


def test_static_derivative(chart):
    _, (_, owners, d, _, _), P, B, A = chart
    # Re-minimize on the connected 284-link graph, at each fixed charge.
    # This tests the derivative at the common unperturbed gradient.
    D = np.array(d, float)
    first = -D.T @ np.array([int(i in m.r.MAIN) for i in owners])
    p = np.array(P, float)
    charges = D[:-1] @ np.stack((first, first + p.sum(axis=1)), axis=1)

    def energy(h):
        grounded = (D[:-1] / (1 + h)) @ D[:-1].T
        potential = np.linalg.solve(grounded, charges)
        prices = (potential * charges).sum(axis=0) / 36
        return prices[1] - prices[0]

    assert abs(energy(0) - 1 / 6) < 1e-13
    for g in [*np.eye(6, dtype=int), np.array([1, -2, 3, -4, 5, -6])]:
        direction = np.abs(p) @ g
        # Also vary all remaining diagonal coefficients.
        direction[np.abs(p).sum(axis=1) == 0] = 0.22
        eps = 1e-5
        response = (energy(eps * direction) - energy(-eps * direction)) / (2 * eps)
        _, pilot = m.predict(B, A, [int(v) + 10 for v in g])
        assert abs(response - float(sum(pilot) - 60) / 36) < 1e-8


def test_non_diagonal_control(chart):
    _, (_, owners, d, c, _), P, _, _ = chart
    D = np.array(d, float)
    C = np.array(c, float)
    low = -D.T @ np.array([int(i in m.r.MAIN) for i in owners])
    high = low + np.array(P, float).sum(axis=1)
    u = D[owners.index(919)]
    delta = np.outer(u, u)
    assert not np.any(C.T @ delta)
    assert high @ delta @ high - low @ delta @ low == -1
    # Neighbouring diagonal-only control, detectable by a pilot.
    assert np.any(C.T @ np.diag(u * u) @ np.array(P, float))


def test_even_bit():
    def entropy(p):
        return -p * np.log(p) - (1 - p) * np.log1p(-p)

    assert abs(entropy(0.5 + 0.01) - entropy(0.5 - 0.01)) < 1e-15
    assert entropy(0.25 + 0.01) > entropy(0.25 - 0.01)


def test_sector_phase():
    # Physical raw phase counts distinguish a donor price that is invisible
    # to both one-count field pilots and charge-difference calibration.
    from cmath import exp, phase

    banks = json.loads((m.HERE.parent / "beat" / "readings.json").read_text())
    row = next(r for r in banks["contacts"] if r["centres"] == list(m.r.MAIN))
    n = 18

    def signal(entry, k):
        a, b = entry["banks"][banks["counts"].index(k)]
        return 64 * complex(
            a / banks["denominator"] - 0.5, b / banks["denominator"] - 0.5
        )

    def response(entry):
        return signal(entry, n) / signal(entry, 0)

    a, b = map(response, row["calibrations"][:2])
    assert abs(-3 * phase(a) / n - 1 / 6) < 1e-8
    multiplier = exp(1j * n / 216)
    assert abs((b * multiplier) / (a * multiplier) - b / a) < 1e-12
    assert abs(-3 * phase(a * multiplier) / n - 11 / 72) < 1e-8
