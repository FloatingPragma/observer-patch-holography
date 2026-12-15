"""Local signed instruments and finite coherent path controls."""

import json
from math import comb, pi

import numpy as np

from . import probe_change as p
from . import signed_cone as s


def instrument(profile):
    # Columns for one colour 2 or none. Send local 1-3 rotations with both signs.
    n, pad = p.SIZE + 1, p.START
    out = np.zeros((s.LAGS, n, n), complex)
    for i, weight in enumerate(profile, pad):
        if not weight:
            continue
        available = np.arange(n) != i
        for angle, coeff in ((pi / 4, 1.0), (pi / 2, (1 - np.sqrt(2)) / 2)):
            for sign in (-1, 1):
                z = np.zeros((n, n, n), complex)
                z[:, p.EMPTY, :] = np.eye(n)
                z[available, p.EMPTY, :] *= np.cos(angle)
                z[available, i, :] = -1j * sign * np.sin(angle) * np.eye(n)[available]
                for j in range(s.LAGS):
                    z = p.advance(z, 2 * j, 2 * j + 2)
                    read = (
                        2
                        * z[:, p.EMPTY, :].conj().T
                        @ np.einsum("a,iak->ik", profile, z[:, pad : pad + 4, :])
                    )
                    out[j] += 1j * sign * weight * coeff * read / 2
    return out


def test_ordered_product_from_local_signs():
    centre, origin, pulse, price = s.source.packet()
    record = json.loads(s.OUT.read_bytes())
    assert record["centre"] == centre
    assert abs(record["M"] - price) < 1e-10
    b = np.vdot(pulse, pulse).real
    assert abs(record["b"] - b) < 1e-13
    lag0, tangent = s.taps(pulse, origin)
    window = slice(origin - p.START, origin - p.START + p.SIZE)
    for lag, (e, d) in enumerate(
        zip(instrument(s.guide.E), instrument(s.guide.D), strict=True)
    ):
        light = e[-1, -1] * d[-1, -1]
        np.testing.assert_allclose(
            light, s.guide.theory(4)[lag + 1], atol=3e-14, rtol=0
        )
        left, right = [a[-1, -1] * np.eye(len(pulse)) for a in (e, d)]
        left[window, window] = e[:-1, :-1]
        right[window, window] = d[:-1, :-1]
        change = np.vdot(pulse, left @ pulse @ right.T) - b * light
        assert abs(light - lag0[lag]) < 2e-14 and abs(change - tangent[lag]) < 2e-14
        assert abs(complex(*record["slope"][lag]) - change) < 1e-13
        assert abs(complex(*record["blank"][lag]) - light) < 1e-13
        assert (
            abs(record["front_at_unit_load"][lag] + 2 * (light + change / (1 + b)).imag)
            < 1e-12
        )
    assert abs(lag0[1] - 4 * lag0[2]) < 1e-14
    assert abs(tangent[1] - 4 * tangent[2]) > 0.003
    assert record["front_at_unit_load"][3] < -6e-5


def test_router_and_bound():
    # Direct coherent mixing of path labels, including all occupied subsets by size.
    for k in (3, 8, 64):
        flat = np.ones(k) / np.sqrt(k)
        bounce = 2 * np.outer(flat, flat) - np.eye(k)
        proba = np.zeros((4, k + 1))
        for m in range(k + 1):
            v = flat.copy()
            for d in range(1, 5):
                v[:m] *= -1
                v = bounce @ v
                rate = 1 - (v @ flat) ** 2
                assert abs(rate - s.dark(k, d, m)) < 2e-14
                proba[d - 1, m] = max(0, rate)
        for a in (0.0001, 0.05, 0.3, 1.0):
            law = np.array([comb(k, m) * a**m / (1 + a) ** k for m in range(k + 1)])
            for d, r in enumerate(proba @ law, 1):
                assert 0 <= r <= s.limit(d, a) + 2e-14
    record = json.loads(s.OUT.read_bytes())
    run = s.report()
    for row, other in zip(record["control"], run["control"], strict=True):
        for key, value in row.items():
            assert abs(value - other[key]) < 1e-13
        assert 0 < row["dark_slope"] <= row["upper_slope"]
    assert (
        abs(record["maximum_event_shift_t1_dN"] - run["maximum_event_shift_t1_dN"])
        < 1e-16
    )
    assert 0 < record["maximum_event_shift_t1_dN"] < 6.29e-7


def test_chebyshev_endpoint_interpolation():
    # Test the extremal polynomial argument on unequal rational launch angles.
    for d, n in ((1, 1), (3, 2), (7, 3)):
        k = 2 * d * n
        nodes = np.cos(np.arange(k + 1) * pi / k)
        for a in (0.15, 0.6, 0.97):
            x = np.cos(a * pi / k)
            weights = []
            for j, node in enumerate(nodes):
                other = np.delete(nodes, j)
                weights.append(np.prod((x - other) / (node - other)))
            diff = np.eye(1, k + 1)[0] - weights
            assert min(diff * (-1) ** np.arange(k + 1)) >= 0
            assert abs(sum(abs(diff)) / 2 - np.sin(a * pi / 2) ** 2) < 3e-12


def test_direction_gain_control():
    # Keep the same random direction choice in two independent comparisons.
    leak = 0.025
    t = 0.01
    theta = np.arccos(1 - leak * t)
    direct = []
    held = []
    for sign in (-1, 1):
        rotation = np.array(
            [
                [np.cos(theta), -sign * np.sin(theta)],
                [sign * np.sin(theta), np.cos(theta)],
            ]
        )
        same = rotation.T @ rotation
        np.testing.assert_allclose(same, np.eye(2), rtol=0, atol=1e-14)
        direct.append(rotation[0, 0])
        held.append(rotation[1, 0])
    assert abs(np.mean(direct) - (1 - leak * t)) < 1e-14
    assert np.mean(held) == 0
    assert abs(np.mean(np.square(held)) - (2 * leak * t - (leak * t) ** 2)) < 1e-14
