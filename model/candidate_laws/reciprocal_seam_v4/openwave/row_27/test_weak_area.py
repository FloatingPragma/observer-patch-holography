"""Independent finite checks of the conditional comparison in weak_area.md."""

import json
from math import log1p
from pathlib import Path

import numpy as np
import sympy as sp

from .weak_clock import budget, marker, six

DATA = json.loads(Path(__file__).with_name("weak_clock.json").read_bytes())
ROOT = sp.sqrt(2)
C = {3: 7 - 2 * ROOT, 6: 70 * ROOT - 41}


def operator(n):
    dif = np.diff(np.eye(n), axis=0)
    return (2 - np.sqrt(2)) * np.eye(n) + (dif.T @ dif) / np.sqrt(2)


def test_green_formula_and_mirror_restriction():
    u = [sp.S.One, 2 * ROOT - 1]
    for _ in range(4):
        u.append(sp.expand(2 * ROOT * u[-1] - u[-2]))
    for n, c in C.items():
        assert u[n - 1] == c
        # M = H/g with end diagonals reduced by one.
        m = sp.eye(n) * 2 * ROOT
        m[0, 0] -= 1
        m[-1, -1] -= 1
        for i in range(n - 1):
            m[i, i + 1] = m[i + 1, i] = -1
        f = sp.Matrix(n, n, lambda i, j: u[min(i, j)] * u[n - 1 - max(i, j)])
        assert (m * f).expand() == sp.eye(n) * sp.expand((2 * ROOT - 1) * c - u[n - 2])
        ratios = np.array(f, float)[:, None, :] / np.array(f, float)[None, :, :]
        assert abs(np.sqrt((ratios.max(2) / ratios.min(2)).max()) - float(c)) < 1e-12
    fold = np.vstack((np.eye(3), np.eye(3)[::-1]))
    np.testing.assert_allclose(
        operator(6) @ fold, fold @ operator(3), atol=1e-15, rtol=0
    )


def test_clock_and_area_constants():
    for n, c in C.items():
        for d, row in zip(
            (4096, 2**16, 2**20), DATA["tube_bounds"][str(n)], strict=True
        ):
            # Opposite extrema in the two comparisons saturate the clock bound.
            idx = np.arange(n)
            dt = np.exp(log1p(2 / (d - 1)) * idx)
            for bins in (dt, 1 / dt):
                a, b = bins[:-1], bins[1:]
                np.testing.assert_allclose(d * abs(a - b), a + b, rtol=5e-10)
            for drift in (0, 1e-5):
                q = 2 * np.log(dt) + np.linspace(-drift, drift, n)
                expected = [
                    float(c),
                    2 * log1p(2 / (d - 1)),
                    np.ptp(q),
                    (2 * float(c) - 1) * np.ptp(q),
                ]
                values = budget(d, n, drift)
                for result in [values, row] if not drift else [values]:
                    np.testing.assert_allclose(
                        [
                            result[key]
                            for key in (
                                "green_cross_root",
                                "edge",
                                "lapse_spread",
                                "log_area",
                            )
                        ],
                        expected,
                        atol=2e-13,
                        rtol=0,
                    )


def test_profiles_volume_and_unseen_alternation():
    h = operator(6)
    for row in DATA["synthetic"]:
        n = np.asarray(row["lapse"])
        r = np.sqrt(row["end_ratio"]) * np.array(
            [1, 1, 1 + row["offset"], 1 + row["offset"], 1, 1]
        )
        np.testing.assert_allclose(
            h @ r, (2 - np.sqrt(2)) * n**2 * r, atol=1e-15, rtol=0
        )
        assert abs(n @ (r * r) - 6) < 1e-13
        spread = np.ptp(np.log(n))
        assert abs(spread - row["required_log_spread"]) < 1e-14
        assert (spread > budget(4096, 6)["lapse_spread"]) == (row["offset"] != 0)
        assert np.ptp(np.log(r)) <= (float(C[3]) - 1) * spread + 1e-14
        assert np.max(abs(2 * np.log(r))) <= (2 * float(C[3]) - 1) * spread + 1e-14
        # If proper bin lengths track N exactly, assigned bins all agree.
        assert np.ptp(n / n) == 0
        base = 2 ** (-0.25) * r**2
        shifted = base * 1.2 ** np.array([1, -1] * 3)
        assert abs(shifted[0] / base[0] - 1.2) < 1e-14
        np.testing.assert_allclose(
            shifted[:-1] * shifted[1:], base[:-1] * base[1:], rtol=1e-14
        )


def test_unfolded_equal_ends_and_unfixed_scale():
    # Opposite shallow gradients. Both compare to the same proper bins.
    d = 4096
    n = np.exp(log1p(2 / (d - 1)) * np.arange(6))
    h = operator(6)
    eigen, basis = np.linalg.eigh(h / np.outer(n, n))
    r = abs(basis[:, 0]) / n
    r *= np.sqrt(6 / (n @ (r * r)))
    parity = np.array([1, -1] * 3)

    def check(lapse, gain, mass2, volume):
        np.testing.assert_allclose(
            h @ gain, mass2 * lapse**2 * gain, atol=5e-15, rtol=0
        )
        assert abs(lapse @ (gain * gain) - volume) < 1e-13
        # Enforce equal end areas, without assuming a symmetric lapse.
        t = (gain[-1] / gain[0]) ** 2
        area = 2 ** (-0.25) * gain**2 * t ** (parity / 2)
        assert abs(area[-1] - area[0]) < 1e-14
        return area

    a = check(n, r, eigen[0], 6)
    b = check(n[::-1], r[::-1], eigen[0], 6)
    assert abs(a[1] - b[1]) > 1e-4
    spread = np.ptp(np.log(n[::-1] / n))
    assert abs(spread - budget(d, 6)["lapse_spread"]) < 1e-15
    assert np.max(abs(np.log(b / a))) <= (3 * float(C[6]) - 2) * spread
    # Zero relative change of clock rates. The two calibration terms add.
    other = check(n / 2, np.sqrt(6) * r, 4 * eigen[0], 18)
    np.testing.assert_allclose(np.log(other / a), np.log(2) + np.log(3), rtol=1e-14)


def test_independent_phase_reference_and_local_frequency_control():
    # Synthetic illustration only. Arbitrary stable local gains and common
    # drift in proper frequency, with record widths identical in the chart.
    sites = np.arange(6)
    gain = (2 + sites) ** 2
    initial = 0.07 * gain
    for row in DATA["synthetic"]:
        tau = np.asarray(row["lapse"])
        changed = 0.13 * gain * tau
        for count in (3, 6):
            x, y = initial[:count], changed[:count]
            drift = np.ptp(np.log(tau[:count]))
            j = np.log((y / y[0]) / (x / x[0]))
            assert abs(np.ptp(j) - drift) < 1e-14
            # Worst error directions for the extremal measured pair.
            eps = 1e-5
            sign = np.ones(count)
            sign[j.argmin()] = -1
            noisy = np.log(y * np.exp(eps * sign) / (x * np.exp(-eps * sign)))
            assert abs(np.ptp(noisy - noisy[0]) - drift - 4 * eps) < 1e-14
        # A site-dependent frequency proportional to 1/tau hides all drift,
        # just like a phase increment prescribed per contact.
        assert np.ptp(np.log((changed / tau) / initial)) < 1e-14


def test_local_modular_clock_on_the_unprobed_arms():
    def marginal(rho, *sites):
        ids = np.moveaxis(six.GRID, sites, range(len(sites))).reshape(
            3 ** len(sites), -1
        )
        return np.einsum("ijk->ij", rho[ids[:, None], ids[None, :]])

    ref = np.eye(729) / 729
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    odd = (np.eye(9) - swap) / 2
    for j in range(5):
        pair = marginal(ref, j, j + 1)
        np.testing.assert_allclose(pair, np.eye(9) / 9, atol=1e-15, rtol=0)
        assert abs(np.trace(pair @ odd) - 1 / 3) < 1e-15
    for name, row in DATA["odd_slopes"].items():
        change = marker(name)
        # Check invariance on the one-marker block where the perturbation lives.
        ids = 3 ** np.arange(5, -1, -1)
        block = change[np.ix_(ids, ids)]
        assert np.count_nonzero(change) == np.count_nonzero(block)
        for u in (six.A, six.B):
            np.testing.assert_allclose(
                u @ block @ u.conj().T, block, atol=1e-16, rtol=0
            )
        for j in range(6):
            assert not np.any(marginal(change, j))
        slopes = np.array(
            [np.trace(marginal(change, j, j + 1) @ odd) for j in range(5)]
        )
        np.testing.assert_allclose(slopes, row["initial"], atol=1e-16, rtol=0)
        if name in ("inner", "even_inner"):
            sign = 1 if name == "inner" else -1
            np.testing.assert_array_equal(slopes / 128, sign * np.eye(5)[2] / 768)
