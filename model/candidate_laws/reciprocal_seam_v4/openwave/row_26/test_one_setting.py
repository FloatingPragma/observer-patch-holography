"""Independent moment, detector, one-question and sampling checks."""

import json
from math import exp, pi, sqrt

import numpy as np

from . import one_setting as os


def test_half_turns_and_fourth_moment():
    h = os.charts.booked_generators()[:, :3, :3]
    n = (h - h.conj()).imag[:, [2, 0, 1], [1, 2, 0]]
    np.testing.assert_allclose(n.T @ n, 4 * np.eye(3), atol=1e-13, rtol=0)
    eye = np.eye(3)
    want = sum(
        np.einsum(order + "->ijkl", eye, eye) for order in ("ij,kl", "ik,jl", "il,jk")
    )
    np.testing.assert_allclose(
        15 * np.einsum("pi,pj,pk,pl->ijkl", n, n, n, n) / 12, want, atol=1e-13, rtol=0
    )
    for i, a in enumerate(n):
        k = os.pair(i, 6)
        np.testing.assert_allclose(
            k[:3, :3], 2 * np.outer(a, a) - eye, atol=1e-13, rtol=0
        )
        np.testing.assert_allclose(k[3:, 3:], -np.eye(2), atol=1e-13, rtol=0)


def test_filter_and_reversal():
    sheet = os.cp.guide.registration()["1235"]
    h = os.charts.booked_generators()[:, :3, :3]
    for steps in os.STEPS:
        for arm in os.ARMS:
            route = os.settings(steps, arm, sheet)
            means = os.responses(steps, arm, sheet)
            for j, ref in enumerate((2, 3)):
                v = route @ route[ref].conj().swapaxes(1, 2)
                rho = v[:, :, None] @ h @ v[:, :, None].conj().swapaxes(-2, -1)
                sign = np.einsum("eqmij,mji->eqm", rho, h - h.conj()).real.mean(
                    axis=(1, 2)
                )
                np.testing.assert_allclose(sign, means[j], atol=2e-13, rtol=0)
            np.testing.assert_allclose(
                means[1, 4], os.average(np.cos(steps * pi / 6)), atol=1e-13, rtol=0
            )
    arr = os.ratio(1, np.linspace(0, 4, 101))
    assert np.all(np.diff(arr) > 0)
    np.testing.assert_allclose(
        [os.ratio(6, s) for s in os.SQUARES.values()],
        [11 / 25, 11 / 25, 0.5],
        atol=1e-13,
        rtol=0,
    )


def test_dephase_and_sampling():
    saved = json.loads(os.OUT.read_text())
    replay = os.report()
    assert saved["names"] == replay["names"] and saved["manifest"] == replay["manifest"]
    assert saved["shots"] == os.SHOTS and saved["mean_error"] == os.ERROR
    assert 48 * exp(-os.SHOTS * (os.ERROR - 1e-10) ** 2 / 2) < 0.001
    sheet = os.cp.guide.registration()["1235"]
    s, _, x, seats = os.cp.guide.open_guide(sheet, [3], [1])
    gates = os.cp.guide.gates(s)
    for k in range(6):
        x = os.cp.guide.advance(gates[k % 3], x)
    u = os.cp.cb.ID[::-1] / 20
    yes = seats[:, 4] == 1

    def signed_rates(x):
        amp = os.cp.guide.advance(gates[0], x)
        return np.diag(amp @ u @ amp.conj().T).real @ (seats == 1)

    delta = signed_rates(x)
    d = saved["transfer_to_4"]
    np.testing.assert_allclose(delta, [0, 0, 0, d, -d, 0, 0], rtol=0, atol=2e-14)
    np.testing.assert_allclose(
        signed_rates(x * yes[:, None]) + signed_rates(x * (~yes[:, None])),
        0,
        rtol=0,
        atol=2e-14,
    )
    for k, table in saved["panels"].items():
        for arm, row in table.items():
            check = replay["panels"][k][arm]
            means = 2 * np.array(row["positive_counts"]) / os.SHOTS - 1
            np.testing.assert_allclose(
                means, check["signed_means"], atol=os.ERROR, rtol=0
            )
            np.testing.assert_allclose(
                row["signed_means"], check["signed_means"], atol=2e-13, rtol=0
            )
            lo, hi = os.interval(row["positive_counts"])
            np.testing.assert_allclose(
                [lo, hi], row["ratio_interval"], atol=2e-12, rtol=0
            )
            assert lo < check["ratio"] < hi
            if k == "1":
                np.testing.assert_allclose(
                    row["square_interval"],
                    [os.solve(lo), os.solve(hi)],
                    rtol=0,
                    atol=1e-12,
                )
                assert os.solve(lo) < os.SQUARES[arm] < os.solve(hi)
        assert (
            table["native"]["ratio_interval"][1] < table["planar"]["ratio_interval"][0]
        )
    assert (
        abs(saved["panels"]["1"]["native"]["ratio"] - os.ratio(1, 2 + 2 / sqrt(5)))
        < 1e-12
    )


def test_finite_angle_depends_on_word_orientation():
    """Using the opposite port instead of the inverse has the same tangent only."""

    def contrast(theta, invert):
        matrices = []
        for q in range(12):
            b = os.pair(q, 6)

            def g(p):
                a = os.charts.pulse(p, theta) @ os.charts.pulse(
                    os.charts._opposites()[p], -theta
                )
                return (a @ b @ a.conj().T @ b.conj().T)[:3, :3]

            matrices.append((g(3).conj().T if invert else g(0)) @ g(1))
        return np.trace(np.array(matrices), axis1=-2, axis2=-1).real.mean() / 3

    theta = np.arange(12) * pi / 6
    j = np.arange(1, 12)
    w = np.r_[-73 / 6, (-1.0) ** (j + 1) / (2 * np.sin(j * pi / 12) ** 2)]
    values = np.array(
        [[contrast(t, invert) for t in theta] for invert in (True, False)]
    )
    assert abs(values[0, 6] - values[1, 6]) > 0.01
    np.testing.assert_allclose(
        -9 / 16 * values @ w, os.SQUARES["native"], rtol=0, atol=2e-12
    )
