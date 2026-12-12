"""Independent checks of the flux label, finite energy and pressure support."""

import json
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parent


def modules():
    pytest.importorskip("flint")
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell.optical.standing import (
        regional,
        survey,
    )

    return regional, survey


def test_full_conditional_gaussian():
    # All faces, no orbit symmetry. Differentiate the entropy directly.
    reg, s = modules()
    n = 24
    x, y = np.indices((n, n)) * np.pi / n
    H = 4 * (np.sin(x) ** 2 + np.sin(y) ** 2 + np.sin(x - y) ** 2)
    H[0, 0] = 1
    X = np.sqrt((1 - H / 36) / H) / 2
    Y = 1 / (4 * X)
    X[0, 0] = Y[0, 0] = 0
    xy = np.array([x for o in reg.disk.axes(2) for x in o])
    index = tuple((xy[:, None] - xy).transpose(2, 0, 1))
    X, Y = [np.fft.ifft2(z).real[index] for z in (X, Y)]
    B, z = reg.m.features(xy, t=23)
    q = z - B / 6
    Q = q @ q.T / s.K
    P = B @ B.T / s.K
    basis = np.linalg.qr(np.ones((len(xy), 1)), mode="complete")[0][:, 1:]

    def entropy(occupancy):
        x = basis.T @ (X + occupancy * Q) @ basis
        y = Y + occupancy * P
        centre = y.sum()
        u = basis.T @ (y - np.outer(y.sum(axis=1), y.sum(axis=0)) / centre) @ basis
        L = np.linalg.cholesky(u)
        v = np.sqrt(np.linalg.eigvalsh(L.T @ x @ L))
        assert min(v) > 0.5
        return np.array(
            [
                np.sum((v + 0.5) * np.log(v + 0.5) - (v - 0.5) * np.log(v - 0.5)),
                np.log(centre) / 2,
            ]
        )

    with reg.ctx.workdps(70):
        got = reg.cut(2, reg.disk.kernels(n, 2))
    delta = 1e-7
    slope = (4 * entropy(delta) - 3 * entropy(0) - entropy(2 * delta)) / (2 * delta)
    np.testing.assert_allclose(slope, [got["canonical"], got["flux"]], rtol=2e-5)


def test_complete_energy():
    _, s = modules()
    from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.standing import (
        work,
    )

    side, crop = 32, 9
    result = s.full(side, crop, 13, 48)
    reference = work.total(side, crop, 13, 48)[0]
    np.testing.assert_allclose(result["local"], reference, rtol=1e-13)
    # All sites at once on a smaller chart. Explicitly price the cropped arms.
    x, y = np.indices((side, side)) - side // 2
    active = np.maximum(np.maximum(abs(x), abs(y)), abs(x + y)) <= crop
    B, z = s.m.features(np.column_stack([x[active], y[active]]), np_=13, na=48)
    Q = np.zeros((side, side, B.shape[1]))
    P = Q.copy()
    Q[active] = z - B / 6
    P[active] = B
    P[~active] = -B.sum(axis=0) / np.sum(~active)
    np.testing.assert_allclose(P.sum(axis=(0, 1)), 0, atol=1e-12)
    x, y = np.indices((side, side)) * np.pi / side
    L = 4 * (np.sin(x) ** 2 + np.sin(y) ** 2 + np.sin(x - y) ** 2)

    def power(a):
        return np.sum(abs(np.fft.fft2(a, axes=(0, 1), norm="ortho")) ** 2, axis=2)

    spectral = (power(Q) * L + power(P) * (1 - L / 36)) / 108
    clock = 2 * np.arcsin(np.sqrt(L) / 6)
    np.testing.assert_allclose(
        np.sum(spectral / np.sinc(clock / np.pi)), result["phase"], rtol=1e-13
    )


def test_pressure_from_crossings():
    _, s = modules()
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell.stress import (
        rim,
    )

    n = 32
    x, y = np.indices((n, n))
    k = 2 * np.pi * 3 / n
    phi = (np.cos(k * x) + np.cos(k * y) + np.cos(k * (x + y))) / 3
    ev = 8 * np.sin(k / 2) ** 2
    # Two independent standing quadratures. Numerical momentum transfer on
    # individual crossing bonds compared with a sum over interior faces.
    T = rim.pressure(phi / 6, phi) + rim.pressure(
        np.sqrt(1 / ev - 1 / 36) * phi, phi * 0
    )
    np.testing.assert_allclose(T.sum(axis=2), 0, atol=1e-13)
    for r in (3, 7, 10):
        mask = rim.chart(n)[0] <= r * r
        moment = rim.cuts(r, mask, T)["signed"]
        xy = np.argwhere(mask)
        field = np.pad(phi, 2, mode="wrap")
        predicted = np.sum(s.stress(field, xy + 2, ev)) / 3
        np.testing.assert_allclose(moment, predicted, rtol=1e-13)


def test_optical_calibration():
    _, s = modules()
    xy = np.array([[0, 0], [16, 0], [32, 0], [0, 48]])
    cost, var = s.prices(xy)
    np.testing.assert_allclose(cost[0, 0], 0.009359326775, atol=1e-12, rtol=0)
    reference = json.loads(s.opt.OUT.read_text())
    for j, v in enumerate(var[2:]):
        row = reference["radial"][j]
        radius = row["radius"]
        edge = radius * s.opt.contrast(v, 2) / (2 * s.H)
        np.testing.assert_allclose(edge, row["local"]["edge"], rtol=1e-12)
    # Independent integral using the optical-radius derivative, rather than
    # the endpoint subtraction. Different sampling order and node count.
    a, b = 16, 24
    t, w = np.polynomial.legendre.leggauss(32)
    r = (a + b) / 2 + (b - a) * t / 2

    def optical(r):
        profiles = s.m.profiles(np.column_stack((r, r * 0)))
        return s.opt.contrast(profiles**2 @ s.m.modes()[1], 2) / (2 * s.H)

    shift = 1e-4
    deriv = (optical(r + shift) - optical(r - shift)) / (2 * shift)
    np.testing.assert_allclose(
        -np.dot(w, r**3 * deriv) / (2 * (b + a)), s.average(a, b), rtol=5e-9
    )


def test_source_extent():
    data = json.loads((HERE / "survey.json").read_text())
    assert abs(data["total"]["local"] - 35.92372397) < 1e-8
    rows = data["windows"]
    assert all(r["ratio"] > 0.98 and r["ratio"] < 1.02 for r in rows)
    assert np.all(np.diff([r["score"] for r in rows]) > 0)
    assert all(0.9 < r["rim_phase"] / r["work_phase"] < 1.1 for r in rows)
    assert rows[0]["optical"] > rows[1]["optical"]
    assert rows[3]["optical"] > rows[4]["optical"]
    assert min(data["minimax"].values()) > 0.21
    assert rows[3]["eta_with_rim"] > 1.2 * rows[2]["eta_with_rim"]
