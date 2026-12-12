"""Cross-check the disk without symmetry reduction, then the finite experiments."""

from pathlib import Path
import json
import numpy as np
import pytest

HERE = Path(__file__).resolve().parent


def measured():
    pytest.importorskip(
        "flint", reason="The high precision calculation needs python-flint"
    )
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk import (
        read,
    )

    return read


def independent(r, side=24):
    x, y = np.mgrid[-r : r + 1, -r : r + 1]
    points = np.column_stack([x.ravel(), y.ravel()])
    points = points[(x * x + y * y + x * y).ravel() <= r * r]
    m = len(points)
    u, v = np.mgrid[:side, :side] * np.pi / side
    h = 4 * (np.sin(u) ** 2 + np.sin(v) ** 2 + np.sin(u - v) ** 2)
    h[0, 0] = 1
    Q = np.sqrt((1 - h / 36) / h) / 2
    P = 1 / (4 * Q)
    Q[0, 0] = P[0, 0] = 0
    where = tuple((points[:, None] - points[None, :]).transpose(2, 0, 1))
    q, p = [np.fft.ifft2(t).real[where] for t in [Q, P]]
    # Orthonormal basis for differences unlike the reference-edge coordinates.
    U = np.linalg.qr(np.ones((m, 1)), mode="complete")[0][:, 1:]
    X = U.T @ q @ U
    Y = U.T @ (p - np.outer(p.sum(0), p.sum(0)) / p.sum()) @ U
    return points, U, X, Y


def entropy(X, Y):
    e = np.linalg.cholesky(Y)
    nu = np.sqrt(np.linalg.eigvalsh(e.T @ X @ e))
    assert min(nu) > 0.5
    return ((nu + 0.5) * np.log(nu + 0.5) - (nu - 0.5) * np.log(nu - 0.5)).sum()


def test_finite_difference_with_centre():
    d = measured()
    points, U, X, Y = independent(2)
    with d.ctx.workdps(60):
        o = d.axes(2)
        assert sum(map(len, o)) == len(points)
        k = d.kernels(24, 2)
        Q, P = d.blocks(o, k)
        f = d.arb_mat([d.packet(o, 1, 3)]).transpose()
        moved, mag = d.offsets(o, f)
        for signal, flux in [(f, 0 * mag), (moved, mag)]:
            u, v, h = d.local(Q, P, signal)
            j = d.arb_mat(flux.tolist()[:-1])
            analytic = float(d.slope(u, v, h, j)[0])

            def by_face(a, total):
                values = {
                    z: float(a[i, 0]) / (len(w) if total else 1)
                    for i, w in enumerate(o)
                    for z in w
                }
                return U.T @ np.array([values[tuple(z)] for z in points])

            q, p = by_face(signal, False), by_face(flux, True)
            # Gaussian random displacement. Include the mixed block in the
            # actual entropy. It has zero derivative at the time-symmetric blank.
            M = np.block([[X, np.zeros_like(X)], [np.zeros_like(Y), Y]])
            J = np.kron([[0, 1], [-1, 0]], np.eye(len(q)))

            def varied(epsilon):
                V = M + epsilon * np.outer(np.r_[q, p], np.r_[q, p])
                V0 = np.linalg.cholesky(V)
                sym = np.linalg.eigvalsh(1j * V0.T @ J @ V0)[len(q) :]
                return (
                    (sym + 0.5) * np.log(sym + 0.5) - (sym - 0.5) * np.log(sym - 0.5)
                ).sum()

            np.testing.assert_allclose(varied(0), entropy(X, Y), atol=1e-10)
            # Test a positive one-sided derivative. No negative noise variance.
            s = 1e-9
            estimate = (4 * varied(s) - varied(2 * s) - 3 * varied(0)) / (2 * s)
            np.testing.assert_allclose(estimate, analytic, rtol=0.001)


def test_step_and_work():
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.diamond.line import (
        pulse,
    )

    d = measured()
    for n, m in [(5, 3), (9, 4), (15, 3)]:
        chart = np.zeros((2 * n + 6,) * 2)
        chart[0, 0] = 1
        weights = (1 - (np.arange(n) / n) ** 2) ** m
        # Propagate the face flux both ways using actual electric and magnetic records.
        z, b = chart * 0, chart.copy()
        w = chart.copy()
        zb, bb = z.copy(), b.copy()
        for a in weights[1:]:
            b -= pulse.lap(z) / 3
            z += b / 3
            zb -= bb / 3
            bb += pulse.lap(zb) / 3
            w += a * (b + bb)
        w *= np.sqrt(n / 18)
        with d.ctx.workdps(60):
            o = d.axes(n + 1)
            f = d.single(o, n, m)
            for group, y in zip(o, f, strict=True):
                for pt in group:
                    np.testing.assert_allclose(w[pt], float(y), atol=1e-13)
            np.testing.assert_allclose(
                float(d.work(o, f)[0]), np.sum(w * pulse.lap(w)) / 6, rtol=1e-13
            )


def test_ranges_and_shape_controls():
    rec = json.loads((HERE / "readings.json").read_text())
    for name, values in rec["384"]["pairs"].items():
        a, b = map(int, name.split("/"))
        for m in (3, 4):
            key = f"disk/{a - 1}/{m}"
            assert 1 < values[key]["pair"] < 1.018
            assert 1.14 < values["tight"]["pair"] < 1.16
            small = rec["384"]["data"][str(a)]
            large = rec["384"]["data"][str(b)]
            assert small["readings"][key]["energy"] == large["readings"][key]["energy"]
            for obj in [small, large]:
                data = obj["readings"][key]
                delta = data["slope"] - data["later"]
                np.testing.assert_allclose(
                    data["curvature"] * data["energy"],
                    delta * obj["radius"] * np.sqrt(6) / np.pi,
                )
            assert 0.90 < small["readings"][key]["curvature"] < 1
    assert rec["384"]["data"]["20"]["faces"] == 1459
