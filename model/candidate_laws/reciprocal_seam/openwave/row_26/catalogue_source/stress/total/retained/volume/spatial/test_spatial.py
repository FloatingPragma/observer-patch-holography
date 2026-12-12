"""Direct launches, convex hulls and the observed covariance on a finite cut."""

import json
import numpy as np
from scipy.spatial import ConvexHull

from . import read as r


def test_replay():
    assert r.run() == json.loads((r.HERE / "readings.json").read_text())


def matrices():
    p, A, _, _ = r.v.joint.channel.launch()
    B = r.second_sender(p)
    cols = np.arange(len(p["ids"]))
    C = np.equal.outer(p["left"], cols).astype(float) - np.equal.outer(p["right"], cols)
    area = np.asarray(p["corners"]) / 6
    return C, area, np.column_stack((A, B)).astype(float)


def test_forward_launch_and_footprints():
    C, area, words = matrices()
    missing = C.sum(axis=1)
    # One open control and two extensions of the omitted face rows.
    # The uncontrolled second coordinate of the third arrival may move.
    third = []
    for extra in (
        np.zeros((len(C), 0)),
        -missing[:, None],
        -np.diag(missing)[:, missing > 0],
    ):
        faces = np.column_stack((C, extra))
        areas = np.r_[area, np.full(extra.shape[1], 30)]
        E = words.copy()
        flux = np.zeros((len(areas), 2))
        direction = []
        for _ in range(3):
            flux -= faces.T @ E / (3 * areas[:, None])
            E = E + faces @ flux / 3
            direction.append(np.asarray(r.v.X, float) @ E[list(r.v.joint.OUT)])
        a, b, c = direction
        np.testing.assert_allclose(a[:, 0], a[:, 1], atol=1e-15)
        readings = np.array([a[:, 0], b[:, 0], b[:, 1], c[:, 1]])
        np.testing.assert_allclose(readings @ [1, -1, -1], 0, atol=1e-14)
        points = np.linalg.solve(readings[:2, :2].T, readings[:, :2].T).T
        third.append(points[-1, 0])
        assert abs(points[-1, 1] - 508 / 171) < 1e-11
        area2 = []
        for i in (2, 3, 4):
            P = np.vstack((points[:i], -points[:i]))
            a2 = ConvexHull(P).volume
            area2.append(a2)
            cone = np.vstack((np.column_stack((P, np.zeros(len(P)))), [3, 7, -1 / 9]))
            assert abs(ConvexHull(cone).volume / a2 - 1 / 27) < 1e-13
        ratios = np.array(area2) / area2[0]
        assert abs(ratios[1] - 28 / 27) < 1e-13 and ratios[2] >= 508 / 171 - 1e-12
        secants = np.diff(ratios**1.5) / np.diff(ratios)
        assert secants[1] > 1.38 * secants[0]
    assert np.ptp(third) > 1e-5


def test_normal_and_area():
    C, area, _ = matrices()
    p, w, _, _ = r.v.joint.channel.launch()
    assert len(w) == len(C)
    lam, U = np.linalg.eigh((C / area) @ C.T)
    taps = list(r.v.joint.OUT)
    F = U[taps]
    f = 9 * np.sqrt(np.where(lam > 1e-10, lam, 0) / (1 - lam / 36))
    noise = (F * f) @ F.T
    _, edges = r.v.joint.setup()
    _, voltage = r.v.held.r.patch()
    idle = np.array([[voltage(c)[e] for e in edges] for c in r.v.held.r.MATCHED], float)
    # Average transfers, tickets, idle outcomes and the blank at one final read.
    launches = 3 * np.column_stack(
        (C[:, 0] * 0, np.eye(len(C))[:, 6], -C[:, 0], C[:, 1], -C[:, 3])
    )
    theta = 2 * np.arcsin(np.sqrt(lam.clip(0) / 36))
    s = np.array([0.5, 0.5, 0, 0, 0])
    park = np.array([344, 0, 5, 29, 30]) / 408
    eps = 1 / 1024
    q = np.array([1, -2, 1])
    work = np.array([-1, 0, 1])
    for wait in (3, 4, 21):
        move = (F * (np.cos((wait + 0.5) * theta) / np.cos(theta / 2))) @ (
            U.T @ launches
        )
        shifts = (idle[:, None, :] + move.T).reshape(15, 6)
        for alpha in (-1, -0.3, 0, 0.5, 0.9, 1):
            reader = np.asarray(r.v.X, float) + alpha * np.asarray(
                r.v.ALT - r.v.X, float
            )
            # Work in normal and two plane coordinates.
            P = np.array([[1, -1, -1], [1, 0, 0], [0, 1, 0]]) @ reader

            def read(x):
                prob = (
                    eps
                    * ((1 / 6 + x[:, None]) * s + (1 / 6 - x[:, None]) * park).ravel()
                )
                assert prob.min() >= 0
                m = prob @ shifts
                cov = P @ (noise + (shifts.T * prob) @ shifts - np.outer(m, m)) @ P.T
                residual = cov[1:, 1:] - np.outer(cov[0, 1:], cov[0, 1:]) / cov[0, 0]
                return np.linalg.det(cov), 1 / np.linalg.det(residual) ** 0.5

            def contrast(y):
                return read(y / 20)[0] - read(-y / 20)[0]

            if alpha == 1:
                assert abs(contrast(q)) < 1e-11 and contrast(work) < 0
                continue
            adjustment = contrast(work) / contrast(q)
            effective = alpha + (1 - alpha) * adjustment
            assert 0.25 < effective < 0.5
            t = 0.05 / (1 + abs(adjustment))
            plus, minus = [read(z * (work - adjustment * q)) for z in (t, -t)]
            assert abs(plus[0] - minus[0]) < 1e-11
            assert 1 / 60 < np.log(minus[1] / plus[1]) / (2 * eps * t) < 0.03
