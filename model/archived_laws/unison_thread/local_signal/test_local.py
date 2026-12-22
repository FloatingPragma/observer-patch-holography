"""Check the observer calculation by separate geometry and dense linear algebra."""

import json
import numpy as np
import pytest
from ...unison_weave.transport import face
from . import one_home, local, fresh, offset, settle as s


def compare(a, b):
    if isinstance(a, dict):
        assert set(a) == set(b)
        for k in a:
            compare(a[k], b[k])
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            compare(x, y)
    elif isinstance(a, bool):
        assert a is b
    else:
        np.testing.assert_allclose(a, b, atol=1e-7, rtol=1e-8)


def test_pinned():
    for mod, name in [(local, "local"), (fresh, "fresh"), (offset, "offset")]:
        compare(mod.audit(), json.loads((s.HERE / f"{name}.json").read_bytes()))


def test_orientation_and_noise():
    faces = s.reader.sphere.sphere(3).tolist()
    log = dict(faces=faces, neighbors=s.reader.sphere.adjacency(faces))
    homes = {0, 1, 2, 3, 23, 1279} | {h for h, _ in offset.archive()}
    for h in homes:
        _, corners, peers, table = one_home.chart(h)
        assert set(peers) == set(log["neighbors"][h])
        m = np.zeros_like(table)
        for i, v in enumerate(corners):
            route = face(log, v)
            m[:, i] = [2 * ((p, h) in route) - 2 * ((h, p) in route) for p in peers]
            m[:, i] /= len(route)
        np.testing.assert_array_equal(m, table)
        eig, b = local.axes(h)
        np.testing.assert_allclose(b.T @ b, np.eye(3), atol=1e-13)
        np.testing.assert_allclose(
            b @ np.diag(eig) @ b.T,
            3 * ((2 / 5) ** 2 + (3 / 5) ** 2) * m @ m.T,
            atol=1e-13,
        )


def test_forward_and_calibration():
    for _, home, data in fresh.packets():
        pred, errors = fresh.innovations(home, **data)
        o, g, loops = local.collect(home=home, **data)
        n = len(g)
        k = np.tril(np.ones((n, n)), -1)
        np.testing.assert_allclose(pred, g + k @ loops, atol=1e-11)
        eig, frame = local.axes(home)
        for i, v in enumerate(eig):
            vv = v * k @ k.T
            noise = 3 * np.eye(n)
            np.testing.assert_allclose(
                errors[:, i],
                np.linalg.solve(
                    np.linalg.cholesky(vv + noise), (o - pred) @ frame[:, i]
                ),
                atol=1e-10,
            )
            if i == 0:
                continue
            x = k @ loops @ frame[:, i]
            y = (o - g) @ frame[:, i]
            for beta in (-1, 0, 1):
                cov = noise + beta**2 * vv
                r = y - beta * x
                w = x + beta * vv @ np.linalg.solve(cov, r)
                check = (
                    w @ np.linalg.solve(cov, r) / np.sqrt(w @ np.linalg.solve(cov, w))
                )
                assert local.slope(y, x, v, beta)["z"] == pytest.approx(check, abs=1e-8)
        part = {k: v[:11] for k, v in data.items()}
        a, b = fresh.innovations(home, **part)
        np.testing.assert_allclose(a, pred[:11], atol=1e-12)
        np.testing.assert_allclose(b, errors[:11], atol=1e-12)
        part["rate"][-1] *= -2
        increase = fresh.innovations(home, **part)[0]
        np.testing.assert_allclose(increase, a)
        part["lab"][0] = part["lab"][0, 0]
        with pytest.raises(ValueError):
            local.collect(home=home, **part)


def test_rank_controls():
    for _, home, data in fresh.packets():
        o, g, f = local.collect(home=home, **data)
        eig, b = local.axes(home)
        full = local.test_history(home=home, **data)["plane"]
        n = len(o)
        k = np.tril(np.ones((n, n)), -1)
        x = np.column_stack(
            [
                np.linalg.solve(3 * np.eye(n) + v * (k @ k.T), k @ f @ axis)
                for v, axis in zip(eig[1:], b.T[1:], strict=True)
            ]
        )
        group = np.column_stack([g, np.ones(n)])
        basis = np.linalg.qr(x - group @ np.linalg.lstsq(group, x, rcond=None)[0])[0]
        got = np.linalg.svd(basis.T @ o @ b[:, 1:] / np.sqrt(3), compute_uv=False)
        np.testing.assert_allclose(got, full["singular"], atol=1e-9)
        reduced = np.outer(o[:, 0], [1.0, -3.0]) + g[:, :2] + 2
        assert local.plane(reduced, g, x)["singular"][1] < 1e-10
        assert local.plane(x, g, x)["singular"][1] > 1e-3
