"""Independent nearest-box, sharp-history and pointer checks."""

import json
from itertools import combinations, product
from math import exp
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_04.blind_origin import blind as b


def report():
    return json.loads((b.HERE / "result.json").read_bytes())


def test_no_guard_can_switch_a_box():
    t, _, _, D, *_ = b.src.chart(1)
    read = [t.seams.index(k) for k in b.READ]
    A = np.linalg.pinv(D.toarray())[read]
    rows = []
    for x, y in b.ROUTES:
        guards = np.array(
            list(combinations([i for i in range(80) if i not in (x, y)], 3))
        )
        v = A[:, guards].sum(axis=2).T - 3 * A[:, x]
        rows.append(v)
    # A conflicting pair to .00446 would occupy the same or adjacent
    # bins in every coordinate. Check all such pairs without a tree.
    for i, j in combinations(range(3), 2):
        width = 0.00446
        factor = np.array([2000**k for k in range(4)], dtype=np.int64)
        cells = [np.floor(rows[k] / width).astype(np.int64) @ factor for k in [i, j]]
        keys = np.array(list(product((-1, 0, 1), repeat=4))) @ factor
        a, bins = map(np.unique, cells)
        common = np.intersect1d((a[:, None] + keys).ravel(), bins)
        # Sparse hits only. Direct comparisons include every placement in each bin.
        for code in common:
            p = rows[i][np.isin(cells[0], code + keys)]
            q = rows[j][cells[1] == code]
            assert np.min(abs(p[:, None] - q).max(axis=2)) > width
    for data in report()["nearest"]:
        for i, guards, row in zip(
            data["routes"], data["guards"], data["readings"], strict=True
        ):
            np.testing.assert_allclose(
                A[:, guards].sum(axis=1) - 3 * A[:, b.PATH[i]],
                np.array(row) / b.UNIT,
                rtol=0,
                atol=4e-12,
            )


def test_full_remote_collision_and_reverse():
    t, c, a, D, *_ = b.src.chart(1)
    outside = [i for i, k in enumerate(t.seams) if set(k).isdisjoint(b.PATH)]
    G = np.linalg.pinv(D.toarray())

    def read(x, y, guards):
        E = G[:, guards].sum(axis=1) - 3 * G[:, x]
        f = np.zeros(c.shape[1])
        rows = []
        for k in range(125):
            if k in (0, 1):
                E[t.seams.index(tuple(sorted((x, y))))] += (3 if x < y else -3) * (
                    1 - 2 * k
                )
            f -= c.T @ E / 3
            E += c @ (f / a) / 3
            rows.append(E.copy())
        return np.array(rows)

    for s in [1, -1]:
        p = read(*b.ROUTES[0][::s], [1, 2, 16])
        q = read(*b.ROUTES[1][::s], [2, 18, 25])
        np.testing.assert_allclose(p[:, outside], q[:, outside], rtol=0, atol=2e-12)
        assert (
            np.max(abs(p[:, t.seams.index((1, 18))] - q[:, t.seams.index((1, 18))]))
            > 0.99
        )
        assert np.ptp(q[:, t.seams.index(b.local.PAIR)]) > 0.001


def test_odd_sign_and_single_copy_limit():
    t, c, a, *_ = b.src.chart(1)
    f = b.local.Field(c.toarray(), a, t.seams, 1)
    u, v = b.local.arms(f, (0, 3))
    g = (u + v) / 2
    g -= (u - v) * np.vdot(u - v, g) / np.linalg.norm(u - v) ** 2

    def inner(x, y):
        return np.exp(np.vdot(x, y) - 0.5 * (np.vdot(x, x) + np.vdot(y, y)))

    def cat(x, y):
        return inner(u, x) - inner(v, x) - inner(u, y) + inner(v, y)

    norm = cat(u, v)
    np.testing.assert_allclose(
        abs(cat(-u, -v) / norm), report()["odd"]["one_copy_overlap"], atol=1e-10, rtol=0
    )
    # Matrix element of exp(i X) by explicit translation of both branches.
    kick = 1j * g / np.linalg.norm(g)
    val = (
        sum(
            s
            * np.exp(1j * np.vdot(z, kick).imag)
            * (inner(u, z + kick) - inner(v, z + kick))
            for s, z in [(1, u), (-1, v)]
        )
        / norm
    )
    assert abs(val.imag - report()["odd"]["forward"][0]) < 1e-9
    assert abs(abs(val) - exp(-0.5)) < 1e-10


def test_replay():
    assert b.run() == report()


def test_ordered_analog_pointer():
    t, c, a, _, _, _ = b.src.chart(1)
    f = b.local.Field(c.toarray(), a, t.seams, 1)
    source = json.loads((b.resolve.HERE / "result.json").read_bytes())
    w = np.array([int(y) / int(source["normalizer"]) for y in source["weights"]])
    rng = np.random.default_rng(642)
    for key in b.READ:
        A = (
            f.field[f.edges.index(key)]
            * f.phase[None, :] ** (2 * np.arange(53))[:, None]
        )
        shear = 2 * np.tril((A @ A.conj().T).imag, -1)
        expected = w @ shear @ w
        for P in (-1000, 0, 1000):
            z = rng.normal(size=26) + 1j * rng.normal(size=26)
            first = z.copy()
            steady = rng.uniform(-2, 2)
            Q = 0
            for gain, row in zip(w, A, strict=True):
                Q += gain * (steady + 2 * (row @ z).real)
                z -= 1j * P * gain * row.conj()
            assert abs(Q - expected * P - steady) < 1e-10
            assert np.linalg.norm(first - z) < 1e-10
            assert abs(expected) > 0.001
