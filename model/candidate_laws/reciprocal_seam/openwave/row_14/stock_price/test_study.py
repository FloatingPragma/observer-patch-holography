"""Direct tests without the stationary solve or relational spin formula."""

import json
import numpy as np
from . import study as s
from ....electric import CHARGE_THIRDS, repair_terms, swap_term

DATA = json.loads((s.HERE / "result.json").read_bytes())


def test_replay():
    assert s.run() == DATA


def test_blind_and_restored():
    _, _, D, _, _ = s.prior.chart()
    pinv = np.linalg.pinv(D)
    for x in DATA["readings"]:
        w = x["site"]
        R = [w, 73, 75, 56, 48, 52, 53, 54, 55]
        q = np.zeros(80)
        q[[73, 75, 48, 52, 54, 55]] = 1
        q[[56, 53]] = -3
        assert (
            abs(np.linalg.norm(np.linalg.pinv(D[R]) @ q[R]) ** 2 / 18 - x["neutral"])
            < 1e-10
        )
        q[56] = 0
        for key, cap in [("support", "cap"), ("restored", "positive")]:
            a = np.array([pinv @ q - 3 * pinv[:, i] for i, _, _ in x[key]]) / np.sqrt(
                18
            )
            h = np.array([wt for _, wt, _ in x[key]]) @ a
            np.testing.assert_allclose(a @ h, x[cap], atol=2e-10, rtol=0)
            assert np.linalg.matrix_rank(a @ a.T - x[cap], tol=2e-9) == len(a) - 1
            assert np.linalg.eigvalsh(a @ a.T - x[cap] - s.rnd(s.Z)).min() < -0.01
            assert np.linalg.eigvalsh(a @ a.T - x[cap] + 1 - s.rnd(s.Z)).min() > 0
            np.testing.assert_allclose(
                np.sum(a * a, axis=1), [v for _, _, v in x[key]], atol=1e-10, rtol=0
            )
        assert x["positive"] < x["cap"] < x["neutral"] < x["positive"] + DATA["offset"]


def test_bridge():
    t, _, D, f, _ = s.prior.chart()
    path = DATA["route"] + [54, 72]
    E = np.zeros((len(t.seams), 2))
    B = np.zeros((len(t.areas), 2))
    sign = np.zeros(len(t.seams))

    def advance():
        B[:] -= f.c.T @ E / 3
        E[:] += f.c @ (B / f.area[:, None]) / 3

    for k, (i, j) in enumerate([*zip(path, path[1:]), (57, 54)]):
        advance()
        edge = t.seams.index(tuple(sorted((i, j))))
        sign[edge] = np.sign(j - i)
        E[edge] += sign[edge] * np.array(DATA["bridge"]["writes"])[:, k]
    goal = np.zeros(80)
    goal[40] = 3
    goal[72] = -3
    np.testing.assert_allclose(D @ E[:, 1], goal, atol=1e-11)
    np.testing.assert_allclose(D @ E[:, 0], 0, atol=1e-11)
    trace = []
    for n in range(max(s.prior.SLOTS) + 2):
        if n in s.prior.SLOTS:
            trace.append(sign @ (E[:, 1] - E[:, 0]))
        if n < max(s.prior.SLOTS) + 1:
            advance()
    detector = DATA["bridge"]["response"]
    np.testing.assert_allclose(trace, detector["rates"], atol=1e-9, rtol=0)
    assert abs(sign @ (E[:, 1] - E[:, 0]) - detector["held"]) < 1e-9


def test_lift():
    prices = [
        u + s.Z * q / 3
        for u, q in zip((0, 1, 1, 1, 1, 1, 2), CHARGE_THIRDS, strict=True)
    ]
    for a in range(7):
        for b in range(7):
            for term in (*repair_terms(a, b), swap_term(a, b)):
                assert prices[a] + prices[b] == prices[term.left] + prices[term.right]
    assert swap_term(4, 0).flux == 0
    _, pulses = s.audit.operator_state_tables()
    charges = np.diag([1, 0, -1, 0, -1, -2])
    for pulse in pulses:
        V = pulse[3:, 3:]
        T = s.lift(V)
        np.testing.assert_allclose(T.conj().T @ T, np.eye(6), atol=2e-12)
        np.testing.assert_allclose(charges @ T, T @ charges, atol=1e-14)
    W = pulses[3, 3:, 3:]
    T = s.lift(W)
    bare_price = np.diag(np.asarray(prices[4:6], float))
    assert np.linalg.norm(W @ bare_price - bare_price @ W) > 0.06
    combined = np.kron(bare_price, np.eye(3)) + np.kron(
        np.eye(2), np.diag([1.18, 1, 0.82])
    )
    np.testing.assert_allclose(T @ combined, combined @ T, atol=1e-14)
    held = np.array([1, -1])
    # Active, held, bank. Returning link leaves k sharp.
    initial = np.zeros((6, 2), complex)
    initial[1, 1] = 1 / np.sqrt(2)
    initial[4, 0] = -1 / np.sqrt(2)
    Y = s.XYZ[1]
    v = (T @ initial).reshape(2, 3, 2).transpose(0, 2, 1).reshape(2, 6)
    signal = sum(held[k] * np.vdot(a, s.lift(Y) @ a) for k, a in enumerate(v))
    bare = sum(held[k] * np.vdot(a, np.kron(Y, np.eye(3)) @ a) for k, a in enumerate(v))
    assert abs(signal - DATA["terminal"]["shared_zy"]) < 1e-10
    assert abs(bare) < 1e-14
    for z, b in [(0, 0), (0.18, 0.18), (0.18, 0), (0.21, 0.37)]:
        pp, pm = s.fringe(W, z, b)
        assert abs(pp - pm - 0.25 * np.sin((z - b) / 6)) < 1e-10
