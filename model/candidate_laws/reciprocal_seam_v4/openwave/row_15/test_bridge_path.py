"""Integer witness of the continued price on two paths to the isolated guide."""

from itertools import combinations

import numpy as np
from scipy.linalg import expm, schur

from . import joined_action as a
from . import test_fragment_flow as fix

Q, PI = fix.Q, fix.PI
N = 18


def operators(s):
    # Integer projector numerator and four integer factors of the generators.
    eye = np.eye(90, dtype=np.int64)
    rev = eye[[s.words.index(word[::-1]) for word in s.words]]
    rank = np.zeros_like(eye)
    for i, w in enumerate(s.words):
        for j, k in combinations(np.flatnonzero(np.asarray(w) != 5), 2):
            y = list(w)
            y[j], y[k] = y[k], y[j]
            rank[s.words.index(tuple(y)), i] += 1
    proj = (eye + rev) @ (rank - 2 * eye) @ (rank - 6 * eye)
    assert np.array_equal(proj @ proj, 24 * proj) and proj.trace() == 24 * N
    assert np.array_equal(proj, proj.T)
    assert not (rank @ proj).any() and np.array_equal(rev @ proj, proj)
    # The projector is the identity on every N=0, R=+1 vector.
    ops = [np.diag(np.sum(np.array(s.fluxes, dtype=np.int64) ** 2, axis=1))]
    ops.extend(sum(eye - eye[s.swaps[j]] for j in layer) for layer in s.layers)
    assert ops[0].max() == 54
    assert all(np.array_equal(proj @ x, x @ proj) for x in ops)
    assert [int((proj @ x).trace()) for x in ops] == [
        24 * 414,
        24 * 34,
        24 * 34,
        24 * 16,
    ]
    return proj, ops


def grid(x):
    return np.rint(Q * x).astype(np.int64)


def compression():
    s, *_ = a.j.setup()
    proj, ops = operators(s)
    _, v, _ = next(row for row in a.sectors(s) if row[0] == 1)
    b = grid(v)
    bob = b.astype(object)
    assert np.max(abs(proj @ b - 24 * b)) < 100
    assert np.max(abs(bob.T @ bob - Q**2 * np.eye(N, dtype=object))) < 20 * Q
    mats = []
    for x in ops:
        h = grid(v.T @ x @ v)
        h = np.triu(h) + np.triu(h, 1).T
        assert np.max(abs((x @ bob) * Q - bob @ h.astype(object))) < 150 * Q
        mats.append(h)
    return mats


def visits(mats, d, r):
    return np.stack(
        [
            np.asarray(
                (
                    d
                    * (
                        4 * Q**2 * mats[0].astype(object)
                        + 108 * PI * k * m.astype(object)
                    )
                )
                // (432 * Q**3),
                dtype=np.int64,
            )
            for k, m in zip((Q, Q, r), mats[1:], strict=True)
        ]
    )


def section(mats, d, r):
    # d and r are exact dyadics with denominator dividing Q.
    assert Q * d == int(Q * d) and Q * r == int(Q * r)
    hs = visits(mats, int(Q * d), int(Q * r))
    u = np.eye(N)
    for h in hs:
        u = expm(-1j * (h / Q)) @ u
    z, v = schur(u, output="complex")
    q = (-np.angle(z.diagonal())) % (2 * np.pi)
    n = round((hs.sum(0).trace() / Q - q.sum()) / (2 * np.pi))
    assert 0 <= n <= N
    q[q.argsort()[:n]] += 2 * np.pi
    return hs, grid(q), v


def certify(hs, q, v):
    assert abs(hs.sum(0).trace() - q.sum()) < Q // 10**8
    start = grid(v.real), grid(v.imag)
    x, y = start
    fix.small(
        fix.dot((x.T, -y.T), start), (Q * np.eye(N, dtype=np.int64), np.zeros_like(x))
    )
    live = start
    for h in hs:
        live = fix.dot(fix.turn(h), live)
    angles = q - 2 * PI * (q > PI)
    assert np.max(abs(angles)) < 4 * Q
    fix.small(live, fix.dot(start, fix.turn(np.diag(angles))))


def cover(mats, ramp, left=0, right=1):
    t = (left + right) / 2
    hs, q, v = section(mats, t, 1) if ramp else section(mats, 1, t)
    speed = 16 if ramp else 3
    if 2 * PI - np.ptp(q) > speed * int(Q * (right - left)) + Q // 10000:
        certify(hs, q, v)
        return 1
    assert right - left > 2**-22
    return cover(mats, ramp, left, t) + cover(mats, ramp, t, right)


def test_two_curves():
    mats = compression()
    assert cover(mats, True) == 76
    assert cover(mats, False) == 23
    for r in (1, 0):
        hs, q, v = section(mats, 1, r)
        certify(hs, q, v)
        lo, hi = q.min() / Q, q.max() / Q
        if r:
            assert 1.26806 < lo < 1.26808 and 7.13485 < hi < 7.13488
        else:
            assert 0.58669 < lo < 0.58671 and 6.69647 < hi < 6.69650
            assert (q > 2 * PI).sum() == 1
            assert (np.diff(np.sort(q)) > Q // 100).all()
