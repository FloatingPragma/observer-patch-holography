"""Two intrinsic spatial rulers, and separate native transmission controls."""

from flint import arb, arb_mat, ctx
import numpy as np

from . import interval_ruler as r
from ..row_26 import one_visit, past_price


def table(p, k, z, sign):
    # K has sign s. cos(sqrt(K)*d) continues to cosh(sqrt(-K)*d).
    g, dk, dz = [arb_mat(6, 6) for _ in range(3)]
    for i in range(6):
        g[i, i] = 1
    for i, j in r.PAIRS:
        value = p[i, j] + z
        angle = (sign * k * value).sqrt()
        assert angle > 0 and (sign < 0 or angle < arb.pi())
        f = angle.cos() if sign > 0 else angle.cosh()
        h = -(angle.sin() if sign > 0 else angle.sinh()) / (2 * angle)
        g[i, j] = g[j, i] = f
        dk[i, j] = dk[j, i] = h * value
        dz[i, j] = dz[j, i] = h * k
    return g, dk, dz


def reduced(g, parity):
    return arb_mat(
        [[g[i, j] + parity * g[i, 5 - j] for j in range(3)] for i in range(3)]
    )


def residual(data, parity, *, tight=False):
    # Last Schur complement. The two initial pivot signs fix inertia at zero.
    m, dk, dz = [reduced(h, parity) for h in data]
    a = r.part(m, [0, 1], [0, 1])
    v = r.solve(a, -r.part(m, [0, 1], [2]))
    w = arb_mat([[v[0, 0]], [v[1, 0]], [1]])
    f = (m * w)[2, 0]
    if tight:
        mid = arb_mat([[m[i, j].mid() for j in range(3)] for i in range(3)])
        z = r.part(mid, [0, 1], [0, 1]).solve(-r.part(mid, [0, 1], [2]))
        y = arb_mat([[z[0, 0]], [z[1, 0]], [1]])
        f = (mid * y)[2, 0] + (y.transpose() * (m - mid) * w)[0, 0]
    return f, [(w.transpose() * h * w)[0, 0] for h in (dk, dz)]


def certify(sign):
    p = r.matrix(())
    if sign > 0:
        k, z = arb("11.651236260786689"), arb("-.01151927418217824")
    else:
        k, z = arb("-10.196957906491106"), arb(".030881046917604876")
    radii = (arb("1e-5"), arb("1e-7"))
    broad = table(p, k + arb(0, radii[0]), z + arb(0, radii[1]), sign)
    central = table(p, k, z, sign)
    centre = [residual(central, b, tight=True) for b in (1, -1)]
    inv = arb_mat([[x.mid() for x in row] for _, row in centre]).inv()
    diff = arb_mat([residual(broad, b)[1] for b in (1, -1)])
    rem = arb_mat([[1, 0], [0, 1]]) - inv * diff
    move = -inv * arb_mat([[value] for value, _ in centre])
    for i in range(2):
        size = sum(abs(rem[i, j]) * radii[j] for j in range(2))
        assert size < radii[i] / 2
        assert abs(move[i, 0]) + size < radii[i]
    g = broad[0]
    for b in (1, -1):
        m = reduced(g, b)
        assert m[0, 0] * (1 if b == 1 else sign) > 0
        assert r.part(m, [0, 1], [0, 1]).det() * (sign if b == 1 else 1) > 0
    # Intrinsic tangent angle at 291 from 288 to 290.
    angle = (
        sign
        * (g[0, 2] - g[0, 1] * g[1, 2])
        / ((1 - g[0, 1] ** 2) * (1 - g[1, 2] ** 2)).sqrt()
    )
    target = arb("-.23624" if sign > 0 else ".30530")
    assert abs(angle - target) < arb(".0001")
    assert p[0, 2] < arb(".117") < arb(".1309") < p[2, 3]
    return angle


def test_spatial_calibrations():
    with ctx.workprec(160):
        for sign in (1, -1):
            certify(sign)


def test_tag_transmission():
    # Insert an arbitrary new independent ray, resolve against that ray after
    # the first one or two successive contacts, and sum the raw effect.
    def observed(n):
        size = 3**n
        m = 3 ** (n - 1)
        eye = np.eye(size)
        walk = eye
        for j in range(n - 1):
            other = (
                walk.reshape((3,) * n + (size,)).swapaxes(j, j + 1).reshape(size, size)
            )
            walk = (walk + 1j * other) / (1 + 1j)
        ans = np.zeros((m, m), complex)
        for basis in one_visit.bases():
            for ray in basis.T:
                enter = np.kron(ray[:, None], np.eye(m))
                read = np.kron(np.eye(m), ray.conj())
                amp = read @ walk @ enter
                ans += amp.conj().T @ amp / 12
        return ans

    np.testing.assert_allclose(observed(2), np.eye(3) * 2 / 3, atol=1e-15, rtol=0)
    eye = np.eye(9)
    p = (eye - eye.reshape((3,) * 4).swapaxes(0, 1).reshape(9, 9)) / 2
    np.testing.assert_allclose(observed(3), eye * 5 / 12 + p / 4, atol=1e-15, rtol=0)


def test_source_split():
    # The early tag sees no initial dependence in the simultaneous ranges.
    # The third holder can be affected by its independent first contact.
    for stop, x in past_price.stops():
        if stop not in (1, 2):
            continue
        assert all(past_price.odd(x, s) == 0 for s in past_price.PAIRS.values())
        q = past_price.scores(x, stop % 2)
        for k in (2, 3):
            a = k - (k - stop) % 2
            j = 2 * k - 1 - a
            after = past_price.exchange(x, a)
            incr = past_price.odd(after, past_price.PAIRS[j, j + 1])
            assert incr / 4 == q[k - 1] / 8
            assert incr == 486 * (-1) ** (k + stop)
