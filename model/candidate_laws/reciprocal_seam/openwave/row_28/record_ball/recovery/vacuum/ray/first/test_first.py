from math import exp
import json
import numpy as np
import sympy as sy

from . import read as r


def test_receipt():
    assert r.record() == json.loads((r.HERE / "record.json").read_bytes())


def test_direct_modes():
    # Compare with free evolution and normal modes, no integer filter.
    edges, loops, c = r.ground.setup()
    g = c.T @ c
    k, v = np.linalg.eigh(g)
    nu = np.sqrt(k - k * k / 36)
    z = 1 - k / 18 + 1j * nu / 3
    for s in json.loads((r.HERE / "record.json").read_bytes())["receivers"]:
        f, j = s["face"], s["seam"]
        assert all(abs(c[t, f]) == 1 or not c[t].any() for t in s["contacts"])
        visible = np.abs(v[f]) > 1e-8
        assert sum(visible) == 25 and np.allclose(k[~visible], [6, 7])
        p = np.poly(z[visible])
        d = [0.0]
        electric = np.zeros(len(edges))
        electric[71] = -3
        b = np.zeros(len(loops))
        for t in range(25):
            d.append(c[j, f] * electric[j])
            if t < s["first"]:
                assert not np.any(electric[s["contacts"]]) and not b[f]
            b -= c.T @ electric / 3
            electric += c @ b / 3
        norm = 9 * sum(v[f] ** 2 / nu * abs(np.polyval(p, z.conj())) ** 2)
        live = 1 - exp(-(abs(p[::-1] @ d) ** 2) / norm)
        low, high = s["ideal_click_interval"]
        assert low < live < high


def test_two_closed_hexagons():
    # Shared side on a two-face chart. Either end sees both frequencies.
    g = sy.Matrix([[6, -1], [-1, 6]])
    assert r.brackets(g, 0, 2) == sy.Matrix(
        [
            [0, sy.Rational(1, 3), sy.Rational(4, 9)],
            [-sy.Rational(1, 3), 0, sy.Rational(1, 3)],
            [-sy.Rational(4, 9), -sy.Rational(1, 3), 0],
        ]
    )
    u = (13 + sy.I * sy.sqrt(155)) / 18
    v = (11 + sy.I * sy.sqrt(203)) / 18
    rows = sy.Matrix([[1, u], [1, v]])
    assert sy.simplify(abs(rows.det()) ** 2) > 0
    # At t=1 a write on an outer edge of the second face shifts the first.
    p = sy.Matrix([u * v, -u - v, 1])
    ext = rows.row_join(sy.Matrix([u**2, v**2]))
    assert sy.simplify(ext * p).is_zero_matrix
    assert (ext.conjugate() * p).applyfunc(sy.expand).is_zero_matrix is False
    assert p.dot(sy.Matrix([0, 0, sy.Rational(1, 9)])) == sy.Rational(1, 9)


def test_repeated_frequency():
    g = sy.eye(3) * 6
    assert r.brackets(g, 1, 1)[0, 1] == sy.Rational(1, 3)
    t = sy.Symbol("x")
    p = sy.Poly(t - 6, t)
    a, b, D, _ = r.polynomial(p)
    assert abs(float(a[0] / D) + 2 / 3) < 1e-14
    assert abs(float(b[0] / D) + 5**0.5 / 3) < 1e-14


def test_peel_meter():
    # Cancellations in this ideal apparatus require more than machine precision.
    import mpmath as mp

    with mp.workdps(110):
        _, _, c = r.ground.setup()
        g = sy.Matrix((c.T @ c).tolist())
        J = mp.matrix([[0, 1], [-1, 0]])
        a, b, s, _ = r.polynomial(r.frequency(g, 0))
        for f in [0, 6]:
            H = mp.matrix(r.brackets(g, f, 25).evalf(115).tolist())
            V = mp.matrix(a.row_join(b).T.tolist()) / s
            C = (V * H * V.T)[0, 1]
            V /= mp.sqrt(C)
            M = mp.eye(2)
            tail = mp.zeros(2, 26)
            for t in range(25, 1, -1):
                assert abs(mp.det(M)) > mp.mpf("1e-4")
                u = -J * M**-1 * V[:, t]
                tail[:, t] = M * J * u
                M += tail * H[:, t] * u.T
                assert abs(mp.det(M) + (tail * H * tail.T)[0, 1] - 1) < mp.mpf("1e-60")
            assert mp.norm(V[:, 2:] - tail[:, 2:]) < mp.mpf("1e-60")
            P = tail * H[:, :2] * H[:2, :2] ** -1
            old = mp.det(M) + mp.det(P) / 3
            target = mp.det(P + V[:, :2]) / 3
            assert abs(old - target) < mp.mpf("1e-60") and target > 0.1
