"""Local interval bounds for three angular phase differences. See phase_precision.md."""

import pytest
from mpmath.ctx_iv import MPIntervalContext

iv = MPIntervalContext()
iv.dps = 36
Q = iv.mpf
ARMS = [
    (
        ("1", "1", "0"),
        [
            [-31623026, 23066525, -8972659],
            [38465284, -25704367, 9707588],
            [-53661629, 33849658, -10528265],
        ],
    ),
    (
        (".8", ".96", ".02"),
        [
            [-36268538, 27004523, -11413928],
            [52501787, -36042965, 14807000],
            [-74242608, 47916680, -16262773],
        ],
    ),
]


def acos(x):
    return iv.atan2(iv.sqrt(1 - x * x), x)


def derivatives(x, frequencies):
    # For r ψ(a ω + s), columns 0:3 are the gradient. The remaining
    # columns are twice H_ra, twice H_rs, H_aa, twice H_as and H_ss.
    r, a, s = x
    rows = []
    for w in frequencies:
        t = a * w + s
        assert 0 < t < iv.pi / 2
        c = iv.cos(t)
        p = acos(2 * c - 1)
        d = iv.sqrt(1 + 1 / c)
        e = iv.sin(t) / (2 * d * c**2)
        rows.append(
            [p, r * w * d, r * d, 2 * w * d, 2 * d, r * w**2 * e, 2 * r * w * e, r * e]
        )
    y = iv.matrix(rows)
    return y[1:, :] - y[:-1, :]


def norm(row):
    return sum(abs(v) for v in row)


@pytest.mark.parametrize("centre, integers", ARMS)
def test_contraction(centre, integers):
    x = list(map(Q, centre))
    r, a, s = x
    m = iv.matrix(integers) / 10**6  # fixed rational preconditioner
    ew, eh = Q("3.1e-6"), Q("1e-6")
    box, unit = Q(".002"), Q([-1, 1])
    k = [iv.pi * p / q for p, q in [(1, 8), (1, 4), (1, 2), (2, 3)]]
    omega = [acos((1 + iv.cos(v)) / 2) + ew * unit for v in k]
    mid = derivatives(x, omega)

    # Derivative with respect to the four independent frequencies at x.
    freq = iv.diag([r * a * iv.sqrt(1 + 1 / iv.cos(a * w + s)) for w in omega])
    source = m @ (freq[1:, :] - freq[:-1, :])
    linear = iv.eye(3) - m @ mid[:, :3]
    curvature = m @ derivatives([v + box * unit for v in x], omega)[:, 3:]
    limits = list(map(Q, [".00090", ".00108", ".00135"]))
    for i in range(3):
        residual = ew * norm(source[i, :]) + eh * norm(m[i, :])
        lipschitz = norm(linear[i, :]) + box * norm(curvature[i, :])
        assert residual < Q(".001164") and lipschitz < Q(".16")
        assert residual + lipschitz * limits[-1] < limits[i]
    assert 2 * limits[0] / r + (limits[0] / r) ** 2 < Q(".00226")
    assert limits[1] / (a - limits[1]) < Q(".00113")
    # With relative radial-phase error <= 1e-6, the local volume weight
    # is proportional to radial phase times r³ divided by the first fringe.
    assert r * mid[0, 0] > Q(".30")
    ratio = (1 + Q("1e-6")) * (1 + limits[0] / r) ** 3 / (1 - eh / Q(".30"))
    assert ratio - 1 < Q(".00339")
