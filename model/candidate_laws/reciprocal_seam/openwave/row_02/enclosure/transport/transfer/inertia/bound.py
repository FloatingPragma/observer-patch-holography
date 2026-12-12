"""Full oscillator residuals using interval enclosures of displaced number states."""

from mpmath.ctx_iv import MPIntervalContext

iv = MPIntervalContext()
iv.dps = 42
one = iv.mpf(1)
nu = 3 * iv.atan2(iv.sqrt(5), 2)
alpha = 1 / iv.sqrt(24 * iv.sqrt(5))


def displacement(a, n):
    d = [[iv.mpf(0) for _ in range(n)] for _ in range(n)]
    d[0][0] = iv.exp(-a * a / 2)
    for i in range(1, n):
        d[i][0] = a * d[i - 1][0] / iv.sqrt(i)
    for j in range(1, n):
        for i in range(n):
            t = iv.sqrt(i) * d[i - 1][j - 1] if i else 0
            d[i][j] = (t - a * d[i][j - 1]) / iv.sqrt(j)
    return d


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def norm(x):
    return iv.sqrt(abs(dot(x, x)))


def certify(n, gain, energy, slope, v, z, quick):
    """Normalize the proposed vector and check both equations in the infinite space."""
    assert gain in (0.5, 1.0) and n in (0, 1, 2)
    size = len(v) // 2
    assert size % 2 == 0 and size >= 6 and len(v) == len(z) == 2 * size
    assert all(t == 0 for i, t in enumerate(v) if i % 2 != n % 2)
    assert all(t == 0 for i, t in enumerate(z) if i % 2 == n % 2)
    J = iv.mpf(float(gain))
    D = displacement(alpha, size)
    twice = displacement(2 * alpha, size)
    # The target is alone near the lower eigenvalue of the n block.
    assert nu - 2 * J - one / 24 > 0.45
    assert D[n][n] > 0.94
    assert J**2 * ((1 + twice[n][n]) / 2 - D[n][n] ** 2) < one / 100
    e = iv.mpf(str(round(float(energy), 10)))
    assert n * nu < e < n * nu + one / 8
    vv = [iv.mpf(float(t)) for t in v]
    scale = norm(vv)
    y = [t / scale for t in vv]
    u = [iv.mpf(float(t)) / scale for t in z]
    assert norm(u) < 1
    diag = [(i % size) * nu + J + (i // size) * one / 24 - e for i in range(2 * size)]

    def apply(x, sign):
        # sign +1 gives the hopping V. Sign -1 gives H'(0)/i.
        kept = []
        for i in range(2 * size):
            a = i % size
            offset = size if i < size else 0
            kept.append(
                -J
                / 2
                * sum((D[a][j] + sign * D[j][a]) * x[offset + j] for j in range(size))
            )
        corr = sum(
            x[i] * dot(twice[i % size], x[(i // size) * size : (i // size + 1) * size])
            for i in range(2 * size)
        )
        full = J**2 * (dot(x, x) + sign * corr) / 2
        return kept, iv.sqrt(abs(full - dot(kept, kept)))

    vy, tail1 = apply(y, 1)
    vu, tail2 = apply(u, 1)
    by, tail3 = apply(y, -1)
    residual = norm([t * a + b for t, a, b in zip(diag, y, vy, strict=True)]) + tail1
    response = (
        norm([t * a + b + c for t, a, b, c in zip(diag, u, vu, by, strict=True)])
        + tail2
        + tail3
    )
    exact_trial = -dot(y, vy) + 2 * dot(by, u)
    reported = iv.mpf(str(round(float(slope), 10)))
    assert residual < one / 10**9, residual
    assert response < one / 10**9, response
    assert abs(exact_trial - reported) < one / 10**9
    assert abs(-dot(y, vy) - iv.mpf(str(float(quick)))) < one / 10**10
    odd = dot(y[size:], y[size:]) / 24
    assert (
        abs(odd - iv.mpf(str(round(float(v[size:] @ v[size:]) / 24, 10))))
        < one / 10**10
    )
