"""Invert elastic recoil energy ratios in exact arithmetic; test mixtures and angle errors."""

from fractions import Fraction as F


def forward(a, z):
    """Right-angle and backward energy ratios on the physical, nonzero-recoil branch."""
    assert 0 <= z < 1 and a > 0 and a * a > z
    u = (a + z) / (1 + a)
    v = (a * a + (2 * a + 1) * z) / (a * a + 2 * a + z)
    assert 0 < v < u < 1 and v * v > z
    assert ((1 + a) * (u - v)) ** 2 == (1 - z) * (v * v - z)
    return u, v


def invert(u, v):
    if not 0 < v < u < 1:
        raise ValueError("Need two separated nonzero deflections with energy loss")
    t = (u - v) / (1 - u)
    if not t <= v:
        raise ValueError("No common nonnegative invariant mass")
    z = (v * v - t * t) / (1 - t * t)
    a = (u - z) / (1 - u)
    assert forward(a, z) == (u, v)
    return a, z


def null_back(u):
    return u / (2 - u)


def coefficient(u):
    return 2 * (1 - u) ** 2 / (u * (2 - u) ** 2)


def intervals(us, vs, du, dv):
    """Enclose z and a without assuming a null projectile. du,dv bound cosine errors."""
    ul, uh = us
    vl, vh = vs
    assert 0 < vl <= vh < ul <= uh < 1 and 0 <= du <= 1 and 0 <= dv <= 1
    lo, hi = (ul - vh) / (1 - ul), (uh - vl) / (1 - uh)
    error = dv * vh + (1 + hi) * du * uh
    pl, ph = max(F(0), lo - error), min(vh, hi + error)
    if pl > ph:
        raise ValueError("Intervals inconsistent with the elastic mass shell")
    zl = max(F(0), (vl * vl - ph * ph) / (1 - ph * ph))
    zh = (vh * vh - pl * pl) / (1 - pl * pl)
    if zl > zh:
        raise ValueError("No nonnegative common mass")
    al = (1 - zh) * (1 - du * uh) / (1 - ul) - 1
    ah = (1 - zl) * (1 + du * uh) / (1 - uh) - 1
    return zl, zh, max(F(0), al), ah


def check():
    assert invert(F(1, 2), F(1, 3)) == (1, 0)
    assert forward(F(7, 8), F(1, 16)) == (F(1, 2), F(4, 11))
    first = forward(F(3, 4), F(1, 8))
    second = forward(F(3, 4), F(3, 52))
    assert first[0] == F(1, 2) and second[1] == F(1, 3)
    modes = [
        (a, z) for a in (F(3, 4), F(1), F(7, 4), F(3)) for z in (F(0), F(1, 8), F(1, 3))
    ]
    readings = [forward(a, z) for a, z in modes]
    assert [invert(u, v) for u, v in readings] == modes
    for (u, v), (_, z) in zip(readings, modes, strict=True):
        assert z * (1 - 2 * u + v) == u * ((2 - u) * v - u)
        assert v - null_back(u) >= coefficient(u) * z
    # A shared, unequal enrollment with multiple masses and target/beam ratios.
    w = [F(i, sum(range(1, len(modes) + 1))) for i in range(1, len(modes) + 1)]

    def mean(values):
        return sum(weight * x for weight, x in zip(w, values, strict=True))

    ubar = mean([u for u, _ in readings])
    vbar = mean([v for _, v in readings])
    zbar = mean([z for _, z in modes])
    variance = mean([(u - ubar) ** 2 for u, _ in readings])
    umax = max(u for u, _ in readings)
    for u, _ in readings:
        assert null_back(u) - null_back(ubar) - 2 * (u - ubar) / (2 - ubar) ** 2 == (
            2 * (u - ubar) ** 2 / ((2 - u) * (2 - ubar) ** 2)
        )
    assert vbar - null_back(ubar) >= coefficient(umax) * zbar + variance / 4
    tol = F(1, 1000)
    zl, zh, al, ah = intervals(
        (F(1, 2) - tol, F(1, 2) + tol), (F(1, 3) - tol, F(1, 3) + tol), tol, tol
    )
    print(
        f"Simultaneous illustrative bounds: {float(zl):.7f} <= z <= {float(zh):.7f}, "
        f"{float(al):.7f} <= M/E <= {float(ah):.7f}"
    )
    print(
        "u=1/2 and v=1/3 force a null projectile and M=E on common elastic kinematics."
    )


if __name__ == "__main__":
    check()
