"""Surface and fixed-volume derivative of the three-neighbour survey ellipsoid."""

from fractions import Fraction as F

V = F(1974, 12110)
X, Y = (F(n, 12110) for n in (11786, 11768))


def constants():
    # pi sqrt(3) = 6 sqrt(3) atan(1/sqrt(3)), ln(3/2) = 2 atanh(1/5).
    p = sum(6 * F(-1, 3) ** i / (2 * i + 1) for i in range(50))
    log_low = sum(2 * F(1, 5) ** (2 * i + 1) / (2 * i + 1) for i in range(18))
    return (p, p + F(6, 101 * 3**50)), (log_low, log_low + F(2, 37 * 5**37) * F(25, 24))


def bounds(q, volume=V, radius=F(9, 5), terms=80):
    """Rational lower and upper bounds, using the positive series in SURFACE.md."""
    assert volume > 0 and radius > 1 and terms >= 1
    s = q - volume
    assert s > 0 and s * s > 4 * volume
    a, b, c = 1 - 3 * volume, 2 - 3 * s, 1 - 3 * s + 9 * volume
    r = (a + b, -a * b - c, a * c)
    assert min(r) >= 0 and 1 - sum(x * radius**i for i, x in enumerate(r, 1)) > F(1, 7)
    coeff = [F(1)]
    for n in range(1, terms):
        coeff.append(
            sum(x * (2 * n + j) * coeff[n - j] for j, x in enumerate(r, 1) if j <= n)
            / (2 * n)
        )
    tail = 19 / radius ** len(coeff)
    (low, high), _ = constants()
    area = slope = F(0)
    for n, w in enumerate(coeff):
        # Integrals of z^(n+j-1/2) (1-z)^(3-j), for j=2,1,0.
        m2 = F(4, (2 * n + 5) * (2 * n + 7))
        m1 = m2 * F(4, 2 * n + 3)
        m0 = m1 * F(6, 2 * n + 1)
        da = q * m0 + 6 * volume * (1 + s) * m1 + 27 * volume**2 * m2
        ds = (m0 + 3 * volume * m1) / 2
        if n == 0:
            a0, s0 = da, ds
        area += w * da
        slope += w * ds
    return (low * area, high * (area + tail * a0)), (
        low * slope,
        high * (slope + tail * s0),
    )


def certify(label, pair, floor, places=14):
    lo, hi = pair
    scale = 10**places
    assert floor < lo * scale <= hi * scale < floor + 1
    print(f"{label} between {floor} and {floor + 1} in units of 10^-{places}")


def check():
    ax, dx = bounds(X)
    ay, dy = bounds(Y)
    _, (log_low, log_high) = constants()
    gain = log_low / dx[1], log_high / dx[0]
    drop = ax[0] - ay[1], ax[1] - ay[0]
    gain_y = log_low / dy[1], log_high / dy[0]
    secant = log_low * (X - Y) / drop[1], log_high * (X - Y) / drop[0]
    assert gain_y[1] < secant[0] < secant[1] < gain[0]
    slack = (
        gain[0] * drop[0] - log_high * (X - Y),
        gain[1] * drop[1] - log_low * (X - Y),
    )
    certify("Surface X", ax, 710594993989327)
    certify("Surface Y", ay, 710183373713171)
    certify("Surface X minus Y", drop, 411620276155)
    certify("Derivative X", dx, 276852891162055)
    certify("Derivative Y", dy, 277005098180537)
    certify("Gain at X", gain, 14645507453661)
    certify("Gain at Y", gain_y, 14637460132372)
    certify("Secant", secant, 14641483744199)
    certify("Slack at Y", slack, 16562404000, 17)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
