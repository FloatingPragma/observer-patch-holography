"""Synthetic static spherical bands. Exact bounds for an inversion from three inputs."""

from fractions import Fraction as Q
from math import isqrt


def geometry(r, mass, lam, c=0, d=0):
    # r=R/R_A, W=F^2, N proportional to F r^d. Primes in this function
    # mean differentiation in r. Include non-vacuum perturbations c,d.
    w = 1 - 2 * mass / r - lam * r * r + c * (r - 1)
    dw = 2 * mass / r**2 - 2 * lam * r + c
    ddw = -4 * mass / r**3 - 2 * lam
    assert w > 0
    # Orthonormal timelike tides and spatial sectional curvatures times R^2.
    kt = -r * dw / 2 - d * w
    kr = -r * r * ddw / 2 - 3 * d * r * dw / 2 - d * (d - 1) * w
    radial, lateral = -r * dw / 2, 1 - w
    j = lateral - kt
    h = kt - radial
    e = kr - radial - j
    return j, h, e, w, kt / r


def span(mass, lam, outer, *, inverse=False, cells=4096):
    """Rational midpoint enclosures in r or z=1/r on the test domain."""
    assert 1 < outer <= 2 and abs(mass) <= Q(1, 10) and abs(lam) <= Q(1, 16)
    low, high = (1 / outer, Q(1)) if inverse else (Q(1), outer)
    # Bound the second derivative of g=f^(-1/2). For z, f=z²W>=1/8,
    # |f'|<=2.6, |f''|<=3.2. For r, f=r²W>=1/2, bounds 6.2 and 5.
    curvature = 1000 if inverse else 180
    step = (high - low) / cells
    err = curvature * (high - low) * step**2 / 24
    # x=(a+i*b)/n. Clear denominators before the integer square root.
    n = 2 * cells * outer.numerator * outer.denominator
    a, b = (low + step / 2) * n, step * n
    assert a.denominator == b.denominator == 1
    p, q = mass.as_integer_ratio()
    t, u = lam.as_integer_ratio()
    unit = 10**14
    num = unit**2 * q * u * (n**3 if inverse else n**4)
    total = 0
    for i in range(cells):
        x = a.numerator + i * b.numerator
        if inverse:
            den = x * x * u * (n * q - 2 * p * x) - t * q * n**3
        else:
            den = x * u * n * n * (q * x - 2 * p * n) - t * q * x**4
        total += isqrt(num // den)
    return total * step / unit - err, (total + cells) * step / unit + err


def invert(j_a, j_b, measured):
    """Use only two optical amplitudes and one span interval."""
    if not j_b or not 1 < j_a / j_b <= 2:
        raise ValueError("No resolved outer radius in the control domain.")
    mass, r = j_a / 3, j_a / j_b
    lo, hi = Q(-1, 16), Q(1, 16)
    left, right = measured
    if left > right or right < span(mass, lo, r)[0] or left > span(mass, hi, r)[1]:
        raise ValueError("No compatible span in the control domain.")
    for _ in range(22):
        mid = (lo + hi) / 2
        low, high = span(mass, mid, r)
        if high < left:
            lo = mid
        elif low > right:
            hi = mid
        else:
            # W<=1.45, so the span derivative is at least (r-1)/4.
            lo = max(lo, mid - 4 * (high - left) / (r - 1))
            hi = min(hi, mid + 4 * (right - low) / (r - 1))
            break
    return mass, r, lo, hi


def predict(mass, r, lam):
    a = 1 - 2 * mass - lam
    b = 1 - 2 * mass / r - lam * r * r
    return b / a, b / (a * r * r), -mass / r**2 + lam * r


def exact_test(mass, lam):
    a, b = Q(1), Q(2)
    inner, outer = [geometry(x, mass, lam) for x in (a, b)]
    assert inner[1:3] == outer[1:3] == (0, 0)
    measured = span(mass, lam, b, inverse=True)
    m, r, lo, hi = invert(inner[0], outer[0], measured)
    assert m == mass and r == b and lo <= lam <= hi and hi - lo < Q(1, 20000)
    # Withhold the two pulse spacings, the endpoint ray and the release.
    ratio2 = outer[3] / inner[3]
    # Conserved impact parameter 1/3 in the generator's length units.
    sines2 = [g[3] / (9 * x * x) for x, g in ((a, inner), (b, outer))]
    held = ratio2, sines2[1] / sines2[0], outer[4]
    for x, y, z in zip(predict(m, r, lo), predict(m, r, hi), held, strict=True):
        assert min(x, y) <= z <= max(x, y)
    print("mass", mass, "lambda interval", float(lo), float(hi), "held", held)
    return inner[0], outer[0], measured, held


def residuals():
    # W=1−1/(5r)+c(r−1), N=F r^d. On [1,2], 4/5<=W<1,
    # 0<rW'<1. H=−dW, e=c(r−1)−3drW'/2−d²W.
    for c in (Q(-1, 5000), Q(1, 5000)):
        for d in (Q(-1, 5000), Q(1, 5000)):
            error, length, lower = Q(4, 5000), Q(5, 4), Q(4, 5)
            drift = 2 * length * 2 * error  # r_max=2, F_max=P_max=1.
            ja, _, _, wa, _ = geometry(Q(1), Q(1, 10), Q(0), c, d)
            mu, lam = ja / 3, 1 - 2 * ja / 3 - wa
            for i in range(17):
                r = Q(1) + Q(i, 16)
                j, h, e, w, release = geometry(r, Q(1, 10), Q(0), c, d)
                assert max(abs(h), abs(e)) <= error
                assert abs(r * j - ja) <= drift
                norm = (r * r - 1) * (drift + error)
                assert abs(w - (1 - 2 * mu / r - lam * r * r)) <= norm
                assert abs(release - predict(mu, r, lam)[2]) <= (norm + drift / r) / r
                # |log((F/F_A)/(N/N_A))|=|d| log r <= |d|(r-1).
                assert abs(d) * (r - 1) <= length * error / lower


def check():
    first = exact_test(Q(1, 10), Q(0))
    second = exact_test(Q(1, 10), Q(1, 25))
    assert first[:2] == second[:2] and first[2][1] < second[2][0]
    assert first[3][2] < 0 < second[3][2]
    assert first[3][0] > 1 > second[3][0]
    exact_test(Q(1, 10), Q(-1, 25))
    exact_test(Q(-1, 10), Q(0))
    for pair, observed in (((0, 0), first[2]), (first[:2], (Q(3), Q(4)))):
        try:
            invert(*pair, observed)
        except ValueError:
            continue
        raise AssertionError("Invalid control accepted.")
    residuals()
    print(
        "Two optical markers and one span. Held clock, light and release controls pass."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
