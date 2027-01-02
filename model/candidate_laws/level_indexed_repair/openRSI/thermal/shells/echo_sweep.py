"""Synthetic tests of the finite timing bound in ECHO_SWEEP.md."""

from math import asin, cos, fsum, pi, sqrt


def rule(n):
    """Positive half of the 2n-point Legendre rule, weights summing to one."""
    assert n >= 1
    m = 2 * n
    for i in range(1, n + 1):
        x = cos(pi * (i - 0.25) / (m + 0.5))
        for _ in range(20):
            a, b = 1.0, x
            for k in range(2, m + 1):
                a, b = b, ((2 * k - 1) * x * b - (k - 1) * a) / k
            slope = m * (a - x * b) / (1 - x * x)
            if abs(b / slope) < 1e-15:
                break
            x -= b / slope
        else:
            raise ArithmeticError("Legendre root did not converge")
        yield x, 2 / ((1 - x * x) * slope * slope)


def predict(R, P, p_max, radial, target, interior, error=0.0):
    """Only half-return times enter. Interior samples follow rule(n) in order."""
    assert R > 0 and 0 < P <= p_max <= 1 and error >= 0
    n = len(interior)
    nodes = tuple(rule(n))

    def edge(e):
        # Each difference with the common radial time can err by twice e.
        g = max(0.0, (target - radial + 2 * e) / P**2)
        total = fsum(
            w * max(0.0, (t - radial + 2 * e) / (P * v) ** 2)
            for (v, w), t in zip(nodes, interior, strict=True)
        )
        return P / R * (g + total), P / R * g

    if min(target, *interior) < radial - 2 * error:
        raise ValueError("An oblique return precedes the radial one")
    lower, _ = edge(-error)
    upper, coefficient = edge(error)
    return lower, upper + coefficient * (P / p_max) ** (4 * n) / (4 * n + 1)


def synthetic(R, p, profile, bearing=False):
    """Integrate a full ray in r/R = 1 + u². Tangency has a finite limit."""
    a, b, c, d = profile
    assert min(a, a + 2 * b) > 0 and 0 <= p <= 1

    def integrand(u):
        s = u * u
        h = s * (a + b * s)
        w = 1 + s * (c + d * s)
        assert w > 0
        factor = 2 * u / sqrt((1 - p) * (1 + p) + h) if p < 1 or u else 2 / sqrt(a)
        if bearing:
            return factor * w * p / sqrt(1 + h)
        return factor * w * R * sqrt(1 + h)

    steps = 2048
    total = fsum((4 if i % 2 else 2) * integrand(i / steps) for i in range(1, steps))
    return (integrand(0) + total + integrand(1)) / (3 * steps)


def check():
    flat = (2, 1, 0, 0)
    R = 2.75
    cases = 0
    for n in (1, 4, 8):
        nodes = tuple(rule(n))
        for j in range(2 * n):
            moment = fsum(w * v ** (2 * j) for v, w in nodes)
            assert abs(moment - 1 / (2 * j + 1)) < 1e-13
        for profile in (flat, (0.7, 2.2, -0.7, 1.3), (3.1, -1.1, 0.8, -0.6)):
            radial = synthetic(R, 0, profile)
            for p in (0.25, 1 / sqrt(2), 0.95, 1.0):
                target = synthetic(R, p, profile)
                interior = [synthetic(R, p * v, profile) for v, _ in nodes]
                lo, hi = predict(R, p, 1, radial, target, interior)
                # Reveal the separate angular integral only after the prediction.
                angle = synthetic(R, p, profile, bearing=True)
                if profile == flat:
                    exact = R * (sqrt(4 - p * p) - sqrt(1 - p * p))
                    assert abs(target - exact) < 1e-11
                    assert abs(angle - asin(p) + asin(p / 2)) < 1e-11
                assert lo - 1e-10 <= angle <= hi + 1e-10
                cases += 1
                if n == 8 and p == 1 / sqrt(2):
                    assert hi - lo < 1e-6
                    # Opposite timing errors saturate the difference allowance.
                    e = 1e-6
                    noisy = [t + e for t in interior]
                    left, right = predict(R, p, 1, radial - e, target + e, noisy, e)
                    assert left - 1e-10 <= angle <= right + 1e-10
                    # An uncorrected wait on the target spoils the prediction.
                    late, _ = predict(R, p, 1, radial, target + 0.01, interior)
                    assert late > angle + 0.001
    print(f"{cases} synthetic sweeps enclosed. A hidden wait breaks the test.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
